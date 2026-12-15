#include <array>
#include <cmath>
#include <fstream>
#include <numbers>
#include <ranges>

#include <gtest/gtest.h>
#include <yaml-cpp/yaml.h>

#include "elements/beams/hollow_circle_properties.hpp"
#include "interfaces/generalized/generalized_structure_interface.hpp"

namespace kynema_fmb::tests {

/*
This is intended to check the static deflection of a simple beam
through the generalized structure interface
*/
TEST(GeneralizedInterface, StraightBeam) {
    const YAML::Node input_yaml =
        YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");

    const auto duration =
        input_yaml["simulation"]["duration"].as<double>();  // Simulation duration in seconds
    const auto time_step =
        input_yaml["simulation"]["step_size"].as<double>();  // Time step for the simulation
    const auto write_output{true};                           // Write output file

    auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);

    const int num_steps(2);

    // Open a CSV to record the first row of host_state.x (node 0) at each time step
    std::ofstream x_output;
    if (write_output) {
        x_output.open("general_beam_host_state_x.csv");
        x_output << std::scientific;
        x_output << "time_step,x,y,z,qw,qx,qy,qz\n";
    }

    YAML::Node fmb_model_description = structure_interface.initialize_module();

    auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
    auto inputs = interfaces::StructuralInputs{std::vector<std::array<double, 6>>(num_nodes)};

    auto beam_tip_node_id = fmb_model_description["map_node_input_to_id"]["beam0node3"].as<size_t>();

    // Tip loads: [Fx, Fy, Fz, Mx, My, Mz]
    constexpr double tip_fz = -7.;  // transverse force
    constexpr double tip_mz = 3.;   // bending moment
    inputs.nodal_forces[beam_tip_node_id] = {0., 0., tip_fz, 0., 0., tip_mz};

    // Beam properties are uniform, so the first section station is representative
    const auto beam_yaml = input_yaml["components"][0];
    const auto ref_coords = beam_yaml["reference_axis"]["coordinates"];
    const double length =
        ref_coords[ref_coords.size() - 1][0].as<double>() - ref_coords[0][0].as<double>();

    const auto section = beam_yaml["six_x_six"];
    const double ei_y = section["stiff_matrix"][0][4][4].as<double>();
    const double ei_z = section["stiff_matrix"][0][5][5].as<double>();
    const double w = section["inertia_matrix"][0][0][0].as<double>() *
                     input_yaml["simulation"]["gravity"][2].as<double>();

    // Euler-Bernoulli cantilever tip deflection
    const double expected_tip_y = tip_mz * length * length / (2. * ei_z);

    const double expected_tip_z = w * length * length * length * length / (8. * ei_y) +
                                  tip_fz * length * length * length / (3. * ei_y);

    for (auto i : std::views::iota(0, num_steps)) {
        structure_interface.predict_inputs();

        structure_interface.receive_inputs(nlohmann::json(inputs));
        structure_interface.set_inputs(1);

        structure_interface.advance_states();

        structure_interface.calculate_outputs();
        const auto output = structure_interface.outputs();
        const auto poses = output.at("nodal_poses").get<std::vector<std::array<double, 7>>>();

        structure_interface.finalize_time_step();

        // Write out the first node's pose at each time step to a CSV.
        if (write_output) {
            x_output << i;
            for (const auto component : poses[beam_tip_node_id]) {
                x_output << "," << component;
            }
            x_output << "\n";
        }

        // Some of the remaining error is due to Euler-Bernoulli assumption in the analytical
        // solution.
        ASSERT_NEAR(poses[beam_tip_node_id][1], expected_tip_y, 2.e-6);
        ASSERT_NEAR(poses[beam_tip_node_id][2], expected_tip_z, 1.e-5);

        EXPECT_EQ(structure_interface.time_index(), i + 1);
        EXPECT_DOUBLE_EQ(structure_interface.get_time(), (i + 1) * time_step);
    }
}

TEST(GeneralizedInterface, PrescribedBeam) {
    YAML::Node input_yaml =
        YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");

    const auto duration =
        input_yaml["simulation"]["duration"].as<double>();  // Simulation duration in seconds
    const auto time_step =
        input_yaml["simulation"]["step_size"].as<double>();  // Time step for the simulation
    const auto write_output{true};                           // Write output file

    // zero out gravity for this test
    input_yaml["simulation"]["gravity"] = std::vector<double>{0., 0., 0.};

    auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);

    const int num_steps(3);

    // Open a CSV to record the first row of host_state.x (node 0) at each time step
    std::ofstream x_output;
    if (write_output) {
        x_output.open("general_beam_host_state_x.csv");
        x_output << std::scientific;
        x_output << "time_step,x,y,z,qw,qx,qy,qz\n";
    }

    YAML::Node fmb_model_description = structure_interface.initialize_module();

    auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
    auto inputs = interfaces::StructuralInputs{std::vector<std::array<double, 6>>(num_nodes)};

    auto beam_tip_node_id = fmb_model_description["map_node_input_to_id"]["beam0node3"].as<size_t>();

    // Beam properties are uniform, so the first section station is representative
    const auto beam_yaml = input_yaml["components"][0];
    const auto ref_coords = beam_yaml["reference_axis"]["coordinates"];
    const double length =
        ref_coords[ref_coords.size() - 1][0].as<double>() - ref_coords[0][0].as<double>();

    for (auto i : std::views::iota(0, num_steps)) {
        structure_interface.predict_inputs();

        structure_interface.receive_inputs(nlohmann::json(inputs));
        structure_interface.set_inputs(1);

        structure_interface.advance_states();

        structure_interface.calculate_outputs();
        const auto output = structure_interface.outputs();
        const auto poses = output.at("nodal_poses").get<std::vector<std::array<double, 7>>>();

        structure_interface.finalize_time_step();

        // Write out the first node's pose at each time step to a CSV.
        if (write_output) {
            x_output << i;
            for (const auto component : poses[beam_tip_node_id]) {
                x_output << "," << component;
            }
            x_output << "\n";
        }

        if (i <= 1) {
            // No motion yet.
            ASSERT_NEAR(poses[beam_tip_node_id][0], length, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][1], 0.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][2], 0.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][3], 1.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][4], 0.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][5], 0.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][6], 0.0, 1.e-6);
        } else {
            // Beam has no forces, so is rigid, but the root node has been moved.
            ASSERT_NEAR(
                poses[beam_tip_node_id][0], 0.1 + length * std::cos(std::numbers::pi / 180.), 1.e-6
            );
            ASSERT_NEAR(poses[beam_tip_node_id][1], -0.1, 1.e-6);
            ASSERT_NEAR(
                poses[beam_tip_node_id][2], 0.2 + length * std::sin(std::numbers::pi / 180.), 1.e-6
            );
            ASSERT_NEAR(poses[beam_tip_node_id][3], 0.9999619230641713, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][4], 0.0, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][5], -0.008726535498373935, 1.e-6);
            ASSERT_NEAR(poses[beam_tip_node_id][6], 0.0, 1.e-6);
        }

        EXPECT_EQ(structure_interface.time_index(), i + 1);
        EXPECT_DOUBLE_EQ(structure_interface.get_time(), (i + 1) * time_step);
    }
}

}  // namespace kynema_fmb::tests
