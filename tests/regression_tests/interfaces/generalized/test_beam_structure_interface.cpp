#include <array>
#include <cmath>
#include <fstream>
#include <numbers>
#include <ranges>

#include <Eigen/Geometry>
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

    auto beam_tip_node_id = fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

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

    auto beam_tip_node_id = fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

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

/*
Initial twist rotates the sectional mass/stiffness matrices about the reference axis; node
orientations follow the reference axis tangent only. With a positive twist of theta about X, the
sectional principal axes become y' = (0, cos(theta), sin(theta)) and z' = (0, -sin(theta),
cos(theta)). A tip load along one principal axis should deflect the beam only in that plane with the
matching analytical stiffness. A twist in the wrong direction would leave the load 2 * theta off
the principal axis and produce out-of-plane deflection.
*/
TEST(GeneralizedInterface, BeamInitialTwist) {
    auto input_yaml = YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");

    input_yaml["simulation"]["gravity"] = std::vector<double>{0., 0., 0.};

    constexpr double twist = 10. * std::numbers::pi / 180.;
    input_yaml["components"][0]["twist"]["grid"] = std::vector<double>{0., 1.};
    input_yaml["components"][0]["twist"]["values"] = std::vector<double>{twist, twist};

    const auto beam_yaml = input_yaml["components"][0];
    const auto ref_coords = beam_yaml["reference_axis"]["coordinates"];
    const double length =
        ref_coords[ref_coords.size() - 1][0].as<double>() - ref_coords[0][0].as<double>();

    const auto section = beam_yaml["six_x_six"];
    const double ei_y = section["stiff_matrix"][0][4][4].as<double>();
    const double ei_z = section["stiff_matrix"][0][5][5].as<double>();

    // Twisted sectional principal axes in global coordinates
    const auto y_prime = Eigen::Matrix<double, 3, 1>(0., std::cos(twist), std::sin(twist));
    const auto z_prime = Eigen::Matrix<double, 3, 1>(0., -std::sin(twist), std::cos(twist));

    struct LoadCase {
        Eigen::Matrix<double, 3, 1> load_direction;
        Eigen::Matrix<double, 3, 1> out_of_plane_direction;
        double bending_stiffness;
    };

    // Load along z' bends about y' (EI_y); load along y' bends about z' (EI_z)
    const auto load_cases = std::array{
        LoadCase{z_prime, y_prime, ei_y},
        LoadCase{y_prime, z_prime, ei_z},
    };

    constexpr double tip_force = -7.;

    for (const auto& load_case : load_cases) {
        auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);
        const auto fmb_model_description = structure_interface.initialize_module();
        structure_interface.calculate_outputs();

        const auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
        const auto beam_tip_node_id =
            fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

        // Initial state: straight beam along X with tangent-aligned (identity) orientations
        const auto initial_poses = structure_interface.outputs()
                                       .at("nodal_poses")
                                       .get<std::vector<std::array<double, 7>>>();
        ASSERT_EQ(initial_poses.size(), num_nodes);
        for (const auto& pose : initial_poses) {
            EXPECT_GE(pose[0], -1.e-12);
            EXPECT_LE(pose[0], length + 1.e-12);
            EXPECT_NEAR(pose[1], 0., 1.e-12);
            EXPECT_NEAR(pose[2], 0., 1.e-12);
            EXPECT_NEAR(pose[3], 1., 1.e-12);
            EXPECT_NEAR(pose[4], 0., 1.e-12);
            EXPECT_NEAR(pose[5], 0., 1.e-12);
            EXPECT_NEAR(pose[6], 0., 1.e-12);
        }
        EXPECT_NEAR(initial_poses[beam_tip_node_id][0], length, 1.e-12);

        // Single static step with a transverse tip load along a twisted principal axis
        const Eigen::Matrix<double, 3, 1> force = tip_force * load_case.load_direction;
        auto inputs = interfaces::StructuralInputs{std::vector<std::array<double, 6>>(num_nodes)};
        inputs.nodal_forces[beam_tip_node_id] = {force(0), force(1), force(2), 0., 0., 0.};

        structure_interface.predict_inputs();
        structure_interface.receive_inputs(nlohmann::json(inputs));
        structure_interface.set_inputs(1);
        structure_interface.advance_states();
        structure_interface.calculate_outputs();
        const auto poses = structure_interface.outputs()
                               .at("nodal_poses")
                               .get<std::vector<std::array<double, 7>>>();

        const auto tip_deflection =
            Eigen::Matrix<double, 3, 1>(0., poses[beam_tip_node_id][1], poses[beam_tip_node_id][2]);
        const double expected_in_plane =
            tip_force * length * length * length / (3. * load_case.bending_stiffness);

        EXPECT_NEAR(tip_deflection.dot(load_case.load_direction), expected_in_plane, 1.e-5);
        EXPECT_NEAR(tip_deflection.dot(load_case.out_of_plane_direction), 0., 1.e-6);
    }
}

/*
Initial curvature of the reference axis must be reflected in the initial node positions and
orientations (tangent to the reference axis).
*/
TEST(GeneralizedInterface, BeamInitialCurvature) {
    auto input_yaml = YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");

    input_yaml["simulation"]["gravity"] = std::vector<double>{0., 0., 0.};

    // Quadratic reference axis in the X-Z plane: x = L * s, z = a * s^2. This is exactly
    // representable by the beam element so the initial node positions lie on the curve.
    constexpr double length = 10.;
    constexpr double a = 2.;
    const auto grid =
        input_yaml["components"][0]["reference_axis"]["grid"].as<std::vector<double>>();
    auto coordinates = std::vector<std::array<double, 3>>{};
    for (const auto s : grid) {
        coordinates.push_back({length * s, 0., a * s * s});
    }
    input_yaml["components"][0]["reference_axis"]["coordinates"] = coordinates;

    auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);
    const auto fmb_model_description = structure_interface.initialize_module();
    structure_interface.calculate_outputs();

    const auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
    const auto beam_root_node_id =
        fmb_model_description["map_node_input_to_id"]["beam0node0"].as<size_t>();
    const auto beam_tip_node_id =
        fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

    const auto poses =
        structure_interface.outputs().at("nodal_poses").get<std::vector<std::array<double, 7>>>();
    ASSERT_EQ(poses.size(), num_nodes);

    // End points of the reference axis
    EXPECT_NEAR(poses[beam_root_node_id][0], 0., 1.e-10);
    EXPECT_NEAR(poses[beam_root_node_id][1], 0., 1.e-10);
    EXPECT_NEAR(poses[beam_root_node_id][2], 0., 1.e-10);
    EXPECT_NEAR(poses[beam_tip_node_id][0], length, 1.e-10);
    EXPECT_NEAR(poses[beam_tip_node_id][1], 0., 1.e-10);
    EXPECT_NEAR(poses[beam_tip_node_id][2], a, 1.e-10);

    for (const auto& pose : poses) {
        const double s = pose[0] / length;

        // Position lies on the curved reference axis
        EXPECT_NEAR(pose[1], 0., 1.e-10);
        EXPECT_NEAR(pose[2], a * s * s, 1.e-10);

        // Orientation rotates the local X axis onto the reference axis tangent (L, 0, 2as),
        // which is a rotation about global Y by -atan(dz/dx)
        const double angle = -std::atan2(2. * a * s, length);
        const auto q_expected = Eigen::Quaternion<double>(
            Eigen::AngleAxis<double>(angle, Eigen::Matrix<double, 3, 1>::Unit(1))
        );
        EXPECT_NEAR(pose[3], q_expected.w(), 1.e-10);
        EXPECT_NEAR(pose[4], q_expected.x(), 1.e-10);
        EXPECT_NEAR(pose[5], q_expected.y(), 1.e-10);
        EXPECT_NEAR(pose[6], q_expected.z(), 1.e-10);
    }

    // Tip orientation is not trivial, so the curvature is actually being checked
    EXPECT_GT(std::abs(poses[beam_tip_node_id][5]), 0.1);
}

/*
Initial root position, velocity, and acceleration should be applied as rigid body motion of the
whole beam about the root.
*/
TEST(GeneralizedInterface, BeamInitialRootMotion) {
    // Reference beam with the default root at the origin and no motion
    auto reference_yaml = YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");
    reference_yaml["simulation"]["gravity"] = std::vector<double>{0., 0., 0.};

    auto reference_interface = interfaces::GeneralStructureInterface(reference_yaml);
    reference_interface.initialize_module();
    reference_interface.calculate_outputs();
    const auto reference_poses =
        reference_interface.outputs().at("nodal_poses").get<std::vector<std::array<double, 7>>>();

    // Root rotation of 0.6 rad about a general axis
    const Eigen::Quaternion<double> root_q(
        Eigen::AngleAxis<double>(0.6, Eigen::Matrix<double, 3, 1>(1., 2., 3.).normalized())
    );
    const auto root_p = Eigen::Matrix<double, 3, 1>(1., -2., 3.);
    const auto root_v = std::vector<double>{0.1, -0.2, 0.3, 0.4, -0.5, 0.6};
    const auto root_a = std::vector<double>{1., 2., -3., -0.2, 0.3, 0.1};

    auto input_yaml = YAML::LoadFile("generalized_test_files/general_straight_beam_inputs.yaml");

    input_yaml["simulation"]["gravity"] = std::vector<double>{0., 0., 0.};

    input_yaml["components"][0]["root"]["position"] =
        std::vector{root_p.x(), root_p.y(), root_p.z(), root_q.w(),
                    root_q.x(), root_q.y(), root_q.z()};
    input_yaml["components"][0]["root"]["velocity"] = root_v;
    input_yaml["components"][0]["root"]["acceleration"] = root_a;

    auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);
    const auto fmb_model_description = structure_interface.initialize_module();
    structure_interface.calculate_outputs();

    const auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
    const auto beam_root_node_id =
        fmb_model_description["map_node_input_to_id"]["beam0node0"].as<size_t>();

    const auto poses =
        structure_interface.outputs().at("nodal_poses").get<std::vector<std::array<double, 7>>>();
    const auto& host_state = structure_interface.get_outputs();
    ASSERT_EQ(poses.size(), num_nodes);
    ASSERT_EQ(reference_poses.size(), num_nodes);

    const auto omega = Eigen::Matrix<double, 3, 1>(root_v[3], root_v[4], root_v[5]);
    const auto alpha = Eigen::Matrix<double, 3, 1>(root_a[3], root_a[4], root_a[5]);

    for (auto node : std::views::iota(0U, num_nodes)) {
        const auto& ref = reference_poses[node];

        // Position: p + R * x_ref; orientation: q_root * q_ref
        const Eigen::Matrix<double, 3, 1> r =
            root_q * Eigen::Matrix<double, 3, 1>(ref[0], ref[1], ref[2]);
        const Eigen::Matrix<double, 3, 1> x = root_p + r;
        for (auto i : std::views::iota(0U, 3U)) {
            EXPECT_NEAR(poses[node][i], x(i), 1.e-10) << "node " << node;
        }

        const Eigen::Quaternion<double> q =
            root_q * Eigen::Quaternion<double>(ref[3], ref[4], ref[5], ref[6]);
        const auto q_expected = std::array{q.w(), q.x(), q.y(), q.z()};
        for (auto i : std::views::iota(0U, 4U)) {
            EXPECT_NEAR(poses[node][i + 3], q_expected[i], 1.e-10) << "node " << node;
        }

        // Velocity: v_root + omega x r; angular velocity: omega
        const Eigen::Matrix<double, 3, 1> omega_x_r = omega.cross(r);
        for (auto i : std::views::iota(0U, 3U)) {
            EXPECT_NEAR(host_state.v(node, i), root_v[i] + omega_x_r(i), 1.e-10) << "node " << node;
            EXPECT_NEAR(host_state.v(node, i + 3), omega(i), 1.e-10) << "node " << node;
        }

        // Acceleration: a_root + alpha x r + omega x (omega x r); angular acceleration: alpha
        const Eigen::Matrix<double, 3, 1> angular_contribution =
            alpha.cross(r) + omega.cross(omega_x_r);
        for (auto i : std::views::iota(0U, 3U)) {
            EXPECT_NEAR(host_state.vd(node, i), root_a[i] + angular_contribution(i), 1.e-10)
                << "node " << node;
            EXPECT_NEAR(host_state.vd(node, i + 3), alpha(i), 1.e-10) << "node " << node;
        }
    }

    // Root node sits at the root position with the root velocity and acceleration
    for (auto i : std::views::iota(0U, 3U)) {
        EXPECT_NEAR(poses[beam_root_node_id][i], root_p(i), 1.e-10);
        EXPECT_NEAR(host_state.v(beam_root_node_id, i), root_v[i], 1.e-10);
        EXPECT_NEAR(host_state.vd(beam_root_node_id, i), root_a[i], 1.e-10);
    }
}

}  // namespace kynema_fmb::tests
