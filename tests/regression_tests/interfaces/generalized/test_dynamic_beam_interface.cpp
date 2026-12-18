#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <numbers>
#include <ranges>

#include <gtest/gtest.h>
#include <yaml-cpp/yaml.h>

#include "interfaces/generalized/generalized_structure_interface.hpp"

namespace kynema_fmb::tests {

namespace {

/// Returns the analytical tip deflection y(t) of the beam for a harmonic tip force along global Y,
/// starting from rest, using a single (first) cantilever bending mode
auto CreateAnalyticalSolution(
    const YAML::Node& input_yaml, double force_amplitude, double forcing_frequency
) {
    // Beam properties are uniform, so the first section station is representative. The 'Z'
    // reference axis convention maps the input Z axis onto the model X axis and the sectional X
    // axis onto global -Z, so a tip force along global Y bends the beam about global Z using the
    // sectional EI about X.
    const auto beam_yaml = input_yaml["components"][0];
    const auto ref_coords = beam_yaml["reference_axis"]["coordinates"];
    const double length =
        ref_coords[ref_coords.size() - 1][2].as<double>() - ref_coords[0][2].as<double>();
    const auto section = beam_yaml["six_x_six"];
    const double ei = section["stiff_matrix"][0][3][3].as<double>();
    const double m = section["inertia_matrix"][0][0][0].as<double>();
    const double mu = beam_yaml["damping_mu"][3].as<double>();

    // First cantilever bending mode, mass normalized so that the tip value is 2 / sqrt(m * L)
    constexpr double beta_l = 1.875;
    const double omega = beta_l * beta_l * std::sqrt(ei / (m * length * length * length * length));
    const double zeta = mu * omega / 2.;  // Stiffness proportional damping
    const double omega_d = omega * std::sqrt(1. - zeta * zeta);
    const double phi_tip = 2. / std::sqrt(m * length);

    // Single mode response: q'' + 2 zeta omega q' + omega^2 q = phi_tip * F0 * sin(Omega t)
    // with q(0) = q'(0) = 0
    const double p = phi_tip * force_amplitude;
    const double denom = std::pow(omega * omega - forcing_frequency * forcing_frequency, 2) +
                         std::pow(2. * zeta * omega * forcing_frequency, 2);
    const double a_sin = p * (omega * omega - forcing_frequency * forcing_frequency) / denom;
    const double a_cos = -p * 2. * zeta * omega * forcing_frequency / denom;
    const double c1 = -a_cos;  // Initial displacement of transient (start 0 minus analytical)
    // v0 of transient is (0 - analytical steady-state velocity)
    // so is (-a_sin * forcing_frequency)
    const double c2 = (zeta * omega * c1 - a_sin * forcing_frequency) / omega_d;

    // See transient solution here:
    // https://www.ecoursesbook.com/cgi-bin/ebook.cgi?topic=dy&chap_sec=10.2&page=theory
    return [=](double t) {
        const double q =
            a_sin * std::sin(forcing_frequency * t) + a_cos * std::cos(forcing_frequency * t) +
            std::exp(-zeta * omega * t) * (c1 * std::cos(omega_d * t) + c2 * std::sin(omega_d * t));
        return phi_tip * q;
    };
}

}  // namespace

/*
Harmonically force a beam to verify the DynamicBeam Interface

Details:
1. Use initialization along the z-axis option since the other tests only used the x-axis init.
2. Harmonic forcing at the tip node.
3. Compare against an analytical solution for single mode response.
4. Start out by prescribing all the inputs before updating states.
5. Verify second convergence manually. The test only checks value at every time step
   not convergence.
6. Includes damping.

Second test below checks on the convergence rate of the solver.
*/
TEST(GeneralizedInterface, DynamicBeam) {
    const YAML::Node input_yaml =
        YAML::LoadFile("generalized_test_files/general_dynamic_beam_inputs.yaml");

    const auto duration =
        input_yaml["simulation"]["duration"].as<double>();  // Simulation duration in seconds
    const auto time_step =
        input_yaml["simulation"]["step_size"].as<double>();  // Time step for the simulation
    const auto write_output{true};                           // Write output file

    auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);

    const auto fmb_model_description = structure_interface.initialize_module();
    const auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
    const auto beam_tip_node_id =
        fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

    // The 'Z' reference axis convention places the beam along global X
    const auto ref_coords = input_yaml["components"][0]["reference_axis"]["coordinates"];
    const double length =
        ref_coords[ref_coords.size() - 1][2].as<double>() - ref_coords[0][2].as<double>();

    // Initial state: beam lies along global X
    structure_interface.calculate_outputs();
    const auto initial_poses =
        structure_interface.outputs().at("nodal_poses").get<std::vector<std::array<double, 7>>>();
    ASSERT_NEAR(initial_poses[beam_tip_node_id][0], length, 1.e-10);
    ASSERT_NEAR(initial_poses[beam_tip_node_id][1], 0., 1.e-10);
    ASSERT_NEAR(initial_poses[beam_tip_node_id][2], 0., 1.e-10);

    // Harmonic tip force along global Y, starting from rest
    constexpr double force_amplitude = 5.;
    constexpr double forcing_frequency = 2. * std::numbers::pi;  // rad/s

    const auto analytical_tip_y =
        CreateAnalyticalSolution(input_yaml, force_amplitude, forcing_frequency);

    std::ofstream tip_output;
    if (write_output) {
        tip_output.open("general_dynamic_beam_tip.csv");
        tip_output << std::scientific;
        tip_output << "time,x,y,z,qw,qx,qy,qz,analytical_y\n";
    }

    auto inputs = interfaces::StructuralInputs{std::vector<std::array<double, 6>>(num_nodes)};
    const auto num_steps = static_cast<int>(std::round(duration / time_step));

    // Tolerance is 3% of the analytical peak to allow for the single mode approximation
    double analytical_peak = 0.;
    for (auto i : std::views::iota(1, num_steps + 1)) {
        analytical_peak = std::max(analytical_peak, std::abs(analytical_tip_y(i * time_step)));
    }
    const double tip_y_tolerance = 0.03 * analytical_peak;

    for (auto i : std::views::iota(0, num_steps)) {
        const double t_np1 = (i + 1) * time_step;

        // Prescribe the force at time n+1 before solving the step
        inputs.nodal_forces[beam_tip_node_id] = {
            0., force_amplitude * std::sin(forcing_frequency * t_np1), 0., 0., 0., 0.
        };

        structure_interface.predict_inputs();

        // This test is always using the actual inputs to advance.
        structure_interface.receive_inputs(nlohmann::json(inputs));
        structure_interface.set_inputs(1);

        structure_interface.advance_states();

        structure_interface.calculate_outputs();
        const auto poses = structure_interface.outputs()
                               .at("nodal_poses")
                               .get<std::vector<std::array<double, 7>>>();

        structure_interface.finalize_time_step();

        const double expected_tip_y = analytical_tip_y(t_np1);

        if (write_output) {
            tip_output << t_np1;
            for (const auto component : poses[beam_tip_node_id]) {
                tip_output << "," << component;
            }
            tip_output << "," << expected_tip_y << "\n";
        }

        EXPECT_NEAR(poses[beam_tip_node_id][1], expected_tip_y, tip_y_tolerance) << "t = " << t_np1;

        // no z-deflection
        EXPECT_NEAR(poses[beam_tip_node_id][2], 0., 1.e-10) << "t = " << t_np1;

        EXPECT_EQ(structure_interface.time_index(), i + 1);
        EXPECT_NEAR(structure_interface.get_time(), t_np1, 1.e-12);
    }
}

TEST(GeneralizedInterface, DynamicBeamConvergence) {
    const auto time_step_list = std::array{0.01, 0.005, 0.0025};
    constexpr double duration = 0.5;

    // Tip y at the final time for each time step size
    auto final_tip_y = std::vector<double>{};

    for (const auto time_step : time_step_list) {
        YAML::Node input_yaml =
            YAML::LoadFile("generalized_test_files/general_dynamic_beam_inputs.yaml");

        input_yaml["simulation"]["duration"] = duration;
        input_yaml["simulation"]["step_size"] = time_step;

        auto structure_interface = interfaces::GeneralStructureInterface(input_yaml);

        const auto fmb_model_description = structure_interface.initialize_module();
        const auto num_nodes = fmb_model_description["model"]["num_nodes"].as<size_t>();
        const auto beam_tip_node_id =
            fmb_model_description["map_node_input_to_id"]["beam0nodeN"].as<size_t>();

        // Harmonic tip force along global Y, starting from rest
        constexpr double force_amplitude = 5.;
        constexpr double forcing_frequency = 2. * std::numbers::pi;  // rad/s

        auto inputs = interfaces::StructuralInputs{std::vector<std::array<double, 6>>(num_nodes)};
        const auto num_steps = static_cast<int>(std::round(duration / time_step));

        for (auto i : std::views::iota(0, num_steps)) {
            const double t_np1 = (i + 1) * time_step;

            // Prescribe the force at time n+1 before solving the step
            inputs.nodal_forces[beam_tip_node_id] = {
                0., force_amplitude * std::sin(forcing_frequency * t_np1), 0., 0., 0., 0.
            };

            structure_interface.predict_inputs();

            // Set inputs based on the predicted values
            // This also sets user inputs based on input deck at zeroth iteration.
            structure_interface.set_inputs(0);

            // Advance states based on predicted inputs
            // Here, the test is checking that the prediction
            // is high enough order accuracy that the whole algorithm is good.
            structure_interface.advance_states();

            // Now give the actual inputs at this time so future predictions
            // can be based on the actual inputs from past times.
            structure_interface.receive_inputs(nlohmann::json(inputs));
            structure_interface.set_inputs(1);

            // Handling outputs
            structure_interface.calculate_outputs();

            structure_interface.finalize_time_step();
        }

        const auto poses = structure_interface.outputs()
                               .at("nodal_poses")
                               .get<std::vector<std::array<double, 7>>>();
        final_tip_y.push_back(poses[beam_tip_node_id][1]);
    }

    // The analytical error is dominated by the single mode approximation, so check the
    // self-convergence rate instead. Halving the time step should reduce the difference between
    // successive solutions by a factor of 4 for a second order time integrator.
    ASSERT_EQ(final_tip_y.size(), time_step_list.size());
    const double diff_coarse = std::abs(final_tip_y[0] - final_tip_y[1]);
    const double diff_fine = std::abs(final_tip_y[1] - final_tip_y[2]);
    const double convergence_rate = std::log2(diff_coarse / diff_fine);
    EXPECT_NEAR(convergence_rate, 2., 0.02)
        << "diff_coarse = " << diff_coarse << ", diff_fine = " << diff_fine;
}

}  // namespace kynema_fmb::tests