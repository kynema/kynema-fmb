#include <array>
#include <cstdint>
#include <filesystem>
#include <numbers>
#include <ranges>
#include <stdexcept>
#include <string>
#include <tuple>

#include <gtest/gtest.h>
#include <yaml-cpp/yaml.h>

#include "elements/beams/hollow_circle_properties.hpp"
#include "interfaces/turbine/turbine_interface.hpp"
#include "interfaces/turbine/turbine_interface_builder.hpp"

namespace kynema_fmb::tests {

namespace {

// Returns a builder for the IEA-15-240-RWT turbine structure (no aerodynamics) from the WindIO
// yaml file
interfaces::TurbineInterfaceBuilder MakeIEA15StructureBuilder(double time_step) {
    const auto n_blades{3U};       // Number of blades in turbine
    const auto n_blade_nodes{11};  // Number of nodes per blade
    const auto n_tower_nodes{11};  // Number of nodes in tower

    // Create interface builder
    auto builder = interfaces::TurbineInterfaceBuilder{};

    // Set solution parameters
    builder.Solution()
        .EnableDynamicSolve()
        .SetTimeStep(time_step)
        .SetDampingFactor(0.0)
        .SetGravity({0., 0., -9.81})
        .SetMaximumNonlinearIterations(8)
        .SetAbsoluteErrorTolerance(1e-6)
        .SetRelativeErrorTolerance(1e-5);

    // Read WindIO yaml file
    const YAML::Node wio = YAML::LoadFile("interfaces_test_files/IEA-15-240-RWT-aero.yaml");

    // WindIO components
    const auto& wio_blade = wio["components"]["blade"];
    const auto& wio_tower = wio["components"]["tower"];
    const auto& wio_drivetrain = wio["components"]["drivetrain"];
    const auto& wio_hub = wio["components"]["hub"];
    const auto& wio_yaw = wio["components"]["yaw"];

    //--------------------------------------------------------------------------
    // Build Turbine
    //--------------------------------------------------------------------------

    // Get turbine builder
    auto& turbine_builder = builder.Turbine();
    turbine_builder.SetAzimuthAngle(0.)
        .SetRotorApexToHub(0.)
        .SetHubDiameter(wio_hub["diameter"].as<double>())
        .SetConeAngle(wio_hub["cone_angle"].as<double>() * std::numbers::pi / 180.)
        .SetShaftTiltAngle(
            wio_drivetrain["outer_shape"]["uptilt"].as<double>() * std::numbers::pi / 180.
        )
        .SetTowerAxisToRotorApex(wio_drivetrain["outer_shape"]["overhang"].as<double>())
        .SetTowerTopToRotorApex(wio_drivetrain["outer_shape"]["distance_tt_hub"].as<double>())
        .SetGearBoxRatio(wio_drivetrain["gearbox"]["gear_ratio"].as<double>())
        .SetRotorSpeed(0.);

    //--------------------------------------------------------------------------
    // Build Blades
    //--------------------------------------------------------------------------

    // Loop through blades and set parameters
    for (auto j : std::views::iota(0U, n_blades)) {
        // Get the blade builder
        auto& blade_builder = turbine_builder.Blade(j);

        // Set blade parameters
        blade_builder.SetElementOrder(n_blade_nodes - 1).PrescribedRootMotion(false);

        // Add reference axis coordinates (WindIO uses Z-axis as reference axis)
        const auto ref_axis = wio_blade["reference_axis"];
        const auto axis_grid = ref_axis["x"]["grid"].as<std::vector<double>>();
        const auto x_values = ref_axis["x"]["values"].as<std::vector<double>>();
        const auto y_values = ref_axis["y"]["values"].as<std::vector<double>>();
        const auto z_values = ref_axis["z"]["values"].as<std::vector<double>>();
        for (auto i : std::views::iota(0U, axis_grid.size())) {
            blade_builder.AddRefAxisPoint(
                axis_grid[i], {x_values[i], y_values[i], z_values[i]},
                interfaces::components::ReferenceAxisOrientation::Z
            );
        }

        // Add reference axis twist
        const auto blade_twist = wio_blade["outer_shape"]["twist"];
        const auto twist_grid = blade_twist["grid"].as<std::vector<double>>();
        const auto twist_values = blade_twist["values"].as<std::vector<double>>();
        for (auto i : std::views::iota(0U, twist_grid.size())) {
            blade_builder.AddRefAxisTwist(twist_grid[i], -twist_values[i] * std::numbers::pi / 180.);
        }

        const auto inertia_matrix = wio_blade["structure"]["elastic_properties"]["inertia_matrix"];
        const auto stiffness_matrix =
            wio_blade["structure"]["elastic_properties"]["stiffness_matrix"];

        // Add blade section properties
        const auto k_grid = stiffness_matrix["grid"].as<std::vector<double>>();
        const auto m_grid = inertia_matrix["grid"].as<std::vector<double>>();
        const auto n_sections = k_grid.size();
        if (m_grid.size() != k_grid.size()) {
            throw std::runtime_error("stiffness and mass matrices not on same grid");
        }
        for (auto i : std::views::iota(0U, n_sections)) {
            if (abs(m_grid[i] - k_grid[i]) > 1e-8) {
                throw std::runtime_error("stiffness and mass matrices not on same grid");
            }
            const auto mass = inertia_matrix["mass"][i].as<double>();
            const auto cm_x = inertia_matrix["cm_x"][i].as<double>();
            const auto cm_y = inertia_matrix["cm_y"][i].as<double>();
            const auto i_cp = inertia_matrix["i_cp"][i].as<double>();
            const auto i_edge = inertia_matrix["i_edge"][i].as<double>();
            const auto i_flap = inertia_matrix["i_flap"][i].as<double>();
            const auto i_plr = inertia_matrix["i_plr"][i].as<double>();

            const auto k11 = stiffness_matrix["K11"][i].as<double>();
            const auto k12 = stiffness_matrix["K12"][i].as<double>();
            const auto k13 = stiffness_matrix["K13"][i].as<double>();
            const auto k14 = stiffness_matrix["K14"][i].as<double>();
            const auto k15 = stiffness_matrix["K15"][i].as<double>();
            const auto k16 = stiffness_matrix["K16"][i].as<double>();
            const auto k22 = stiffness_matrix["K22"][i].as<double>();
            const auto k23 = stiffness_matrix["K23"][i].as<double>();
            const auto k24 = stiffness_matrix["K24"][i].as<double>();
            const auto k25 = stiffness_matrix["K25"][i].as<double>();
            const auto k26 = stiffness_matrix["K26"][i].as<double>();
            const auto k33 = stiffness_matrix["K33"][i].as<double>();
            const auto k34 = stiffness_matrix["K34"][i].as<double>();
            const auto k35 = stiffness_matrix["K35"][i].as<double>();
            const auto k36 = stiffness_matrix["K36"][i].as<double>();
            const auto k44 = stiffness_matrix["K44"][i].as<double>();
            const auto k45 = stiffness_matrix["K45"][i].as<double>();
            const auto k46 = stiffness_matrix["K46"][i].as<double>();
            const auto k55 = stiffness_matrix["K55"][i].as<double>();
            const auto k56 = stiffness_matrix["K56"][i].as<double>();
            const auto k66 = stiffness_matrix["K66"][i].as<double>();

            blade_builder.AddSection(
                m_grid[i],
                {{
                    {mass, 0., 0., 0., 0., -mass * cm_y},
                    {0., mass, 0., 0., 0., mass * cm_x},
                    {0., 0., mass, mass * cm_y, -mass * cm_x, 0.},
                    {0., 0., mass * cm_y, i_edge, -i_cp, 0.},
                    {0., 0., -mass * cm_x, -i_cp, i_flap, 0.},
                    {-mass * cm_y, mass * cm_x, 0., 0., 0., i_plr},
                }},
                {{
                    {k11, k12, k13, k14, k15, k16},
                    {k12, k22, k23, k24, k25, k26},
                    {k13, k23, k33, k34, k35, k36},
                    {k14, k24, k34, k44, k45, k46},
                    {k15, k25, k35, k45, k55, k56},
                    {k16, k26, k36, k46, k56, k66},
                }},
                interfaces::components::ReferenceAxisOrientation::Z
            );
        }
    }

    //--------------------------------------------------------------------------
    // Build Tower
    //--------------------------------------------------------------------------

    // Get the tower builder
    auto& tower_builder = turbine_builder.Tower();

    // Set tower parameters
    tower_builder
        .SetElementOrder(n_tower_nodes - 1)  // Set element order to num nodes - 1
        .PrescribedRootMotion(false);        // Fix displacement of tower base node

    // Add reference axis coordinates (WindIO uses Z-axis as reference axis)
    const auto t_ref_axis = wio_tower["reference_axis"];
    const auto axis_grid = t_ref_axis["x"]["grid"].as<std::vector<double>>();
    const auto x_values = t_ref_axis["x"]["values"].as<std::vector<double>>();
    const auto y_values = t_ref_axis["y"]["values"].as<std::vector<double>>();
    const auto z_values = t_ref_axis["z"]["values"].as<std::vector<double>>();
    for (auto i : std::views::iota(0U, axis_grid.size())) {
        tower_builder.AddRefAxisPoint(
            axis_grid[i], {x_values[i], y_values[i], z_values[i]},
            interfaces::components::ReferenceAxisOrientation::Z
        );
    }

    // Set tower base position from first reference axis point
    turbine_builder.SetTowerBasePosition({x_values[0], y_values[0], z_values[0], 1., 0., 0., 0.});

    // Add reference axis twist (zero for tower)
    tower_builder.AddRefAxisTwist(0.0, 0.0).AddRefAxisTwist(1.0, 0.0);

    // Find the tower material properties
    const auto tower_diameter = wio_tower["outer_shape"]["outer_diameter"];
    const auto tower_wall_thickness = wio_tower["structure"]["layers"][0]["thickness"];
    const auto tower_material_name =
        wio_tower["structure"]["layers"][0]["material"].as<std::string>();

    YAML::Node tower_material;
    for (const auto& m : wio["materials"]) {
        if (m["name"] && m["name"].as<std::string>() == tower_material_name) {
            tower_material = m.as<YAML::Node>();
            break;
        }
    }
    if (!tower_material) {
        throw std::runtime_error(
            "Material '" + tower_material_name + "' not found in materials section"
        );
    }

    // Add tower section properties
    const auto elastic_modulus = tower_material["E"].as<double>();
    const auto shear_modulus = tower_material["G"].as<double>();
    const auto poisson_ratio = tower_material["nu"].as<double>();
    const auto density = tower_material["rho"].as<double>();
    for (auto i : std::views::iota(0U, tower_diameter["grid"].size())) {
        // Create section mass and stiffness matrices
        const auto section = beams::GenerateHollowCircleSection(
            tower_diameter["grid"][i].as<double>(), elastic_modulus, shear_modulus, density,
            tower_diameter["values"][i].as<double>(), tower_wall_thickness["values"][i].as<double>(),
            poisson_ratio
        );

        // Add section
        tower_builder.AddSection(
            tower_diameter["grid"][i].as<double>(), section.M_star, section.C_star,
            interfaces::components::ReferenceAxisOrientation::Z
        );
    }

    //--------------------------------------------------------------------------
    // Add mass elements
    //--------------------------------------------------------------------------

    // Get nacelle mass properties from WindIO
    const auto nacelle_props = wio_drivetrain["elastic_properties"];
    const auto nacelle_mass = nacelle_props["mass"].as<double>();
    const auto nacelle_inertia = nacelle_props["inertia"].as<std::vector<double>>();

    // Nacelle center of mass offset from yaw bearing
    const auto nacelle_cm_offset = nacelle_props["location"].as<std::vector<double>>();

    // Set the nacelle inertia matrix in the turbine builder
    turbine_builder.SetNacelleInertiaMatrix(
        {{{nacelle_mass, 0., 0., 0., 0., 0.},
          {0., nacelle_mass, 0., 0., 0., 0.},
          {0., 0., nacelle_mass, 0., 0., 0.},
          {0., 0., 0., nacelle_inertia[0], nacelle_inertia[3], nacelle_inertia[4]},
          {0., 0., 0., nacelle_inertia[3], nacelle_inertia[1], nacelle_inertia[5]},
          {0., 0., 0., nacelle_inertia[4], nacelle_inertia[5], nacelle_inertia[2]}}},
        {nacelle_cm_offset[0], nacelle_cm_offset[1], nacelle_cm_offset[2]}
    );

    // Get yaw bearing mass properties from WindIO
    const auto yaw_bearing_mass = wio_yaw["elastic_properties"]["mass"].as<double>();
    const auto yaw_bearing_inertia =
        wio_yaw["elastic_properties"]["inertia"].as<std::vector<double>>();

    // Set the yaw bearing inertia matrix in the turbine builder
    turbine_builder.SetYawBearingInertiaMatrix(
        {{{yaw_bearing_mass, 0., 0., 0., 0., 0.},
          {0., yaw_bearing_mass, 0., 0., 0., 0.},
          {0., 0., yaw_bearing_mass, 0., 0., 0.},
          {0., 0., 0., yaw_bearing_inertia[0], 0., 0.},
          {0., 0., 0., 0., yaw_bearing_inertia[1], 0.},
          {0., 0., 0., 0., 0., yaw_bearing_inertia[2]}}}
    );

    // Get generator rotational inertia and gearbox ratio from WindIO
    const auto generator_inertia =
        wio_drivetrain["generator"]["elastic_properties"]["inertia"].as<std::vector<double>>();
    const auto gearbox_ratio = wio_drivetrain["gearbox"]["gear_ratio"].as<double>();

    // Get hub mass properties from WindIO
    const auto hub_mass = wio_hub["elastic_properties"]["mass"].as<double>();
    const auto hub_inertia = wio_hub["elastic_properties"]["inertia"].as<std::vector<double>>();

    // Set the hub inertia matrix in the turbine builder
    turbine_builder.SetHubInertiaMatrix(
        {{{hub_mass, 0., 0., 0., 0., 0.},
          {0., hub_mass, 0., 0., 0., 0.},
          {0., 0., hub_mass, 0., 0., 0.},
          {0., 0., 0., hub_inertia[0] + (generator_inertia[0] * gearbox_ratio * gearbox_ratio),
           hub_inertia[3], hub_inertia[4]},
          {0., 0., 0., hub_inertia[3], hub_inertia[1], hub_inertia[5]},
          {0., 0., 0., hub_inertia[4], hub_inertia[5], hub_inertia[2]}}}
    );

    return builder;
}

// Applies the constant tower-top load and shaft torque used by the IEA-15 structure tests
void ApplyIEA15StructureLoads(interfaces::TurbineInterface& interface) {
    // Apply load to tower-top node
    interface.Turbine().tower.nodes.back().loads = {1e5, 0., 0., 0., 0., 0.};

    // Apply torque to turbine shaft
    interface.Turbine().rotor_torque_control = -1e8;
}

// Sets the time-dependent controls of the IEA-15 structure tests and takes step i
bool StepIEA15Structure(interfaces::TurbineInterface& interface, size_t i, double time_step) {
    // Calculate time
    const auto t{static_cast<double>(i) * time_step};

    // Set the pitch on blade 3
    interface.Turbine().blade_pitch_control[2] = t * 0.5;

    // Set the yaw angle
    interface.Turbine().yaw_control = t * 0.3;

    // Turn off the torque control after 500 steps
    if (i % 500 == 0) {
        interface.Turbine().rotor_torque_control = 0.;
    }

    // Take step
    return interface.Step();
}

}  // namespace

// This test builds the IEA-15-240-RWT turbine structure from WindIO yaml file
// and applies a tower load, generator torque, blade pitch, and yaw angle to test the
// structure's response.
TEST(TurbineInterfaceTest, IEA15_Structure) {
    const auto duration{0.1};        // Simulation duration in seconds
    const auto time_step{0.01};      // Time step for the simulation
    const auto write_output{false};  // Write output file

    // Create interface builder
    auto builder = MakeIEA15StructureBuilder(time_step);
    if (write_output) {
        builder.Outputs().SetOutputFilePath("TurbineInterfaceTest.IEA15_Structure");
    }

    //--------------------------------------------------------------------------
    // Interface
    //--------------------------------------------------------------------------

    // Build turbine interface
    auto interface = builder.Build();

    //--------------------------------------------------------------------------
    // Simulation
    //--------------------------------------------------------------------------

    ApplyIEA15StructureLoads(interface);

    // Calculate number of steps
    const auto n_steps{static_cast<size_t>(duration / time_step)};

    // Loop through solution iterations
    for (auto i : std::views::iota(1U, n_steps)) {
        ASSERT_EQ(StepIEA15Structure(interface, i, time_step), true);
    }

    // Check tower top position and orientation
    const auto& tower_top_node = interface.Turbine().tower.nodes.back();
    EXPECT_NEAR(tower_top_node.position[0], 0.0044904818857703487, 1e-10);
    EXPECT_NEAR(tower_top_node.position[1], 0.031240946200222067, 1e-10);
    EXPECT_NEAR(tower_top_node.position[2], 144.37008875632009, 1e-10);
    EXPECT_NEAR(tower_top_node.position[3], 0.7065811903478334, 1e-10);
    EXPECT_NEAR(tower_top_node.position[4], -0.0080805386295822734, 1e-10);
    EXPECT_NEAR(tower_top_node.position[5], -0.70755394843936126, 1e-10);
    EXPECT_NEAR(tower_top_node.position[6], -0.006718362148918397, 1e-10);
}

// This test checks that a simulation restarted from a checkpoint file resumes at the correct time
// step and reproduces the uninterrupted simulation, and that inconsistent restarts are rejected.
TEST(TurbineInterfaceTest, IEA15_Structure_Restart) {
    const auto time_step{0.01};       // Time step for the simulation
    const auto n_steps{20U};          // Total number of steps
    const auto checkpoint_step{10U};  // Step after which the checkpoint is written
    const auto checkpoint_path = std::string{"TurbineInterfaceTest.IEA15_Structure_Restart.chk"};
    const auto legacy_path = std::string{"TurbineInterfaceTest.IEA15_Structure_Restart.legacy.chk"};

    // Uninterrupted simulation, writing a checkpoint part way through
    auto checkpoint_position = std::array<double, 7>{};
    auto builder = MakeIEA15StructureBuilder(time_step);
    auto interface = builder.Build();
    ApplyIEA15StructureLoads(interface);
    for (auto i : std::views::iota(1U, n_steps + 1)) {
        ASSERT_TRUE(StepIEA15Structure(interface, i, time_step));
        if (i == checkpoint_step) {
            ASSERT_EQ(interface.GetTimeStepIndex(), checkpoint_step);
            interface.WriteCheckpointFile(checkpoint_path);
            checkpoint_position = interface.Turbine().tower.nodes.back().position;
        }
    }

    // Restarted simulation: the time step index comes from the checkpoint
    auto restart_builder = MakeIEA15StructureBuilder(time_step);
    restart_builder.Turbine().SetRestartFilePath(checkpoint_path);
    auto restarted = restart_builder.Build();
    EXPECT_EQ(restarted.GetTimeStepIndex(), checkpoint_step);
    ApplyIEA15StructureLoads(restarted);
    for (auto i : std::views::iota(checkpoint_step + 1, n_steps + 1)) {
        ASSERT_TRUE(StepIEA15Structure(restarted, i, time_step));
    }
    EXPECT_EQ(restarted.GetTimeStepIndex(), n_steps);

    // Restarted simulation reproduces the uninterrupted one
    const auto& expected_node = interface.Turbine().tower.nodes.back();
    const auto& actual_node = restarted.Turbine().tower.nodes.back();
    for (auto k : std::views::iota(0U, 7U)) {
        EXPECT_NEAR(actual_node.position[k], expected_node.position[k], 1e-12);
    }
    EXPECT_NEAR(restarted.CalculateAzimuthAngle(), interface.CalculateAzimuthAngle(), 1e-12);
    EXPECT_NEAR(restarted.CalculateRotorSpeed(), interface.CalculateRotorSpeed(), 1e-12);

    // A start time that matches the checkpoint time is accepted
    {
        auto matching_builder = MakeIEA15StructureBuilder(time_step);
        matching_builder.Turbine()
            .SetRestartFilePath(checkpoint_path)
            .SetStartTime(checkpoint_step * time_step);
        EXPECT_EQ(matching_builder.Build().GetTimeStepIndex(), checkpoint_step);
    }

    // Controller initialization uses the checkpoint time with the default start time
    {
        auto controller_restart_builder = MakeIEA15StructureBuilder(time_step);
        controller_restart_builder.Turbine()
            .SetRestartFilePath(checkpoint_path);
        controller_restart_builder.Controller()
            .EnableController()
            .EnablePitchControl()
            .SetTimeStep(time_step)
            .SetLibraryPath("./DISCON_ROTOR_TEST_CONTROLLER.dll")
            .SetFunctionName("PITCH_CONTROLLER")
            .SetInputFilePath("test_input_file")
            .SetOutputFilePath("test_output_file");

        auto controller_restart = controller_restart_builder.Build();
        EXPECT_NEAR(
            controller_restart.Turbine().blade_pitch_control[0],
            2. * std::numbers::pi * checkpoint_step * time_step / 3.,
            1e-6
        );
    }

    // Controller initialization also uses the checkpoint time when it is explicitly matched
    {
        auto controller_restart_builder = MakeIEA15StructureBuilder(time_step);
        controller_restart_builder.Turbine()
            .SetRestartFilePath(checkpoint_path)
            .SetStartTime(checkpoint_step * time_step);
        controller_restart_builder.Controller()
            .EnableController()
            .EnablePitchControl()
            .SetTimeStep(time_step)
            .SetLibraryPath("./DISCON_ROTOR_TEST_CONTROLLER.dll")
            .SetFunctionName("PITCH_CONTROLLER")
            .SetInputFilePath("test_input_file")
            .SetOutputFilePath("test_output_file");

        auto controller_restart = controller_restart_builder.Build();
        EXPECT_NEAR(
            controller_restart.Turbine().blade_pitch_control[0],
            2. * std::numbers::pi * checkpoint_step * time_step / 3.,
            1e-6
        );
    }

    // A start time that does not match the checkpoint time is rejected
    {
        auto mismatched_builder = MakeIEA15StructureBuilder(time_step);
        mismatched_builder.Turbine().SetRestartFilePath(checkpoint_path).SetStartTime(0.05);
        EXPECT_THROW(std::ignore = mismatched_builder.Build(), std::invalid_argument);
    }

    // Restarting with a different time step size is rejected
    {
        auto changed_dt_builder = MakeIEA15StructureBuilder(2. * time_step);
        changed_dt_builder.Turbine().SetRestartFilePath(checkpoint_path);
        EXPECT_THROW(std::ignore = changed_dt_builder.Build(), std::invalid_argument);

        // The current state is left unchanged when the checkpoint is rejected
        auto changed_dt = MakeIEA15StructureBuilder(2. * time_step).Build();
        const auto position = changed_dt.Turbine().tower.nodes.back().position;
        EXPECT_THROW(changed_dt.ReadCheckpointFile(checkpoint_path), std::invalid_argument);
        EXPECT_EQ(changed_dt.Turbine().tower.nodes.back().position, position);
        EXPECT_EQ(changed_dt.GetTimeStepIndex(), 0U);
    }

    // Checkpoints written before the time-integration block existed are still read; the time
    // step index is left unchanged
    {
        std::filesystem::copy_file(
            checkpoint_path, legacy_path, std::filesystem::copy_options::overwrite_existing
        );
        const auto time_block_size = sizeof(uint64_t) + sizeof(uint64_t) + sizeof(double);
        std::filesystem::resize_file(
            legacy_path, std::filesystem::file_size(legacy_path) - time_block_size
        );
        auto legacy = MakeIEA15StructureBuilder(time_step).Build();
        EXPECT_FALSE(legacy.ReadCheckpointFile(legacy_path));
        EXPECT_EQ(legacy.GetTimeStepIndex(), 0U);
        EXPECT_EQ(legacy.Turbine().tower.nodes.back().position, checkpoint_position);
    }

    std::filesystem::remove(checkpoint_path);
    std::filesystem::remove(legacy_path);
}

}  // namespace kynema_fmb::tests
