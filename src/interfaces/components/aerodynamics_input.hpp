#pragma once

#include <optional>
#include <vector>

namespace kynema_fmb::interfaces::components {

/**
 * @brief Selects the dynamic stall / unsteady airfoil aerodynamics model
 *
 * @details Only the Beddoes-Leishman 4-state (incompressible) model, corresponding to
 * `UAMod=4` in OpenFAST, is currently available. The enumeration exists so that additional
 * models (e.g., data-driven/ML models) can be added without changing the input structure.
 */
enum class UnsteadyAerodynamicsModel : unsigned char {
    BeddoesLeishman4State,  ///< Beddoes-Leishman 4-state model (OpenFAST UAMod=4)
};

/**
 * @brief Configuration of the unsteady aerodynamics (dynamic stall) model
 *
 * @details When `is_enabled` is false (default) the aerodynamics component uses the steady
 * blade-element formulation, which requires no time history. When true, every aerodynamic body
 * carries the model states described in unsteady_aerodynamics.hpp.
 *
 * Default constants are those of Branlard et al. (2022).
 */
struct UnsteadyAerodynamicsInput {
    bool is_enabled{false};  ///< Enable unsteady aerodynamics
    UnsteadyAerodynamicsModel model{UnsteadyAerodynamicsModel::BeddoesLeishman4State};

    double A1{0.165};       ///< Wagner function constant A1
    double A2{0.335};       ///< Wagner function constant A2
    double b1{0.0455};      ///< Wagner function constant b1
    double b2{0.3};         ///< Wagner function constant b2
    double T_f0{3.};        ///< Dimensionless time constant for trailing edge separation
    double T_p0{1.7};       ///< Dimensionless time constant for boundary layer pressure lag
    double T_u_min{0.001};  ///< Lower bound on T_u = c / (2 U_ac) [s]
    double T_u_max{50.};    ///< Upper bound on T_u = c / (2 U_ac) [s]

    /// @brief Distance from the aerodynamic center to the "3/4 chord" point, as a fraction of the
    /// chord. The default of 0.5 places the point at the 3/4 chord for an aerodynamic center at
    /// the 1/4 chord (OpenFAST default).
    double d34_over_chord{0.5};

    /// @brief Sections whose lift curve slope [1/rad] is below this value (e.g. cylinders and
    /// near-cylindrical root sections) use the steady polars instead of the unsteady model
    double cl_alpha_min{0.1};
};

struct AerodynamicSection {
    size_t id{};
    double s{};
    double chord{};
    double section_offset_x{};
    double section_offset_y{};
    double aerodynamic_center{};
    double twist{};
    std::vector<double> aoa;
    std::vector<double> cl;
    std::vector<double> cd;
    std::vector<double> cm;

    /// @brief Optional zero-lift angle of attack [rad] used by unsteady aerodynamics. If not set,
    /// it is computed from the static polars.
    std::optional<double> ua_alpha0;

    /// @brief Optional lift curve slope [1/rad] used by unsteady aerodynamics. If not set, it is
    /// computed from the static polars.
    std::optional<double> ua_cl_alpha;

    AerodynamicSection() = default;

    AerodynamicSection(
        size_t id_, double s_, double chord_, double section_offset_x_, double section_offset_y_,
        double aerodynamic_center_, double twist_, const std::vector<double>& aoa_,
        const std::vector<double>& cl_, const std::vector<double>& cd_,
        const std::vector<double>& cm_
    )
        : id(id_),
          s(s_),
          chord(chord_),
          section_offset_x(section_offset_x_),
          section_offset_y(section_offset_y_),
          aerodynamic_center(aerodynamic_center_),
          twist(twist_),
          aoa(aoa_),
          cl(cl_),
          cd(cd_),
          cm(cm_) {}
};

struct AerodynamicBodyInput {
    size_t id{};
    std::vector<size_t> beam_node_ids;
    std::vector<AerodynamicSection> aero_sections;
    UnsteadyAerodynamicsInput unsteady;
    AerodynamicBodyInput(
        size_t id_val, const std::vector<size_t>& node_ids,
        const std::vector<AerodynamicSection>& sections,
        const UnsteadyAerodynamicsInput& unsteady_input = {}
    )
        : id(id_val), beam_node_ids(node_ids), aero_sections(sections), unsteady(unsteady_input) {}
};

class AerodynamicsInput {
public:
    bool is_enabled = false;
    std::vector<std::vector<AerodynamicSection>> aero_inputs;
    std::vector<size_t> airfoil_map;
    UnsteadyAerodynamicsInput unsteady;
};
}  // namespace kynema_fmb::interfaces::components
