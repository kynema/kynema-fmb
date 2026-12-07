#pragma once

#include <array>
#include <cstddef>
#include <iosfwd>
#include <span>
#include <vector>

#include "aerodynamics_input.hpp"

/**
 * @file unsteady_aerodynamics.hpp
 * @brief Beddoes-Leishman 4-state dynamic stall model (OpenFAST `UAMod=4`)
 *
 * @details
 * Theory: Branlard et al. (2022), "Dynamic inflow and unsteady aerodynamics models for modal and
 * stability analyses in OpenFAST", and the OpenFAST UnsteadyAero theory documentation.
 *
 * State equation (per aerodynamic section):
 * @f{align*}{
 *   \dot{x}_1 &= -T_u^{-1} b_1 x_1 + T_u^{-1} b_1 A_1 \alpha_{34} \\
 *   \dot{x}_2 &= -T_u^{-1} b_2 x_2 + T_u^{-1} b_2 A_2 \alpha_{34} \\
 *   \dot{x}_3 &= -T_p^{-1} x_3 + T_p^{-1} C_l^p \\
 *   \dot{x}_4 &= -T_f^{-1} x_4 + T_f^{-1} f_s^{st}(\alpha_F), \quad x_4 \in [0, 1]
 * @f}
 *
 * Section 2D coordinate system (OpenFAST convention) expressed in the Kynema-FMB section frame
 * (local x along the span, local y along the chord toward the trailing edge):
 *  - chordwise axis (toward trailing edge)   = +local y
 *  - normal axis (toward suction side)       = -local z
 *  - pitch axis (positive nose-up rotation)  = +local x
 *
 * ---------------------------------------------------------------------------------------------
 * Memory / storage layout
 * ---------------------------------------------------------------------------------------------
 * Steady blade-element aerodynamics is memoryless: each load evaluation depends only on the
 * current kinematics and inflow. The unsteady model, in contrast, carries a time history in the
 * form of four states per aerodynamic section. All of that history lives in one
 * UnsteadyAerodynamics object per aerodynamic body (owned by AerodynamicBody as a
 * std::optional, empty when unsteady aerodynamics is disabled):
 *
 *   UnsteadyAerodynamics
 *   |- constants    : model constants (Wagner constants, time constants)        [immutable]
 *   |- sections     : per-section parameters derived once from static polars    [immutable]
 *   |- state_prev   : states + inputs at the last committed (converged) time t_n [history]
 *   |- state        : states + inputs at the current evaluation time t_{n+1}    [trial]
 *   `- state_save   : copy of state_prev used by SaveState()/RestoreState()     [checkpoint]
 *
 * This mirrors the structural State (q_prev / q) and the TurbineInterface::state_save pattern:
 *  - Evaluate(time, inputs) integrates from state_prev to `time` and writes the result into
 *    `state`. It never modifies state_prev, so it may be called repeatedly at the same time (e.g.
 *    in a predictor-corrector or nonlinear iteration loop) with identical results.
 *  - CommitStep() promotes `state` to `state_prev`; call once per accepted time step.
 *  - SaveState()/RestoreState() copy state_prev to/from state_save.
 *  - WriteToFile()/ReadFromFile() serialize state_prev for checkpoint/restart.
 */

namespace kynema_fmb::interfaces::components {

/// @brief Number of states per section in the Beddoes-Leishman 4-state model
inline constexpr size_t kUnsteadyAeroNumStates{4U};

/// @brief Static airfoil polar data with angle of attack in radians (sorted, ascending)
struct StaticPolar {
    std::vector<double> aoa;
    std::vector<double> cl;
    std::vector<double> cd;
    std::vector<double> cm;
};

/// @brief Static polar coefficients interpolated at one angle of attack
struct PolarCoefficients {
    double cl{};
    double cd{};
    double cm{};
};

/**
 * @brief Linearly interpolate static polar coefficients at a given angle of attack
 * @details Values outside of the polar range are clamped to the end values
 */
PolarCoefficients InterpolateStaticPolar(
    double alpha, std::span<const double> aoa, std::span<const double> cl,
    std::span<const double> cd, std::span<const double> cm
);

/// @brief Linearly interpolate a tabulated function (clamped at the ends)
double InterpolateTable(double x, std::span<const double> xs, std::span<const double> ys);

/// @brief Default airfoil parameters derived from the static polars
struct UnsteadyAeroPolarDefaults {
    double alpha0{};       ///< Zero lift angle of attack [rad]
    double cl_alpha{};     ///< Lift curve slope [1/rad]
    double cd0{};          ///< Minimum drag coefficient for |alpha| <= 20 deg
    double alpha_cd0{};    ///< Angle of attack at which cd0 occurs [rad]
    double alpha_upper{};  ///< Upper limit of the linear region of the Cn curve [rad]
    double alpha_lower{};  ///< Lower limit of the linear region of the Cn curve [rad]
};

/**
 * @brief Compute default alpha0 and cl_alpha (and supporting values) from a static polar
 * following the procedure of the OpenFAST AirfoilInfo module and welib
 */
UnsteadyAeroPolarDefaults CalculateUnsteadyAeroPolarDefaults(const StaticPolar& polar);

/**
 * @brief Compute the steady separation function f_s^st on the polar angle of attack grid
 * @details Kirchhoff flat plate separation point, f = 1 at alpha0, dropping to 0 away from
 * alpha0; once f reaches 0 on either side of alpha0 it remains 0.
 */
std::vector<double> CalculateSeparationFunction(
    const StaticPolar& polar, double alpha0, double cl_alpha
);

/// @brief Compute the fully separated lift coefficient on the polar angle of attack grid
std::vector<double> CalculateFullySeparatedLift(
    const StaticPolar& polar, std::span<const double> f_st, double alpha0, double cl_alpha
);

/**
 * @brief Constant (time-invariant) parameters for one aerodynamic section
 * @details Computed once at construction from the static polars and section geometry.
 */
struct UnsteadyAeroSectionParameters {
    /// @brief If false, this section uses the steady polars (e.g. cylinders with no lift slope)
    bool is_active{false};
    double chord{};             ///< Section chord [m]
    double d34{};               ///< Distance from aerodynamic center to 3/4 point [m]
    double alpha0{};            ///< Zero lift angle of attack [rad]
    double cl_alpha{};          ///< Lift curve slope [1/rad]
    double cd_alpha0{};         ///< Static drag coefficient at alpha0
    StaticPolar polar;          ///< Static polar
    std::vector<double> f_st;   ///< Steady separation function on polar.aoa
    std::vector<double> cl_fs;  ///< Fully separated lift coefficient on polar.aoa
};

/**
 * @brief Build the section parameters from section input data
 * @param section Aerodynamic section input (polars, chord, optional alpha0/cl_alpha overrides)
 * @param constants Unsteady aerodynamics model constants
 */
UnsteadyAeroSectionParameters CalculateUnsteadyAeroSectionParameters(
    const AerodynamicSection& section, const UnsteadyAerodynamicsInput& constants
);

/// @brief Kinematic inputs to the model for one section at one instant
struct UnsteadyAeroSectionInputs {
    double alpha_ac{};  ///< Angle of attack at the aerodynamic center [rad]
    double alpha_34{};  ///< Angle of attack at the 3/4 chord point [rad]
    double u_ac{};      ///< Relative velocity norm at the aerodynamic center [m/s]
    double omega{};     ///< Section pitching rate, positive nose-up [rad/s]
};

/// @brief Dynamic airfoil coefficients produced by the model
struct UnsteadyAeroCoefficients {
    double cl{};
    double cd{};
    double cm{};
};

using UnsteadyAeroSectionStates = std::array<double, kUnsteadyAeroNumStates>;

/// @brief T_u = c / (2 U_ac), clamped to [T_u_min, T_u_max]
double CalculateUnsteadyAeroTu(
    double chord, double u_ac, const UnsteadyAerodynamicsInput& constants
);

/// @brief States corresponding to steady conditions for the given (constant) inputs
UnsteadyAeroSectionStates CalculateUnsteadyAeroSteadyStates(
    const UnsteadyAeroSectionParameters& params, const UnsteadyAeroSectionInputs& inputs,
    const UnsteadyAerodynamicsInput& constants
);

/// @brief Right hand side of the state equation, dx/dt = f(x, u)
UnsteadyAeroSectionStates CalculateUnsteadyAeroStateDerivative(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs, const UnsteadyAerodynamicsInput& constants
);

/**
 * @brief Advance the states over [t, t + dt] with 4th order Runge-Kutta
 * @details Inputs are linearly interpolated between the start (inputs_0) and end (inputs_1) of
 * the interval. x4 is clamped to [0, 1] after integration.
 */
UnsteadyAeroSectionStates IntegrateUnsteadyAeroStates(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs_0, const UnsteadyAeroSectionInputs& inputs_1, double dt,
    const UnsteadyAerodynamicsInput& constants
);

/// @brief Output equation: dynamic lift, drag, and moment coefficients from states and inputs
UnsteadyAeroCoefficients CalculateUnsteadyAeroCoefficients(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs, const UnsteadyAerodynamicsInput& constants
);

/**
 * @brief Model states and the inputs they were computed with, for all sections of a body, at a
 * single time level
 */
struct UnsteadyAeroStates {
    double time{0.};                                ///< Time of this snapshot [s]
    bool is_initialized{false};                     ///< False until the first evaluation
    std::vector<UnsteadyAeroSectionStates> x;       ///< States [x1, x2, x3, x4] per section
    std::vector<UnsteadyAeroSectionInputs> inputs;  ///< Inputs per section at `time`

    UnsteadyAeroStates() = default;
    explicit UnsteadyAeroStates(size_t n_sections) : x(n_sections), inputs(n_sections) {}
};

/**
 * @brief Unsteady aerodynamics model for all sections of one aerodynamic body
 * @details See the file documentation for the memory/storage layout and calling sequence.
 */
class UnsteadyAerodynamics {
public:
    UnsteadyAerodynamicsInput constants;                  ///< Model constants
    std::vector<UnsteadyAeroSectionParameters> sections;  ///< Per-section parameters

    UnsteadyAeroStates state_prev;  ///< Committed states at the start of the current step
    UnsteadyAeroStates state;       ///< States at the latest evaluation time
    UnsteadyAeroStates state_save;  ///< Saved copy of state_prev (predictor-corrector)

    /// @brief Dynamic coefficients from the latest evaluation (output)
    std::vector<UnsteadyAeroCoefficients> coefficients;

    UnsteadyAerodynamics(
        std::span<const AerodynamicSection> section_inputs,
        const UnsteadyAerodynamicsInput& model_constants
    );

    [[nodiscard]] size_t NumberOfSections() const { return sections.size(); }

    /**
     * @brief Advance from state_prev to `time` with the given inputs and compute the dynamic
     * coefficients
     *
     * @details On the first call (state_prev not initialized) the states are set to their steady
     * values for `inputs`. state_prev is not modified.
     *
     * @param time Current simulation time [s]; must be >= state_prev.time
     * @param inputs Kinematic inputs for each section at `time`
     */
    void Evaluate(double time, std::span<const UnsteadyAeroSectionInputs> inputs);

    /// @brief Accept the latest evaluation as the new history (state_prev = state)
    void CommitStep();

    /// @brief Save the committed history for a later RestoreState()
    void SaveState();

    /// @brief Restore the committed history saved by SaveState()
    void RestoreState();

    /// @brief Write the committed history (state_prev) to a binary stream
    void WriteToFile(std::ostream& output) const;

    /// @brief Read the committed history (state_prev) from a binary stream
    void ReadFromFile(std::istream& input);
};

}  // namespace kynema_fmb::interfaces::components
