#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <sstream>
#include <vector>

#include <gtest/gtest.h>

#include "interfaces/components/aerodynamics.hpp"
#include "interfaces/components/unsteady_aerodynamics.hpp"

namespace kynema_fmb::tests {

using namespace kynema_fmb::interfaces::components;

namespace {

constexpr auto kDeg = std::numbers::pi / 180.;
constexpr auto kAlpha0 = -2. * kDeg;
constexpr auto kClAlpha = 2. * std::numbers::pi;

/// Synthetic separation function: attached within 8 deg of alpha0, linear drop to 0 at 20 deg
double SyntheticSeparation(double alpha) {
    const auto d = std::abs(alpha - kAlpha0);
    if (d <= 8. * kDeg) {
        return 1.;
    }
    if (d >= 20. * kDeg) {
        return 0.;
    }
    return 1. - ((d - 8. * kDeg) / (12. * kDeg));
}

/// Polar generated from the Kirchhoff flat plate relation Cl = Cl_alpha (a - a0) ((1+sqrt f)/2)^2
AerodynamicSection KirchhoffSection(double chord = 2.) {
    auto aoa = std::vector<double>{};
    auto cl = std::vector<double>{};
    auto cd = std::vector<double>{};
    auto cm = std::vector<double>{};
    for (auto i = -30; i <= 30; ++i) {
        const auto a = static_cast<double>(i) * kDeg;
        const auto f = SyntheticSeparation(a);
        aoa.push_back(a);
        cl.push_back(kClAlpha * (a - kAlpha0) * std::pow(.5 * (1. + std::sqrt(f)), 2));
        cd.push_back(.01 + (.5 * (1. - f)));
        cm.push_back(-.05 - (.1 * (1. - f)));
    }
    return {0U, 0., chord, 0., 0., .25, 0., aoa, cl, cd, cm};
}

UnsteadyAerodynamicsInput EnabledInput() {
    auto input = UnsteadyAerodynamicsInput{};
    input.is_enabled = true;
    return input;
}

UnsteadyAeroSectionInputs SteadyInputs(double alpha, double u) {
    return {.alpha_ac = alpha, .alpha_34 = alpha, .u_ac = u, .omega = 0.};
}

}  // namespace

//------------------------------------------------------------------------------
// Polar preprocessing
//------------------------------------------------------------------------------

TEST(UnsteadyAerodynamicsTest, InterpolateTableClampsAndInterpolates) {
    const auto xs = std::vector{0., 1., 3.};
    const auto ys = std::vector{1., 3., -1.};
    EXPECT_DOUBLE_EQ(InterpolateTable(-1., xs, ys), 1.);
    EXPECT_DOUBLE_EQ(InterpolateTable(.5, xs, ys), 2.);
    EXPECT_DOUBLE_EQ(InterpolateTable(2., xs, ys), 1.);
    EXPECT_DOUBLE_EQ(InterpolateTable(5., xs, ys), -1.);
}

TEST(UnsteadyAerodynamicsTest, PolarDefaultsRecoverAlpha0AndLiftSlope) {
    const auto section = KirchhoffSection();
    const auto polar = StaticPolar{section.aoa, section.cl, section.cd, section.cm};
    const auto defaults = CalculateUnsteadyAeroPolarDefaults(polar);

    EXPECT_NEAR(defaults.cl_alpha, kClAlpha, 1.e-10);
    EXPECT_NEAR(defaults.alpha0, kAlpha0, 1.e-10);
    EXPECT_NEAR(defaults.cd0, .01, 1.e-14);
    // Linear region bounds lie around the end of the attached region (alpha0 +/- 8 deg)
    EXPECT_GT(defaults.alpha_upper, kAlpha0 + 5. * kDeg);
    EXPECT_LT(defaults.alpha_upper, kAlpha0 + 12. * kDeg);
    EXPECT_LT(defaults.alpha_lower, kAlpha0 - 5. * kDeg);
    EXPECT_GT(defaults.alpha_lower, kAlpha0 - 12. * kDeg);
}

TEST(UnsteadyAerodynamicsTest, SeparationFunctionRecoversKirchhoffPolar) {
    const auto section = KirchhoffSection();
    const auto polar = StaticPolar{section.aoa, section.cl, section.cd, section.cm};
    const auto f_st = CalculateSeparationFunction(polar, kAlpha0, kClAlpha);
    for (auto i = 0U; i < polar.aoa.size(); ++i) {
        EXPECT_NEAR(f_st[i], SyntheticSeparation(polar.aoa[i]), 1.e-12) << "index " << i;
    }

    // Fully separated lift: Cl_fs = (Cl - Cl_inv f) / (1 - f), Cl / 2 where attached
    const auto cl_fs = CalculateFullySeparatedLift(polar, f_st, kAlpha0, kClAlpha);
    for (auto i = 0U; i < polar.aoa.size(); ++i) {
        const auto cl_inv = kClAlpha * (polar.aoa[i] - kAlpha0);
        if (f_st[i] >= 1.) {
            EXPECT_NEAR(cl_fs[i], .5 * polar.cl[i], 1.e-12);
        } else {
            // Reconstruct static lift from f and Cl_fs
            EXPECT_NEAR((f_st[i] * cl_inv) + ((1. - f_st[i]) * cl_fs[i]), polar.cl[i], 1.e-12);
        }
    }
}

TEST(UnsteadyAerodynamicsTest, SectionParametersUseOverrides) {
    auto section = KirchhoffSection();
    section.ua_alpha0 = 0.01;
    section.ua_cl_alpha = 6.;
    const auto params = CalculateUnsteadyAeroSectionParameters(section, EnabledInput());
    EXPECT_TRUE(params.is_active);
    EXPECT_DOUBLE_EQ(params.alpha0, 0.01);
    EXPECT_DOUBLE_EQ(params.cl_alpha, 6.);
    EXPECT_DOUBLE_EQ(params.d34, .5 * section.chord);
}

TEST(UnsteadyAerodynamicsTest, CylinderSectionIsInactive) {
    const auto aoa = std::vector{-std::numbers::pi, 0., std::numbers::pi};
    const auto zeros = std::vector{0., 0., 0.};
    const auto cd = std::vector{.6, .6, .6};
    const auto section = AerodynamicSection{0U, 0., 5., 0., 0., .5, 0., aoa, zeros, cd, zeros};
    const auto params = CalculateUnsteadyAeroSectionParameters(section, EnabledInput());
    EXPECT_FALSE(params.is_active);

    // Near-cylindrical section with a very small lift slope is also treated as steady
    const auto cl_small = std::vector{-1.e-3, 0., 1.e-3};
    const auto near_cylinder =
        AerodynamicSection{0U, 0., 5., 0., 0., .5, 0., aoa, cl_small, cd, zeros};
    EXPECT_FALSE(CalculateUnsteadyAeroSectionParameters(near_cylinder, EnabledInput()).is_active);

    auto ua = UnsteadyAerodynamics(std::array{section}, EnabledInput());
    ua.Evaluate(0., std::array{SteadyInputs(.3, 10.)});
    EXPECT_DOUBLE_EQ(ua.coefficients[0].cl, 0.);
    EXPECT_DOUBLE_EQ(ua.coefficients[0].cd, .6);
}

//------------------------------------------------------------------------------
// Model equations
//------------------------------------------------------------------------------

TEST(UnsteadyAerodynamicsTest, TuIsClamped) {
    const auto constants = EnabledInput();
    EXPECT_DOUBLE_EQ(CalculateUnsteadyAeroTu(2., 10., constants), .1);
    EXPECT_DOUBLE_EQ(CalculateUnsteadyAeroTu(2., 1.e6, constants), constants.T_u_min);
    EXPECT_DOUBLE_EQ(CalculateUnsteadyAeroTu(2., 0., constants), constants.T_u_max);
}

TEST(UnsteadyAerodynamicsTest, SteadyStatesReproduceStaticPolar) {
    const auto constants = EnabledInput();
    const auto params = CalculateUnsteadyAeroSectionParameters(KirchhoffSection(), constants);
    // Evaluate at polar grid points, attached, separating, and fully separated
    for (const auto alpha_deg : {-25., -12., -3., 0., 4., 9., 13., 17., 24.}) {
        const auto alpha = alpha_deg * kDeg;
        const auto inputs = SteadyInputs(alpha, 30.);
        const auto x = CalculateUnsteadyAeroSteadyStates(params, inputs, constants);

        const auto dxdt = CalculateUnsteadyAeroStateDerivative(x, params, inputs, constants);
        for (const auto d : dxdt) {
            EXPECT_NEAR(d, 0., 1.e-9) << "alpha = " << alpha_deg;
        }

        const auto c = CalculateUnsteadyAeroCoefficients(x, params, inputs, constants);
        const auto st = InterpolateStaticPolar(
            alpha, params.polar.aoa, params.polar.cl, params.polar.cd, params.polar.cm
        );
        EXPECT_NEAR(c.cl, st.cl, 1.e-10) << "alpha = " << alpha_deg;
        EXPECT_NEAR(c.cd, st.cd, 1.e-10) << "alpha = " << alpha_deg;
        EXPECT_NEAR(c.cm, st.cm, 1.e-10) << "alpha = " << alpha_deg;
    }
}

TEST(UnsteadyAerodynamicsTest, WakeStatesMatchAnalyticStepResponse) {
    const auto constants = EnabledInput();
    const auto params = CalculateUnsteadyAeroSectionParameters(KirchhoffSection(), constants);
    const auto u = 20.;
    const auto t_u = params.chord / (2. * u);

    // Start from steady state at 2 deg, then step to 4 deg (attached flow)
    auto x = CalculateUnsteadyAeroSteadyStates(params, SteadyInputs(2. * kDeg, u), constants);
    const auto x0 = x;
    const auto step = SteadyInputs(4. * kDeg, u);
    const auto dt = .01;
    for (auto n = 1; n <= 50; ++n) {
        x = IntegrateUnsteadyAeroStates(x, params, step, step, dt, constants);
        const auto t = n * dt;
        const auto x1 = (constants.A1 * step.alpha_34) + ((x0[0] - (constants.A1 * step.alpha_34)) *
                                                          std::exp(-constants.b1 * t / t_u));
        const auto x2 = (constants.A2 * step.alpha_34) + ((x0[1] - (constants.A2 * step.alpha_34)) *
                                                          std::exp(-constants.b2 * t / t_u));
        EXPECT_NEAR(x[0], x1, 1.e-9);
        EXPECT_NEAR(x[1], x2, 1.e-9);
    }
}

TEST(UnsteadyAerodynamicsTest, LargeTimeStepIsStable) {
    const auto constants = EnabledInput();
    const auto params = CalculateUnsteadyAeroSectionParameters(KirchhoffSection(.2), constants);
    // T_u = 0.2 / (2 * 100) = 1e-3 -> very stiff relative to dt
    const auto inputs = SteadyInputs(15. * kDeg, 100.);
    auto x = CalculateUnsteadyAeroSteadyStates(params, SteadyInputs(0., 100.), constants);
    for (auto n = 0; n < 20; ++n) {
        x = IntegrateUnsteadyAeroStates(x, params, inputs, inputs, .05, constants);
    }
    const auto x_ss = CalculateUnsteadyAeroSteadyStates(params, inputs, constants);
    for (auto i = 0U; i < kUnsteadyAeroNumStates; ++i) {
        EXPECT_NEAR(x[i], x_ss[i], 1.e-8);
    }
}

TEST(UnsteadyAerodynamicsTest, PitchingAirfoilShowsHysteresis) {
    auto ua = UnsteadyAerodynamics(std::array{KirchhoffSection()}, EnabledInput());
    const auto u = 10.;
    const auto chord = 2.;
    const auto k = .1;                   // reduced frequency k = omega c / (2 U)
    const auto w = 2. * k * u / chord;   // [rad/s]
    const auto alpha_mean = 10. * kDeg;  // oscillate through stall
    const auto amplitude = 8. * kDeg;
    const auto period = 2. * std::numbers::pi / w;
    const auto n_per_cycle = size_t{400};
    const auto dt = period / static_cast<double>(n_per_cycle);

    const auto inputs_at = [&](double t) {
        const auto alpha = alpha_mean + (amplitude * std::sin(w * t));
        const auto alpha_dot = amplitude * w * std::cos(w * t);
        // Pitching about the aerodynamic center: alpha_34 = alpha + omega d34 / U
        return UnsteadyAeroSectionInputs{
            .alpha_ac = alpha,
            .alpha_34 = alpha + std::atan(alpha_dot * ua.sections[0].d34 / u),
            .u_ac = u,
            .omega = alpha_dot,
        };
    };

    auto cl = std::vector<double>{};
    for (auto n = size_t{0}; n <= 6 * n_per_cycle; ++n) {
        const auto t = static_cast<double>(n) * dt;
        ua.Evaluate(t, std::array{inputs_at(t)});
        ua.CommitStep();
        cl.push_back(ua.coefficients[0].cl);
        EXPECT_GE(ua.state.x[0][3], 0.);
        EXPECT_LE(ua.state.x[0][3], 1.);
    }

    // Periodic once the slow wake mode (time constant T_u / b1 ~ 2.2 s) has decayed
    for (auto n = size_t{0}; n < n_per_cycle; ++n) {
        EXPECT_NEAR(cl[5 * n_per_cycle + n], cl[4 * n_per_cycle + n], 1.e-5);
    }

    // At the mean angle of attack, the upstroke (t = 0) and downstroke (t = T/2) lift differ
    const auto cl_up = cl[5 * n_per_cycle];
    const auto cl_down = cl[5 * n_per_cycle + n_per_cycle / 2];
    EXPECT_GT(std::abs(cl_up - cl_down), .1);
}

//------------------------------------------------------------------------------
// State storage: evaluate / commit / save / restore / checkpoint
//------------------------------------------------------------------------------

TEST(UnsteadyAerodynamicsTest, EvaluateDoesNotModifyHistory) {
    auto ua = UnsteadyAerodynamics(std::array{KirchhoffSection()}, EnabledInput());

    // First evaluation initializes to steady states but does not commit
    ua.Evaluate(0., std::array{SteadyInputs(2. * kDeg, 20.)});
    EXPECT_TRUE(ua.state.is_initialized);
    EXPECT_FALSE(ua.state_prev.is_initialized);
    ua.CommitStep();
    EXPECT_TRUE(ua.state_prev.is_initialized);
    const auto history = ua.state_prev.x[0];

    // Repeated evaluations at the same time give identical results and do not touch history
    const auto step = std::array{SteadyInputs(6. * kDeg, 20.)};
    ua.Evaluate(.05, step);
    const auto x_first = ua.state.x[0];
    const auto cl_first = ua.coefficients[0].cl;
    ua.Evaluate(.05, step);
    EXPECT_EQ(ua.state.x[0], x_first);
    EXPECT_DOUBLE_EQ(ua.coefficients[0].cl, cl_first);
    EXPECT_EQ(ua.state_prev.x[0], history);

    // Evaluating before the committed time is an error
    ua.CommitStep();
    EXPECT_THROW(ua.Evaluate(0., step), std::runtime_error);
}

TEST(UnsteadyAerodynamicsTest, SaveRestoreAndCheckpoint) {
    auto ua = UnsteadyAerodynamics(std::array{KirchhoffSection()}, EnabledInput());
    ua.Evaluate(0., std::array{SteadyInputs(2. * kDeg, 20.)});
    ua.CommitStep();
    ua.SaveState();
    const auto saved = ua.state_prev.x[0];

    ua.Evaluate(.1, std::array{SteadyInputs(12. * kDeg, 20.)});
    ua.CommitStep();
    EXPECT_NE(ua.state_prev.x[0], saved);

    ua.RestoreState();
    EXPECT_EQ(ua.state_prev.x[0], saved);
    EXPECT_DOUBLE_EQ(ua.state_prev.time, 0.);

    // Round trip through a binary stream
    ua.Evaluate(.1, std::array{SteadyInputs(12. * kDeg, 20.)});
    ua.CommitStep();
    auto stream = std::stringstream{};
    ua.WriteToFile(stream);

    auto ua_read = UnsteadyAerodynamics(std::array{KirchhoffSection()}, EnabledInput());
    ua_read.ReadFromFile(stream);
    EXPECT_TRUE(ua_read.state_prev.is_initialized);
    EXPECT_DOUBLE_EQ(ua_read.state_prev.time, .1);
    EXPECT_EQ(ua_read.state_prev.x[0], ua.state_prev.x[0]);
    EXPECT_DOUBLE_EQ(ua_read.state_prev.inputs[0].alpha_34, 12. * kDeg);
}

//------------------------------------------------------------------------------
// Kinematics and integration into the aerodynamic body
//------------------------------------------------------------------------------

TEST(UnsteadyAerodynamicsTest, PitchRateIncreasesThreeQuarterChordAngleOfAttack) {
    const auto v_rel = std::array{0., 10., 0.};
    const auto identity = std::array{1., 0., 0., 0.};
    const auto omega_global = std::array{.5, 0., 0.};
    const auto inputs = CalculateUnsteadyAeroInputs(v_rel, omega_global, identity, 1.);
    EXPECT_DOUBLE_EQ(inputs.alpha_ac, 0.);
    EXPECT_DOUBLE_EQ(inputs.omega, .5);
    EXPECT_NEAR(inputs.alpha_34, std::atan2(.5, 10.), 1.e-15);
    EXPECT_DOUBLE_EQ(inputs.u_ac, 10.);

    // Section rotated 90 deg about z: local span axis (x) points along global y
    const auto c = std::cos(std::numbers::pi / 4.);
    const auto qz = std::array{c, 0., 0., c};
    const auto omega_y = std::array{0., .5, 0.};
    EXPECT_NEAR(CalculateUnsteadyAeroInputs(v_rel, omega_y, qz, 1.).omega, .5, 1.e-15);
}

namespace {

AerodynamicBody MakeBody(bool unsteady_enabled) {
    auto nodes = std::vector<Node>{};
    nodes.emplace_back(0U);
    nodes.emplace_back(1U);
    nodes[1].x0[0] = 10.;
    nodes[1].s = 1.;
    auto sections = std::vector<AerodynamicSection>{};
    for (auto i = 0U; i < 3U; ++i) {
        auto section = KirchhoffSection();
        section.id = i;
        section.s = .25 * static_cast<double>(i + 1U);
        sections.push_back(section);
    }
    auto ua_input = UnsteadyAerodynamicsInput{};
    ua_input.is_enabled = unsteady_enabled;
    auto body = AerodynamicBody(AerodynamicBodyInput(0U, {0U, 1U}, sections, ua_input), nodes);

    // Rigid, stationary body aligned with the global axes
    for (auto i = 0U; i < 3U; ++i) {
        body.qqr_motion_map[i] = {1., 0., 0., 0.};
        body.v_motion_map[i] = {0., 0., 0., 0., 0., 0.};
        body.v_motion[i] = {0., 0., 0.};
    }
    return body;
}

void SetInflowAngle(AerodynamicBody& body, double alpha, double u) {
    for (auto& v : body.v_inflow) {
        v = {0., u * std::cos(alpha), -u * std::sin(alpha)};
    }
}

}  // namespace

TEST(UnsteadyAerodynamicsTest, BodyMatchesSteadyLoadsInSteadyFlow) {
    auto steady = MakeBody(false);
    auto unsteady = MakeBody(true);
    EXPECT_FALSE(steady.unsteady.has_value());
    ASSERT_TRUE(unsteady.unsteady.has_value());
    EXPECT_THROW(unsteady.CalculateAerodynamicLoads(1.225), std::logic_error);

    SetInflowAngle(steady, 11. * kDeg, 15.);
    SetInflowAngle(unsteady, 11. * kDeg, 15.);
    steady.CalculateAerodynamicLoads(1.225);
    for (auto n = 0; n < 5; ++n) {
        unsteady.CalculateAerodynamicLoads(1.225, .02 * n);
        unsteady.CommitUnsteadyStates();
        for (auto i = 0U; i < 3U; ++i) {
            EXPECT_NEAR(unsteady.alpha[i], steady.alpha[i], 1.e-14);
            for (auto c = 0U; c < 6U; ++c) {
                EXPECT_NEAR(unsteady.loads[i][c], steady.loads[i][c], 1.e-9);
            }
        }
    }
}

TEST(UnsteadyAerodynamicsTest, BodyLoadsLagSuddenAngleChange) {
    auto unsteady = MakeBody(true);
    auto steady_new = MakeBody(false);

    // Converge at 2 deg
    SetInflowAngle(unsteady, 2. * kDeg, 15.);
    unsteady.CalculateAerodynamicLoads(1.225, 0.);
    unsteady.CommitUnsteadyStates();
    const auto cn_old = unsteady.cn[0];

    // Sudden change to 6 deg: the normal force responds only partially in one short step
    SetInflowAngle(unsteady, 6. * kDeg, 15.);
    SetInflowAngle(steady_new, 6. * kDeg, 15.);
    unsteady.CalculateAerodynamicLoads(1.225, .001);
    steady_new.CalculateAerodynamicLoads(1.225);
    EXPECT_GT(unsteady.cn[0], cn_old);
    EXPECT_LT(unsteady.cn[0], steady_new.cn[0]);
}

}  // namespace kynema_fmb::tests
