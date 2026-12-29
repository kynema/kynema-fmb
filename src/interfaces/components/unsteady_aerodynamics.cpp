#include "unsteady_aerodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <istream>
#include <limits>
#include <numbers>
#include <ostream>
#include <stdexcept>
#include <string>

namespace kynema_fmb::interfaces::components {

namespace {

constexpr auto kDegToRad = std::numbers::pi / 180.;

/// @brief Find interval index i and weight w such that x = (1-w) xs[i] + w xs[i+1] (clamped)
std::pair<size_t, double> FindInterval(double x, std::span<const double> xs) {
    if (xs.size() < 2U || x <= xs.front()) {
        return {0U, 0.};
    }
    if (x >= xs.back()) {
        return {xs.size() - 2U, 1.};
    }
    const auto upper = std::ranges::upper_bound(xs, x);
    const auto i = static_cast<size_t>(std::distance(xs.begin(), upper)) - 1U;
    const auto w = (x - xs[i]) / (xs[i + 1U] - xs[i]);
    return {i, w};
}

double Lerp(std::span<const double> ys, size_t i, double w) {
    if (ys.size() == 1U) {
        return ys.front();
    }
    return ((1. - w) * ys[i]) + (w * ys[i + 1U]);
}

/// @brief Wrap an angle to (-pi, pi]
double WrapAngle(double angle) {
    return std::remainder(angle, 2. * std::numbers::pi);
}

/// @brief Inputs linearly interpolated between two instants (angles interpolated along the
/// shortest arc)
UnsteadyAeroSectionInputs InterpolateInputs(
    const UnsteadyAeroSectionInputs& u0, const UnsteadyAeroSectionInputs& u1, double s
) {
    return {
        .alpha_ac = u0.alpha_ac + (s * WrapAngle(u1.alpha_ac - u0.alpha_ac)),
        .alpha_34 = u0.alpha_34 + (s * WrapAngle(u1.alpha_34 - u0.alpha_34)),
        .u_ac = u0.u_ac + (s * (u1.u_ac - u0.u_ac)),
        .omega = u0.omega + (s * (u1.omega - u0.omega)),
    };
}

/// @brief Effective angle of attack alpha_E = alpha_34 (1 - A1 - A2) + x1 + x2
double EffectiveAngleOfAttack(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionInputs& inputs,
    const UnsteadyAerodynamicsInput& constants
) {
    return (inputs.alpha_34 * (1. - constants.A1 - constants.A2)) + x[0] + x[1];
}

void ValidatePolar(const StaticPolar& polar) {
    const auto n = polar.aoa.size();
    if (polar.cl.size() != n || polar.cd.size() != n || polar.cm.size() != n) {
        throw std::invalid_argument("Unsteady aerodynamics: polar arrays must have equal size");
    }
    if (!std::ranges::is_sorted(polar.aoa)) {
        throw std::invalid_argument(
            "Unsteady aerodynamics: polar angle of attack must be sorted in ascending order"
        );
    }
}

template <typename T>
void WriteValue(std::ostream& output, const T& value) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
    output.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

template <typename T>
void ReadValue(std::istream& input, T& value) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
    input.read(reinterpret_cast<char*>(&value), sizeof(T));
}

}  // namespace

//------------------------------------------------------------------------------
// Polar utilities
//------------------------------------------------------------------------------

double InterpolateTable(double x, std::span<const double> xs, std::span<const double> ys) {
    const auto [i, w] = FindInterval(x, xs);
    return Lerp(ys, i, w);
}

PolarCoefficients InterpolateStaticPolar(
    double alpha, std::span<const double> aoa, std::span<const double> cl,
    std::span<const double> cd, std::span<const double> cm
) {
    const auto [i, w] = FindInterval(alpha, aoa);
    return {.cl = Lerp(cl, i, w), .cd = Lerp(cd, i, w), .cm = Lerp(cm, i, w)};
}

UnsteadyAeroPolarDefaults CalculateUnsteadyAeroPolarDefaults(const StaticPolar& polar) {
    ValidatePolar(polar);
    const auto& aoa = polar.aoa;
    const auto n = aoa.size();
    if (n < 3U) {
        throw std::invalid_argument("Unsteady aerodynamics: polar requires at least 3 points");
    }

    constexpr auto window = 20. * kDegToRad;
    constexpr auto smoothing_radius = 2. * kDegToRad;

    auto defaults = UnsteadyAeroPolarDefaults{};

    // cd0: minimum drag coefficient within +/- 20 deg
    {
        auto i_min = n;
        for (auto i = 0U; i < n; ++i) {
            if (std::abs(aoa[i]) <= window && (i_min == n || polar.cd[i] < polar.cd[i_min])) {
                i_min = i;
            }
        }
        if (i_min == n) {
            i_min = static_cast<size_t>(
                std::distance(polar.cd.begin(), std::ranges::min_element(polar.cd))
            );
        }
        defaults.cd0 = polar.cd[i_min];
        defaults.alpha_cd0 = aoa[i_min];
    }

    // Normal force coefficient and slopes at midpoints
    auto cn = std::vector<double>(n);
    for (auto i = 0U; i < n; ++i) {
        cn[i] = (polar.cl[i] * std::cos(aoa[i])) + ((polar.cd[i] - defaults.cd0) * std::sin(aoa[i]));
    }
    auto alpha_mid = std::vector<double>(n - 1U);
    auto cn_slope = std::vector<double>(n - 1U);
    auto cl_slope = std::vector<double>(n - 1U);
    for (auto i = 0U; i < n - 1U; ++i) {
        const auto da = aoa[i + 1U] - aoa[i];
        alpha_mid[i] = .5 * (aoa[i + 1U] + aoa[i]);
        cn_slope[i] = (da > 0.) ? (cn[i + 1U] - cn[i]) / da : 0.;
        cl_slope[i] = (da > 0.) ? (polar.cl[i + 1U] - polar.cl[i]) / da : 0.;
    }

    // Smooth the Cn slope with a triweight kernel
    auto cn_slope_smooth = std::vector<double>(n - 1U);
    for (auto i = 0U; i < n - 1U; ++i) {
        auto weighted_sum = 0.;
        auto weight_total = 0.;
        for (auto j = 0U; j < n - 1U; ++j) {
            const auto u = (alpha_mid[j] - alpha_mid[i]) / smoothing_radius;
            if (std::abs(u) < 1.) {
                const auto k = std::pow(1. - (u * u), 3);
                weighted_sum += k * cn_slope[j];
                weight_total += k;
            }
        }
        cn_slope_smooth[i] = (weight_total > 0.) ? weighted_sum / weight_total : cn_slope[i];
    }

    // alpha_upper: first angle above alpha_cd0 where the smoothed slope drops below 90% of max
    defaults.alpha_upper = std::min(window, aoa.back());
    {
        auto max_slope = 0.;
        for (auto i = 0U; i < n - 1U; ++i) {
            if (alpha_mid[i] < defaults.alpha_cd0 || alpha_mid[i] > window) {
                continue;
            }
            max_slope = std::max(max_slope, cn_slope_smooth[i]);
            if (cn_slope_smooth[i] < .9 * max_slope) {
                defaults.alpha_upper = alpha_mid[i];
                break;
            }
        }
    }

    // alpha_lower: last angle below alpha_cd0 where the smoothed slope drops below 90% of max
    defaults.alpha_lower = std::max(-window, aoa.front());
    {
        auto max_slope = 0.;
        for (auto i = n - 1U; i-- > 0U;) {
            if (alpha_mid[i] > defaults.alpha_cd0 || alpha_mid[i] < -window) {
                continue;
            }
            max_slope = std::max(max_slope, cn_slope_smooth[i]);
            if (cn_slope_smooth[i] < .9 * max_slope) {
                defaults.alpha_lower = alpha_mid[i];
                break;
            }
        }
    }

    // cl_alpha: maximum (unsmoothed) Cl slope within +/- 20 deg
    defaults.cl_alpha = 0.;
    for (auto i = 0U; i < n - 1U; ++i) {
        if (std::abs(alpha_mid[i]) <= window) {
            defaults.cl_alpha = std::max(defaults.cl_alpha, cl_slope[i]);
        }
    }

    // alpha0: zero crossing of line of slope cl_alpha through Cl at the middle of the linear region
    const auto alpha_mid_linear = .5 * (defaults.alpha_upper + defaults.alpha_lower);
    constexpr auto min_slope = 1.e-6;
    if (defaults.cl_alpha > min_slope) {
        defaults.alpha0 = alpha_mid_linear -
                          (InterpolateTable(alpha_mid_linear, aoa, polar.cl) / defaults.cl_alpha);
    } else {
        defaults.alpha0 = 0.;
    }

    return defaults;
}

std::vector<double> CalculateSeparationFunction(
    const StaticPolar& polar, double alpha0, double cl_alpha
) {
    const auto& aoa = polar.aoa;
    const auto n = aoa.size();
    auto f_st = std::vector<double>(n, 0.);

    for (auto i = 0U; i < n; ++i) {
        const auto cl_inv = cl_alpha * (aoa[i] - alpha0);
        if (std::abs(aoa[i] - alpha0) < 1.e-10) {
            f_st[i] = 1.;
            continue;
        }
        const auto ratio = polar.cl[i] / cl_inv;
        if (ratio <= .25) {
            f_st[i] = 0.;  // 2 sqrt(ratio) - 1 <= 0 : fully separated
            continue;
        }
        f_st[i] = std::min(std::pow((2. * std::sqrt(ratio)) - 1., 2), 1.);
    }

    // Once f reaches zero moving away from alpha0, it stays zero
    const auto i_up =
        static_cast<size_t>(std::distance(aoa.begin(), std::ranges::lower_bound(aoa, alpha0)));
    auto reached_zero = false;
    for (auto i = i_up; i < n; ++i) {
        reached_zero = reached_zero || (f_st[i] <= 0.);
        if (reached_zero) {
            f_st[i] = 0.;
        }
    }
    reached_zero = false;
    for (auto i = i_up; i-- > 0U;) {
        reached_zero = reached_zero || (f_st[i] <= 0.);
        if (reached_zero) {
            f_st[i] = 0.;
        }
    }
    return f_st;
}

std::vector<double> CalculateFullySeparatedLift(
    const StaticPolar& polar, std::span<const double> f_st, double alpha0, double cl_alpha
) {
    const auto n = polar.aoa.size();
    auto cl_fs = std::vector<double>(n);
    for (auto i = 0U; i < n; ++i) {
        if (f_st[i] >= 1.) {
            cl_fs[i] = .5 * polar.cl[i];
        } else {
            const auto cl_inv = cl_alpha * (polar.aoa[i] - alpha0);
            cl_fs[i] = (polar.cl[i] - (cl_inv * f_st[i])) / (1. - f_st[i]);
        }
    }
    return cl_fs;
}

UnsteadyAeroSectionParameters CalculateUnsteadyAeroSectionParameters(
    const AerodynamicSection& section, const UnsteadyAerodynamicsInput& constants
) {
    auto params = UnsteadyAeroSectionParameters{};
    params.chord = section.chord;
    params.d34 = constants.d34_over_chord * section.chord;
    params.polar =
        StaticPolar{.aoa = section.aoa, .cl = section.cl, .cd = section.cd, .cm = section.cm};
    ValidatePolar(params.polar);

    if (params.polar.aoa.size() < 3U) {
        params.is_active = false;
        return params;
    }

    const auto defaults = CalculateUnsteadyAeroPolarDefaults(params.polar);
    params.alpha0 = section.ua_alpha0.value_or(defaults.alpha0);
    params.cl_alpha = section.ua_cl_alpha.value_or(defaults.cl_alpha);

    // Sections without a meaningful lift slope (e.g. cylinders) fall back to steady polars
    params.is_active = params.cl_alpha >= constants.cl_alpha_min && params.chord > 0.;
    if (!params.is_active) {
        return params;
    }

    params.f_st = CalculateSeparationFunction(params.polar, params.alpha0, params.cl_alpha);
    params.cl_fs =
        CalculateFullySeparatedLift(params.polar, params.f_st, params.alpha0, params.cl_alpha);
    params.cd_alpha0 = InterpolateTable(params.alpha0, params.polar.aoa, params.polar.cd);
    return params;
}

//------------------------------------------------------------------------------
// Beddoes-Leishman 4-state model
//------------------------------------------------------------------------------

double CalculateUnsteadyAeroTu(
    double chord, double u_ac, const UnsteadyAerodynamicsInput& constants
) {
    if (u_ac <= 0.) {
        return constants.T_u_max;
    }
    return std::clamp(chord / (2. * u_ac), constants.T_u_min, constants.T_u_max);
}

UnsteadyAeroSectionStates CalculateUnsteadyAeroSteadyStates(
    const UnsteadyAeroSectionParameters& params, const UnsteadyAeroSectionInputs& inputs,
    const UnsteadyAerodynamicsInput& constants
) {
    const auto t_u = CalculateUnsteadyAeroTu(params.chord, inputs.u_ac, constants);
    const auto x1 = constants.A1 * inputs.alpha_34;
    const auto x2 = constants.A2 * inputs.alpha_34;
    const auto alpha_e = inputs.alpha_34;  // steady: x1 + x2 = (A1 + A2) alpha_34
    const auto x3 =
        (params.cl_alpha * (alpha_e - params.alpha0)) + (std::numbers::pi * t_u * inputs.omega);
    const auto alpha_f = (x3 / params.cl_alpha) + params.alpha0;
    const auto x4 = std::clamp(InterpolateTable(alpha_f, params.polar.aoa, params.f_st), 0., 1.);
    return {x1, x2, x3, x4};
}

UnsteadyAeroSectionStates CalculateUnsteadyAeroStateDerivative(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs, const UnsteadyAerodynamicsInput& constants
) {
    const auto t_u = CalculateUnsteadyAeroTu(params.chord, inputs.u_ac, constants);
    const auto t_p = constants.T_p0 * t_u;
    const auto t_f = constants.T_f0 * t_u;

    const auto alpha_e = EffectiveAngleOfAttack(x, inputs, constants);
    const auto cl_p =
        (params.cl_alpha * (alpha_e - params.alpha0)) + (std::numbers::pi * t_u * inputs.omega);
    const auto alpha_f = (x[2] / params.cl_alpha) + params.alpha0;
    const auto f_f = InterpolateTable(alpha_f, params.polar.aoa, params.f_st);

    return {
        (constants.b1 / t_u) * ((constants.A1 * inputs.alpha_34) - x[0]),
        (constants.b2 / t_u) * ((constants.A2 * inputs.alpha_34) - x[1]),
        (cl_p - x[2]) / t_p,
        (f_f - x[3]) / t_f,
    };
}

UnsteadyAeroSectionStates IntegrateUnsteadyAeroStates(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs_0, const UnsteadyAeroSectionInputs& inputs_1, double dt,
    const UnsteadyAerodynamicsInput& constants
) {
    if (dt <= 0.) {
        return x;
    }

    // Sub-step so that the fastest eigenvalue satisfies dt_sub * lambda_max <= 1 (well inside the
    // RK4 stability region of ~2.78 on the negative real axis)
    const auto t_u_min = std::min(
        CalculateUnsteadyAeroTu(params.chord, inputs_0.u_ac, constants),
        CalculateUnsteadyAeroTu(params.chord, inputs_1.u_ac, constants)
    );
    const auto lambda_max =
        std::max({constants.b1, constants.b2, 1. / constants.T_p0, 1. / constants.T_f0}) / t_u_min;
    const auto n_sub = std::max(1., std::ceil(dt * lambda_max));
    const auto h = dt / n_sub;

    const auto axpy = [](const UnsteadyAeroSectionStates& y, double a,
                         const UnsteadyAeroSectionStates& k) {
        auto out = UnsteadyAeroSectionStates{};
        for (auto i = 0U; i < kUnsteadyAeroNumStates; ++i) {
            out[i] = y[i] + (a * k[i]);
        }
        return out;
    };
    const auto rhs = [&](const UnsteadyAeroSectionStates& y, double s) {
        return CalculateUnsteadyAeroStateDerivative(
            y, params, InterpolateInputs(inputs_0, inputs_1, s), constants
        );
    };

    auto y = x;
    const auto n_steps = static_cast<size_t>(n_sub);
    for (auto step = 0U; step < n_steps; ++step) {
        const auto s0 = static_cast<double>(step) / n_sub;
        const auto s_half = (static_cast<double>(step) + .5) / n_sub;
        const auto s1 = (static_cast<double>(step) + 1.) / n_sub;

        const auto k1 = rhs(y, s0);
        const auto k2 = rhs(axpy(y, .5 * h, k1), s_half);
        const auto k3 = rhs(axpy(y, .5 * h, k2), s_half);
        const auto k4 = rhs(axpy(y, h, k3), s1);
        for (auto i = 0U; i < kUnsteadyAeroNumStates; ++i) {
            y[i] += (h / 6.) * (k1[i] + (2. * k2[i]) + (2. * k3[i]) + k4[i]);
        }
        y[3] = std::clamp(y[3], 0., 1.);
    }
    return y;
}

UnsteadyAeroCoefficients CalculateUnsteadyAeroCoefficients(
    const UnsteadyAeroSectionStates& x, const UnsteadyAeroSectionParameters& params,
    const UnsteadyAeroSectionInputs& inputs, const UnsteadyAerodynamicsInput& constants
) {
    const auto& polar = params.polar;
    const auto t_u = CalculateUnsteadyAeroTu(params.chord, inputs.u_ac, constants);
    const auto alpha_e = EffectiveAngleOfAttack(x, inputs, constants);

    const auto [i, w] = FindInterval(alpha_e, polar.aoa);
    const auto cl_fs = Lerp(params.cl_fs, i, w);
    const auto f_e = Lerp(params.f_st, i, w);
    const auto cd_e = Lerp(polar.cd, i, w);
    const auto cm_e = Lerp(polar.cm, i, w);

    const auto x4 = std::clamp(x[3], 0., 1.);
    const auto cl_circ = (x4 * (alpha_e - params.alpha0) * params.cl_alpha) + ((1. - x4) * cl_fs);
    const auto delta_cd_f = (.5 * (std::sqrt(f_e) - std::sqrt(x4))) - (.25 * (f_e - x4));

    return {
        .cl = cl_circ + (std::numbers::pi * t_u * inputs.omega),
        .cd = cd_e + (((inputs.alpha_ac - alpha_e) + (t_u * inputs.omega)) * cl_circ) +
              ((cd_e - params.cd_alpha0) * delta_cd_f),
        .cm = cm_e - (.5 * std::numbers::pi * t_u * inputs.omega),
    };
}

//------------------------------------------------------------------------------
// UnsteadyAerodynamics
//------------------------------------------------------------------------------

UnsteadyAerodynamics::UnsteadyAerodynamics(
    std::span<const AerodynamicSection> section_inputs,
    const UnsteadyAerodynamicsInput& model_constants
)
    : constants(model_constants),
      state_prev(section_inputs.size()),
      state(section_inputs.size()),
      state_save(section_inputs.size()),
      coefficients(section_inputs.size()) {
    if (constants.model != UnsteadyAerodynamicsModel::BeddoesLeishman4State) {
        throw std::invalid_argument("Unsupported unsteady aerodynamics model");
    }
    sections.reserve(section_inputs.size());
    for (const auto& section : section_inputs) {
        sections.emplace_back(CalculateUnsteadyAeroSectionParameters(section, constants));
    }
}

void UnsteadyAerodynamics::Evaluate(double time, std::span<const UnsteadyAeroSectionInputs> inputs) {
    const auto n_sections = sections.size();
    if (inputs.size() != n_sections) {
        throw std::invalid_argument(
            "UnsteadyAerodynamics::Evaluate: expected " + std::to_string(n_sections) +
            " section inputs, received " + std::to_string(inputs.size())
        );
    }

    auto dt = 0.;
    if (state_prev.is_initialized) {
        dt = time - state_prev.time;
        const auto tolerance = 1.e-12 * std::max(1., std::abs(time));
        if (dt < -tolerance) {
            throw std::runtime_error(
                "UnsteadyAerodynamics::Evaluate: evaluation time (" + std::to_string(time) +
                ") precedes committed state time (" + std::to_string(state_prev.time) +
                "). When restarting, ensure the time step index is restored."
            );
        }
        dt = std::max(dt, 0.);
    }

    for (auto i = 0U; i < n_sections; ++i) {
        const auto& params = sections[i];
        state.inputs[i] = inputs[i];

        if (!params.is_active) {
            state.x[i] = {0., 0., 0., 0.};
            const auto c = InterpolateStaticPolar(
                inputs[i].alpha_ac, params.polar.aoa, params.polar.cl, params.polar.cd,
                params.polar.cm
            );
            coefficients[i] = {.cl = c.cl, .cd = c.cd, .cm = c.cm};
            continue;
        }

        state.x[i] =
            state_prev.is_initialized
                ? IntegrateUnsteadyAeroStates(
                      state_prev.x[i], params, state_prev.inputs[i], inputs[i], dt, constants
                  )
                : CalculateUnsteadyAeroSteadyStates(params, inputs[i], constants);

        coefficients[i] =
            CalculateUnsteadyAeroCoefficients(state.x[i], params, inputs[i], constants);
    }

    state.time = time;
    state.is_initialized = true;
}

void UnsteadyAerodynamics::CommitStep() {
    if (state.is_initialized) {
        state_prev = state;
    }
}

void UnsteadyAerodynamics::SaveState() {
    state_save = state_prev;
}

void UnsteadyAerodynamics::RestoreState() {
    state_prev = state_save;
    state = state_save;
}

void UnsteadyAerodynamics::WriteToFile(std::ostream& output) const {
    const auto n_sections = static_cast<uint64_t>(state_prev.x.size());
    WriteValue(output, n_sections);
    WriteValue(output, state_prev.time);
    WriteValue(output, static_cast<uint8_t>(state_prev.is_initialized ? 1U : 0U));
    for (const auto& x : state_prev.x) {
        for (const auto value : x) {
            WriteValue(output, value);
        }
    }
    for (const auto& u : state_prev.inputs) {
        WriteValue(output, u.alpha_ac);
        WriteValue(output, u.alpha_34);
        WriteValue(output, u.u_ac);
        WriteValue(output, u.omega);
    }
}

void UnsteadyAerodynamics::ReadFromFile(std::istream& input) {
    auto n_sections = uint64_t{};
    ReadValue(input, n_sections);
    if (!input || n_sections != state_prev.x.size()) {
        throw std::runtime_error(
            "UnsteadyAerodynamics::ReadFromFile: section count mismatch in checkpoint"
        );
    }
    auto is_initialized = uint8_t{};
    ReadValue(input, state_prev.time);
    ReadValue(input, is_initialized);
    state_prev.is_initialized = is_initialized != 0U;
    for (auto& x : state_prev.x) {
        for (auto& value : x) {
            ReadValue(input, value);
        }
    }
    for (auto& u : state_prev.inputs) {
        ReadValue(input, u.alpha_ac);
        ReadValue(input, u.alpha_34);
        ReadValue(input, u.u_ac);
        ReadValue(input, u.omega);
    }
    if (!input) {
        throw std::runtime_error("UnsteadyAerodynamics::ReadFromFile: unexpected end of file");
    }
    state = state_prev;
    state_save = state_prev;
}

}  // namespace kynema_fmb::interfaces::components
