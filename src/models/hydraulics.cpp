#include "hydraulics.hpp"

#include "../utils/units.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <utility>
#include <boost/math/tools/roots.hpp>

namespace hydraulics {

    double solveWidth(double width_a, double width_b, double drain_area_km2) {
        const double safe_area = std::max(drain_area_km2, 0.0);
        return std::max(width_a * std::pow(safe_area, width_b), WIDTH_MIN);
    }

    double solveDepth(double q, double slope, double manning_n, double width, bool wide_channel) {
        using namespace boost::math::tools;

        // Manning with hydraulic radius h: h = (n q / (B S^0.5))^(3/5)
        const double wide_channel_depth = std::pow(manning_n * q / (width * std::sqrt(slope)), 0.6);
        if (wide_channel) {
            return wide_channel_depth;
        }

        // Rectangular section, hydraulic radius B h / (B + 2 h): h = h_wide (1 + 2 h / B)^(2/5).
        // Bracketed upward from the wide-channel depth, which is always below the root.
        constexpr int ROOT_TOLERANCE_BITS = 50;
        constexpr std::uintmax_t ROOT_MAX_ITERATIONS = 50;
        constexpr double BRACKET_FACTOR = 2.0;
        try {
            auto residual = [=](double depth) {
                return wide_channel_depth * std::pow(1 + 2 * depth / width, 0.4) - depth;
            };

            eps_tolerance<double> tol(ROOT_TOLERANCE_BITS);
            std::uintmax_t max_iter = ROOT_MAX_ITERATIONS;
            const double guess = wide_channel_depth;
            const bool rising = false;
            const std::pair<double, double> result =
                bracket_and_solve_root(residual, guess, BRACKET_FACTOR, rising, tol, max_iter);
            return (result.first + result.second) / 2.0;
        } catch (const std::exception&) {
            return wide_channel_depth;
        }
    }

    HydraulicState computeHydraulics(double q, const Channel& channel, double rho_s, bool wide_channel) {
        HydraulicState state;
        const double safe_q = std::max(q, Q_MIN);
        const double safe_slope = std::max(channel.slope, SLOPE_MIN);
        const double width = channel.width;
        const double depth = solveDepth(safe_q, safe_slope, channel.manning_n, width, wide_channel);
        const double velocity = safe_q / (depth * width);
        const double ustar = std::sqrt(G * depth * safe_slope);
        const double froude = velocity / std::sqrt(G * depth);
        const double gamma_sed = (rho_s - RHO_W) / RHO_W;  // submerged specific gravity

        // Shields is undefined without a grain size; report 0 rather than inf/NaN.
        const double d50_m = channel.d50_mm / MM_PER_M;
        const double shields = (d50_m > 0.0)
                             ? std::pow(ustar, 2.0) / (gamma_sed * G * d50_m)
                             : 0.0;

        state.depth = depth;
        state.velocity = velocity;
        state.ustar = ustar;
        state.froude = froude;
        state.shields = shields;
        state.width = width;

        return state;
    }

} // namespace hydraulics
