#pragma once
#include <algorithm>
#include <cmath>
#include <utility>
#include <limits>
#include <exception>
#include <boost/math/tools/roots.hpp>

namespace hydraulics {

    // Physical constants
    const double g = 9.81;
    const double RHO_W = 1000.0;

    // Lower bounds for stable computations
    const double Q_MIN = 1e-8; // m^3/s
    const double SLOPE_MIN = 1e-5; // m/m
    const double WIDTH_MIN = 0.5; // m

    // Properties of one link's channel that do not change in time
    struct Channel {
        double slope;      // bed slope, m/m
        double manning_n;  // Manning roughness, s/m^(1/3)
        double width;      // m, from solveWidth (at least WIDTH_MIN)
        double d50_mm;     // median bed grain size, mm; 0 when there is none
    };

    struct HydraulicState {
        double depth;
        double velocity;
        double ustar;
        double shields;
        double froude;
        double width;  // m, the channel width the state was computed for
    };

    inline double solveWidth(double width_a, double width_b, double drain_area_km2) {
        double safe_area = std::max(drain_area_km2, 0.0);
        return std::max(width_a * std::pow(safe_area, width_b), WIDTH_MIN);
    }

    inline double solveDepth(double q, double slope, double n, double B, bool wide_channel) {
        using namespace boost::math::tools;

        double wide_channel_approx = std::pow(n * q / (B * std::sqrt(slope)), 0.6);
        if (wide_channel) {
            return wide_channel_approx;
        } else {
            // Fall back to the wide-channel value if the rootfinder fails
            try {
                auto residual = [=](double h) {
                    return wide_channel_approx * std::pow(1 + 2 * h / B, 0.4) - h;
                };

                eps_tolerance<double> tol(50);
                std::uintmax_t max_iter = 50;
                double guess = wide_channel_approx;
                double factor = 2.0;
                bool rising = false;
                std::pair<double, double> result = bracket_and_solve_root(residual, guess, factor, rising, tol, max_iter);
                double root = (result.first + result.second) / 2.0;
                return root;
            } catch (const std::exception&) {
                return wide_channel_approx;
            }
        }
    }

    inline HydraulicState computeHydraulics(double q, const Channel& channel, double rho_s, bool wide_channel) {
        HydraulicState state;
        double safe_q = std::max(q, Q_MIN);
        double safe_slope = std::max(channel.slope, SLOPE_MIN);
        double B = channel.width;
        double h = solveDepth(safe_q, safe_slope, channel.manning_n, B, wide_channel);
        double v = safe_q / (h * B);
        double ustar = std::sqrt(g * h * safe_slope);
        double froude = v / std::sqrt(g * h);
        double gamma_sed = (rho_s - RHO_W) / RHO_W;

        // Shields is undefined without a grain size; report 0 rather than inf/NaN.
        double d50_m = channel.d50_mm / 1000.0;
        double shields = (d50_m > 0.0)
                       ? std::pow(ustar, 2.0) / (gamma_sed * g * d50_m)
                       : 0.0;

        state.depth = h;
        state.velocity = v;
        state.ustar = ustar;
        state.froude = froude;
        state.shields = shields;
        state.width = B;

        return state;
    }
} // namespace hydraulics
