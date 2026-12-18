#include "sediment_closures.hpp"

#include "../utils/units.hpp"

#include <algorithm>
#include <cmath>

// Numeric coefficients written inline below are those of the cited equations.

namespace sediment {

    using hydraulics::G;
    using hydraulics::RHO_W;

    double settlingVelocity(double d50_mm, double rho_s) {
        const double gamma = (rho_s - RHO_W) / RHO_W;  // submerged specific gravity
        const double d50_m = d50_mm / MM_PER_M;
        const double velocity = gamma * G * std::pow(d50_m, 2) / (FC_C1 * NU + std::pow(0.75 * FC_C2 * gamma * G * std::pow(d50_m, 3), 0.5));
        return velocity;
    }

    double dStar(double d50_mm, double rho_s) {
        const double specific_gravity = rho_s / RHO_W;
        const double d50_m = d50_mm / MM_PER_M;
        const double d_star = std::pow(G * (specific_gravity - 1) / std::pow(NU, 2), 1.0 / 3) * d50_m;
        return d_star;
    }

    double criticalShields(double d50_mm, double rho_s) {

        // // Implementing Soulsby & Whitehouse (1997) critical shields parameter expression
        // // This should only be applied to non-cohesive sediments, so be wary of results for
        // // d50 < 62.5 microns
        // double D_star = d_star(d50_mm, rho_s);
        //
        // // Equation 10
        // double shields_crit = 0.30 / (1 + 1.2 * D_star) + 0.055 * (1 - std::exp(-0.02 * D_star));
        // return shields_crit;

        // Implementing van Rijn 1984
        const double D_star = dStar(d50_mm, rho_s);
        double shields_crit = 0.0;  // van Rijn (1984a) Shields fit, Fig. 1
        if (D_star <= 4.0) {
            shields_crit = 0.24  / D_star;
        }
        else if (D_star <= 10.0) {
            shields_crit = 0.14  * std::pow(D_star, -0.64);
        }
        else if (D_star <= 20.0) {
            shields_crit = 0.04  * std::pow(D_star, -0.10);
        }
        else if (D_star <= 150.0) {
            shields_crit = 0.013 * std::pow(D_star,  0.29);
        }
        else {
            shields_crit = 0.055;
        }
        return shields_crit;
    }

    double grainRoughness(double d50_mm) {
        return KS_OVER_D90 * D90_OVER_D50 * d50_mm / MM_PER_M;
    }

    double referenceLevel(double d50_mm, double h) {
        return std::max(grainRoughness(d50_mm), Z_REF_MIN_OVER_DEPTH * h);
    }

    double grainShearVelocity(const hydraulics::HydraulicState& state, double d50_mm) {
        const double ratio = 12.0 * state.depth / grainRoughness(d50_mm);
        if (ratio <= 1.0) {
            return 0.0;  // flow shallower than the roughness: C' undefined
        }
        const double chezy_grain = 18.0 * std::log10(ratio);
        return std::sqrt(G) * state.velocity / chezy_grain;
    }

    double grainShields(double ustar_grain, double d50_mm, double rho_s) {
        const double gamma = (rho_s - RHO_W) / RHO_W;  // submerged specific gravity
        return ustar_grain * ustar_grain / (gamma * G * d50_mm / MM_PER_M);
    }

    double vanRijnCref(double d50_mm, double rho_s, double a, double shields_grain, double shields_crit) {
        const double D_star = dStar(d50_mm, rho_s);
        const double T = (shields_grain - shields_crit) / shields_crit;  // transport stage
        const double d50_m = d50_mm / MM_PER_M;
        const double c_ref = 0.015 * (d50_m / a) * (std::pow(T, 1.5) / std::pow(D_star, 0.3));
        return std::min(c_ref, C_MAX);  // physical bound; eq. 38 has none
    }

    double schmidtNumber(double ws, double ustar) {
        const double ratio = std::clamp(ws / std::max(ustar, USTAR_MIN), 0.1, 1.0);
        return 1.0 + 2.0 * ratio * ratio;
    }

    double phiFactor(double ws, double ustar, double c_ref) {
        const double ratio = std::clamp(ws / std::max(ustar, USTAR_MIN), 0.01, 1.0);
        return 2.5 * std::pow(ratio, 0.8) * std::pow(c_ref / C_MAX, 0.4);
    }

    BedSourcedFlux bedSourcedSuspension(const hydraulics::HydraulicState& state, double d50_mm, double rho_s) {
        BedSourcedFlux flux{};

        // No grain size, no bed material pathway
        if (d50_mm <= 0.0) {
            return flux;
        }

        // Rouse number for every link, including those below threshold
        const double ws = settlingVelocity(d50_mm, rho_s);
        const double ustar = std::max(state.ustar, USTAR_MIN);  // overall bed-shear velocity
        flux.rouse = ws / (KAPPA * ustar);

        // Flow too shallow to hold a suspended layer above the reference level
        const double z_ref = referenceLevel(d50_mm, state.depth);
        if (state.depth <= z_ref) {
            return flux;
        }

        // Transport stage from the grain-related bed shear, not the total ustar
        const double shields_crit = criticalShields(d50_mm, rho_s);
        flux.ustar_grain = grainShearVelocity(state, d50_mm);
        flux.shields_grain = grainShields(flux.ustar_grain, d50_mm, rho_s);
        flux.suspending = flux.shields_grain > shields_crit;
        if (!flux.suspending) {
            return flux;
        }

        const double c_ref = vanRijnCref(d50_mm, rho_s, z_ref, flux.shields_grain, shields_crit);

        // Modified rouse number Z' = Z + phi (van Rijn 1984b, eqs. 3, 22, 33, 34)
        const double Z = ws / (schmidtNumber(ws, ustar) * KAPPA * ustar);
        const double Z_prime = Z + phiFactor(ws, ustar, c_ref);

        // Velocity u(z) = (u*' / kappa) ln(z / z0) with z0 from the grain roughness
        const double z0 = Z0_OVER_KS * grainRoughness(d50_mm);

        const double h = state.depth;
        const double dz = (h - z_ref) / N_DEPTH_INTERVALS;
        double c_log_integral = 0.0;
        for (int i = 0; i <= N_DEPTH_INTERVALS; ++i) {
            const double z = z_ref + i * dz;

            // Shape of the log-law velocity profile
            const double log_term = std::log(z / z0);

            // Concentration profile, van Rijn (1984b) eq. 19a below mid-depth, 19b above.
            // With a above mid-depth, 19b is not 1 at z = a and grows without bound as h
            // approaches a, so the exponential is anchored at a instead: c/c_a =
            // exp(-4 Z' (z - a) / h), which equals 19b when a = h/2.
            const double c_rel = (z_ref >= 0.5 * h)
                               ? std::exp(-4.0 * Z_prime * (z - z_ref) / h)
                               : (z < 0.5 * h)
                               ? std::pow((std::max(h - z, 0.0) / z) * (z_ref / (h - z_ref)), Z_prime)
                               : std::pow(z_ref / (h - z_ref), Z_prime) * std::exp(-4.0 * Z_prime * (z / h - 0.5));
            const double c = rho_s * c_ref * c_rel;

            const double weight = (i == 0 || i == N_DEPTH_INTERVALS) ? 0.5 : 1.0;   // trapezoid weights
            c_log_integral += weight * c * log_term * dz; // kg / m^2
        }

        flux.flux = (flux.ustar_grain / KAPPA) * c_log_integral * state.width; // multiply by width to get kg / s
        flux.c_ref = c_ref;
        flux.z_prime = Z_prime;

        return flux;
    }

} // namespace sediment
