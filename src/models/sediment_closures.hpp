#pragma once
#include "hydraulics.hpp"

// Suspended bed-material load following van Rijn (1984a, Part I: J. Hydraul. Eng. 110(10);
// 1984b, Part II: 110(11)).
// Deviations: Ferguson-Church fall velocity of D50 in place of Part II eqs. 11-13 and 39, and
// plane-bed roughness ks' = 3 D90 for the reference level and the velocity profile. The profile is
// the grain-roughness log law driven by the grain shear velocity u*', which carries the Manning
// mean velocity by construction of C'. It represents the near-bed layer that carries most of the
// suspended flux, and underestimates the velocity gradient higher in the flow, where the total u*
// governs. The grain-size functions assume d50_mm > 0 so bedSourcedSuspension enforces that condition.

namespace sediment {

    inline constexpr double NU = 1e-6;  // kinematic viscosity, m^2/s
    inline constexpr double KAPPA = 0.4;  // von Karman constant
    inline constexpr double USTAR_MIN = 1e-6;  // floor on u_star in the Rouse number, m/s

    // Ferguson and Church (2004) drag constants, natural sand grains
    inline constexpr double FC_C1 = 18.0;
    inline constexpr double FC_C2 = 1.0;

    // The per-link data carry D50 only
    inline constexpr double D90_OVER_D50 = 1.5;
    // Effective roughness of a movable plane bed, ks' = 3 D90 (van Rijn 1984a, p. 1447)
    inline constexpr double KS_OVER_D90 = 3.0;
    // Reference level at least this fraction of the depth (van Rijn 1984b, eq. 37)
    inline constexpr double Z_REF_MIN_OVER_DEPTH = 0.01;
    // Maximum (bed) volumetric concentration, van Rijn (1984b) c0
    inline constexpr double C_MAX = 0.65;
    // Zero-velocity level of the log law over roughness ks, z0 = 0.033 ks (van Rijn 1984b, eq. 40)
    inline constexpr double Z0_OVER_KS = 0.033;
    // Intervals of the trapezoid rule for the depth integral of concentration times velocity
    inline constexpr int N_DEPTH_INTERVALS = 100;

    struct BedSourcedFlux {
        double flux = 0.0;  // suspended bed material transport rate, kg/s
        double rouse = 0.0; // Z = w_s / kappa u_star, overall u_star (dimensionless)
        double z_prime = 0.0;  // modified rouse number Z' = w_s / (beta kappa u_star) + phi
        double shields_grain = 0.0;  // grain-related Shields number theta'
        double c_ref = 0.0;  // reference concentration, volumetric
        double ustar_grain = 0.0;  // grain-related shear velocity u*' = g^0.5 U / C', m/s
        bool suspending = false;  // false if theta' <= theta_c, or if the depth does not exceed z_ref
    };

    /**
     * @brief Settling velocity of D50, Ferguson and Church (2004).
     * @param d50_mm Median grain size, mm.
     * @param rho_s Sediment density, kg/m^3.
     * @return Settling velocity w_s, m/s.
     */
    double settlingVelocity(double d50_mm, double rho_s);

    /**
     * @brief Nondimensional grain size D*, van Rijn (1984a) eq. 1.
     * @param d50_mm Median grain size, mm.
     * @param rho_s Sediment density, kg/m^3.
     * @return D*.
     */
    double dStar(double d50_mm, double rho_s);

    /**
     * @brief Critical Shields number from the van Rijn (1984a) fit to the Shields curve, Fig. 1.
     * @param d50_mm Median grain size, mm.
     * @param rho_s Sediment density, kg/m^3.
     * @return theta_c.
     */
    double criticalShields(double d50_mm, double rho_s);

    /**
     * @brief Effective roughness of a movable plane bed, ks' = 3 D90.
     * @param d50_mm Median grain size, mm.
     * @return ks', m.
     */
    double grainRoughness(double d50_mm);

    /**
     * @brief Reference level a = ks' with a minimum of 0.01 h (van Rijn 1984b, eq. 37).
     * @param d50_mm Median grain size, mm.
     * @param h Flow depth, m.
     * @return a, m.
     */
    double referenceLevel(double d50_mm, double h);

    /**
     * @brief Grain-related shear velocity u*' = g^0.5 u / C', C' = 18 log10(12 R_b / 3 D90)
     * (van Rijn 1984a, eqs. 16-18), with the bed hydraulic radius R_b taken as the depth.
     * C' / g^0.5 is the depth mean of (1 / kappa) ln(z / z0) over roughness 3 D90, so u*' is the
     * shear velocity at which the grain-roughness log law carries the mean velocity u.
     * @param state Hydraulic state (depth and velocity are used).
     * @param d50_mm Median grain size, mm.
     * @return u*', m/s; 0 when the flow is shallower than the roughness (C' undefined).
     */
    double grainShearVelocity(const hydraulics::HydraulicState& state, double d50_mm);

    /**
     * @brief Grain-related Shields number theta' = u*'^2 / ((s - 1) g D50).
     * @param ustar_grain Grain-related shear velocity u*', m/s.
     * @param d50_mm Median grain size, mm.
     * @param rho_s Sediment density, kg/m^3.
     * @return theta'.
     */
    double grainShields(double ustar_grain, double d50_mm, double rho_s);

    /**
     * @brief Reference concentration, van Rijn (1984b) eq. 38, with the transport stage T from
     * eq. 2; capped at C_MAX.
     * @param d50_mm Median grain size, mm.
     * @param rho_s Sediment density, kg/m^3.
     * @param a Reference level, m.
     * @param shields_grain Grain-related Shields number theta'.
     * @param shields_crit Critical Shields number theta_c.
     * @return c_a, volumetric.
     */
    double vanRijnCref(double d50_mm, double rho_s, double a, double shields_grain, double shields_crit);

    /**
     * @brief Diffusivity ratio (Schmidt number) beta, van Rijn (1984b) eq. 22, stated for
     * 0.1 < w_s/u* < 1; the ratio is clamped to that range.
     * @param ws Settling velocity, m/s.
     * @param ustar Total bed shear velocity, m/s.
     * @return beta.
     */
    double schmidtNumber(double ws, double ustar);

    /**
     * @brief Overall correction phi to the Rouse number, van Rijn (1984b) eq. 34, stated for
     * 0.01 <= w_s/u* <= 1; the ratio is clamped to that range.
     * @param ws Settling velocity, m/s.
     * @param ustar Total bed shear velocity, m/s.
     * @param c_ref Reference concentration, volumetric.
     * @return phi.
     */
    double phiFactor(double ws, double ustar, double c_ref);

    /**
     * @brief Suspended bed-material flux of a link: the depth integral, from the reference level
     * to the surface, of concentration (van Rijn 1984b eqs. 19a-19b) times the grain-roughness
     * log-law velocity, times the channel width.
     * @param state Hydraulic state of the link at its discharge.
     * @param d50_mm Median grain size, mm; 0 or below disables the pathway (zero flux).
     * @param rho_s Sediment density, kg/m^3.
     * @return Flux and the intermediate quantities; flux is 0 below the entrainment threshold
     *         or when the depth does not exceed the reference level.
     */
    BedSourcedFlux bedSourcedSuspension(const hydraulics::HydraulicState& state, double d50_mm, double rho_s);

} // namespace sediment
