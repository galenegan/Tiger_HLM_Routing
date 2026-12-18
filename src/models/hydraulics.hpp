#pragma once

// Depth-averaged hydraulics of one link's channel from its discharge, by Manning's equation for
// a rectangular section of fixed width.

namespace hydraulics {

    // Physical constants
    inline constexpr double G = 9.81;        // gravitational acceleration, m/s^2
    inline constexpr double RHO_W = 1000.0;  // water density, kg/m^3

    // Lower bounds for stable computations
    inline constexpr double Q_MIN = 1e-8; // m^3/s
    inline constexpr double SLOPE_MIN = 1e-5; // m/m
    inline constexpr double WIDTH_MIN = 0.5; // m

    // Properties of one link's channel that do not change in time
    struct Channel {
        double slope = 0.0;      // bed slope, m/m
        double manning_n = 0.0;  // Manning roughness, s/m^(1/3)
        double width = 0.0;      // m, from solveWidth (at least WIDTH_MIN)
        double d50_mm = 0.0;     // median bed grain size, mm; 0 when there is none
    };

    struct HydraulicState {
        double depth = 0.0;     // m
        double velocity = 0.0;  // depth-averaged, m/s
        double ustar = 0.0;     // total bed shear velocity (g h S)^0.5, m/s
        double shields = 0.0;   // total Shields number; 0 without a grain size
        double froude = 0.0;    // Froude number
        double width = 0.0;     // m, the channel width the state was computed for
    };

    /**
     * @brief Bankfull channel width from drainage area, B = a * A_d^b, floored at WIDTH_MIN.
     * @param width_a Coefficient a, m per km^(2b).
     * @param width_b Exponent b, dimensionless.
     * @param drain_area_km2 Upstream drainage area A_d, km^2; negative values are taken as 0.
     * @return Channel width, m.
     */
    double solveWidth(double width_a, double width_b, double drain_area_km2);

    /**
     * @brief Flow depth from Manning's equation.
     * @param q Discharge, m^3/s.
     * @param slope Bed slope, m/m.
     * @param manning_n Manning roughness, s/m^(1/3).
     * @param width Channel width, m.
     * @param wide_channel True for the wide-channel approximation (hydraulic radius = depth);
     *        false for a rectangular section, which falls back to the wide-channel value if its
     *        root finder fails.
     * @return Depth, m.
     */
    double solveDepth(double q, double slope, double manning_n, double width, bool wide_channel);

    /**
     * @brief Hydraulic state of a channel at one discharge.
     * @param q Discharge, m^3/s; floored at Q_MIN.
     * @param channel The link's channel; its slope is floored at SLOPE_MIN.
     * @param rho_s Sediment density, kg/m^3, for the Shields number.
     * @param wide_channel As for solveDepth.
     * @return Depth, velocity, shear velocity, Shields and Froude numbers, and the width used.
     */
    HydraulicState computeHydraulics(double q, const Channel& channel, double rho_s, bool wide_channel);

} // namespace hydraulics
