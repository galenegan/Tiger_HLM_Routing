#pragma once

// Median bed-material grain size from channel slope and bankfull discharge,
// Tonina, Villarini and Marzadri (2026), "Distinct Sand- and Gravel-Bed Regimes Structure
// Riverbed Grain-Size Scaling", eqs. 31-34 and Table 1.
// Units: S dimensionless, Q_bf in m^3/s, D50 in mm.

namespace grain_size {

    // Calibration ranges (Sec. 2.1); outside them the relation is an extrapolation (Sec. 2.2.3)
    inline constexpr double SLOPE_CAL_MIN = 8.75e-6;
    inline constexpr double SLOPE_CAL_MAX = 0.0959;
    inline constexpr double QBF_CAL_MIN = 0.021;   // m^3/s
    inline constexpr double QBF_CAL_MAX = 2.16e5;  // m^3/s

    struct BedMaterial {
        double d50_mm = 0.0;  // median bed-material grain size, mm
        double p_sand = 0.0;  // probability of a sand bed, P(D50 < 2 mm)
    };

    /**
     * @brief Sand-bed probability P_s, eq. 31, with logit(P_s) = ln(P_s / (1 - P_s)) (eq. 2).
     * @param slope Channel slope, m/m; must be positive.
     * @param q_bf Bankfull discharge, m^3/s; must be positive.
     * @return P_s, between 0 and 1.
     */
    double sandBedProbability(double slope, double q_bf);

    /**
     * @brief D50 = D50_s^P_s * D50_g^(1 - P_s), eq. 34, with the slope-only sand branch (eq. 32)
     * and the slope-discharge gravel/coarser branch (eq. 33).
     * @param slope Channel slope, m/m; must be positive.
     * @param q_bf Bankfull discharge, m^3/s; must be positive.
     * @return D50 in mm and the sand-bed probability.
     */
    BedMaterial toninaD50(double slope, double q_bf);

} // namespace grain_size
