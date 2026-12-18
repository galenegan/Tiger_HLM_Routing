// Standalone checks of the suspended bed-material closure on the one-link test domain.
// Build and run with `make check-closures`. Compiled without -ffast-math, which would let
// the compiler assume no NaN or inf and drop the finiteness checks.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "models/grain_size.hpp"
#include "models/hydraulics.hpp"
#include "models/sediment_closures.hpp"

namespace {

// data/test_one_link/sediment_params.csv and data/test_config.yaml
constexpr double SLOPE = 0.01;
constexpr double MANNING_N = 0.035;
constexpr double WIDTH_A = 2.7;
constexpr double WIDTH_B = 0.5;
constexpr double DRAIN_AREA_KM2 = 0.115;
constexpr double D50_MM = 0.5;
constexpr double RHO_S = 2650.0;
constexpr double Q_PLATEAU = 0.155556;  // steady discharge for 5 mm/hr runoff, m^3/s

int n_fail = 0;

void check(bool ok, const char* what, double q) {
    if (!ok) {
        std::printf("FAIL: %s (Q = %g)\n", what, q);
        ++n_fail;
    }
}

bool finite(const hydraulics::HydraulicState& hydraulic_state) {
    return std::isfinite(hydraulic_state.depth) && std::isfinite(hydraulic_state.velocity) && std::isfinite(hydraulic_state.ustar) &&
           std::isfinite(hydraulic_state.shields) && std::isfinite(hydraulic_state.froude);
}

bool finite(const sediment::BedSourcedFlux& bed_flux) {
    return std::isfinite(bed_flux.flux) && std::isfinite(bed_flux.rouse) && std::isfinite(bed_flux.z_prime) &&
           std::isfinite(bed_flux.shields_grain) && std::isfinite(bed_flux.c_ref) &&
           std::isfinite(bed_flux.ustar_grain);
}

bool close(double value, double reference, double rel_tol) {
    return std::abs(value - reference) <= rel_tol * std::abs(reference);
}

hydraulics::HydraulicState hydraulicsAt(double q, double slope, double d50_mm, bool wide_channel) {
    const hydraulics::Channel channel{slope, MANNING_N,
                                      hydraulics::solveWidth(WIDTH_A, WIDTH_B, DRAIN_AREA_KM2), d50_mm};
    return hydraulics::computeHydraulics(q, channel, RHO_S, wide_channel);
}

// Flux is zero below the entrainment threshold, positive above it, and nondecreasing in Q
void sweepDischarge(bool wide_channel) {
    std::printf("\nDischarge sweep, %s depth\n", wide_channel ? "wide-channel" : "rectangular");
    std::printf("%11s %11s %11s %11s %5s %9s %9s %11s %9s %11s\n",
                "Q m3/s", "h m", "theta", "theta'", "susp", "Rouse", "Z'", "c_ref",
                "u*' m/s", "flux kg/s");

    double prev_flux = 0.0;
    bool any_below = false, any_above = false;
    for (int k = 0; k <= 56; ++k) {  // 1e-6 to 10 m^3/s, 8 per decade
        const double q = std::pow(10.0, -6.0 + k / 8.0);
        const auto hydraulic_state = hydraulicsAt(q, SLOPE, D50_MM, wide_channel);
        const auto bed_flux = sediment::bedSourcedSuspension(hydraulic_state, D50_MM, RHO_S);
        std::printf("%11.4e %11.4e %11.4e %11.4e %5d %9.4f %9.4f %11.4e %9.4f %11.4e\n",
                    q, hydraulic_state.depth, hydraulic_state.shields, bed_flux.shields_grain, bed_flux.suspending, bed_flux.rouse,
                    bed_flux.z_prime, bed_flux.c_ref, bed_flux.ustar_grain, bed_flux.flux);

        check(finite(hydraulic_state) && finite(bed_flux), "non-finite output", q);
        check(bed_flux.suspending ? bed_flux.flux > 0.0 : bed_flux.flux == 0.0,
              "flux must be nonzero exactly when suspending", q);
        if (bed_flux.suspending) {
            check(bed_flux.flux >= prev_flux, "flux decreased with increasing Q", q);
            prev_flux = bed_flux.flux;
            any_above = true;
        } else {
            check(!any_above, "suspension stopped at a higher Q", q);
            any_below = true;
        }
    }
    check(any_below && any_above, "entrainment threshold not crossed inside the sweep", 0.0);
}

// Zero and negative inputs must give finite, non-negative output
void checkEdgeCases() {
    const double B = hydraulics::solveWidth(WIDTH_A, WIDTH_B, DRAIN_AREA_KM2);
    struct Case { const char* label; double q, slope, d50_mm; };
    const Case cases[] = {
        {"Q = 0",       0.0,       SLOPE, D50_MM},
        {"Q < 0",      -1.0,       SLOPE, D50_MM},
        {"slope = 0",   Q_PLATEAU, 0.0,   D50_MM},
        {"slope < 0",   Q_PLATEAU, -0.01, D50_MM},
        {"D50 = 0",     Q_PLATEAU, SLOPE, 0.0},
        {"D50 < 0",     Q_PLATEAU, SLOPE, -0.5},
    };
    std::printf("\nEdge cases\n");
    for (bool wide_channel : {true, false}) {
        for (const auto& test_case : cases) {
            const auto hydraulic_state = hydraulicsAt(test_case.q, test_case.slope, test_case.d50_mm, wide_channel);
            const auto bed_flux = sediment::bedSourcedSuspension(hydraulic_state, test_case.d50_mm, RHO_S);
            const bool ok = finite(hydraulic_state) && finite(bed_flux) && bed_flux.flux >= 0.0;
            std::printf("  %-10s %-12s flux %11.4e  %s\n", test_case.label,
                        wide_channel ? "wide" : "rectangular", bed_flux.flux, ok ? "ok" : "FAIL");
            check(ok, test_case.label, test_case.q);
        }
    }
    const hydraulics::HydraulicState still{0.0, 0.0, 0.0, 0.0, 0.0, B};
    const auto bed_flux = sediment::bedSourcedSuspension(still, D50_MM, RHO_S);
    const bool ok = finite(bed_flux) && bed_flux.flux >= 0.0;
    std::printf("  %-23s flux %11.4e  %s\n", "ustar = 0, depth = 0", bed_flux.flux, ok ? "ok" : "FAIL");
    check(ok, "ustar = 0, depth = 0", 0.0);
}

// Reference values from an independent Python implementation of the same formulas
// (wide-channel depth, FC constants 18 and 1.0, D90 = 1.5 D50, log-law velocity driven by the
// grain shear velocity), quoted to 6 significant figures, hence the tolerance.
void checkPlateau() {
    const double rel_tol = 1e-4;
    const double B = hydraulics::solveWidth(WIDTH_A, WIDTH_B, DRAIN_AREA_KM2);
    const auto hydraulic_state = hydraulicsAt(Q_PLATEAU, SLOPE, D50_MM, true);
    const auto bed_flux = sediment::bedSourcedSuspension(hydraulic_state, D50_MM, RHO_S);
    const double ws = sediment::settlingVelocity(D50_MM, RHO_S);
    const double d_star = sediment::dStar(D50_MM, RHO_S);
    const double theta_c = sediment::criticalShields(D50_MM, RHO_S);

    std::printf("\nPlateau, Q = %g m^3/s\n", Q_PLATEAU);
    std::printf("  settling velocity %.6f m/s (ref 0.0710496)\n", ws);
    std::printf("  D* %.5f (ref 12.6480), critical Shields %.6f (ref 0.0310354)\n", d_star, theta_c);
    std::printf("  total Shields %.4f, grain Shields %.6f (ref 0.356835)\n", hydraulic_state.shields, bed_flux.shields_grain);
    std::printf("  c_ref %.6f (ref 0.0529560), Rouse %.5f (ref 1.32250), Z' %.5f (ref 1.39887)\n",
                bed_flux.c_ref, bed_flux.rouse, bed_flux.z_prime);
    std::printf("  flux %.6f kg/s (ref 0.332818)\n", bed_flux.flux);
    std::printf("  grain shear velocity %.6f m/s (ref 0.0537397), u*'/u* %.4f\n",
                bed_flux.ustar_grain, bed_flux.ustar_grain / hydraulic_state.ustar);
    check(close(ws, 0.0710496, rel_tol), "plateau settling velocity", Q_PLATEAU);
    check(close(d_star, 12.6480, rel_tol), "plateau D*", Q_PLATEAU);
    check(close(theta_c, 0.0310354, rel_tol), "plateau critical Shields", Q_PLATEAU);
    check(close(bed_flux.shields_grain, 0.356835, rel_tol), "plateau grain Shields", Q_PLATEAU);
    check(close(bed_flux.c_ref, 0.0529560, rel_tol), "plateau reference concentration", Q_PLATEAU);
    check(close(bed_flux.rouse, 1.32250, rel_tol), "plateau Rouse number", Q_PLATEAU);
    check(close(bed_flux.z_prime, 1.39887, rel_tol), "plateau Z'", Q_PLATEAU);
    check(close(bed_flux.ustar_grain, 0.0537397, rel_tol), "plateau grain shear velocity", Q_PLATEAU);
    check(close(bed_flux.flux, 0.332818, rel_tol), "plateau flux", Q_PLATEAU);

    // Grain shear cannot exceed total shear (Manning n at least the grain-only value)
    check(bed_flux.ustar_grain <= hydraulic_state.ustar, "plateau grain shear velocity exceeds total", Q_PLATEAU);

    // The profile (u*' / kappa) ln(z / z0) carries the Manning mean velocity over [a, h]
    const double a = sediment::referenceLevel(D50_MM, hydraulic_state.depth);
    const double z0 = sediment::Z0_OVER_KS * sediment::grainRoughness(D50_MM);
    auto antiderivative = [z0](double z) { return z * std::log(z / z0) - z; };
    const double mean_velocity = bed_flux.ustar_grain / sediment::KAPPA *
                                 (antiderivative(hydraulic_state.depth) - antiderivative(a)) / (hydraulic_state.depth - a);
    std::printf("  profile mean velocity over [a, h] / Manning velocity = %.4f\n",
                mean_velocity / hydraulic_state.velocity);
    check(close(mean_velocity, hydraulic_state.velocity, 0.02), "plateau profile mean velocity within 2% of U",
          Q_PLATEAU);

    // van Rijn (1984b) eqs. 43-44, q_s = F u d c_a, stated to reproduce the depth
    // integral within about 25% for 0.3 <= Z' <= 3. The printed a/d range reads
    // "0.1 <= a/d <= 0.1"; Fig. 17 covers a/d = 0.01-0.1.
    const double a_over_d = sediment::referenceLevel(D50_MM, hydraulic_state.depth) / hydraulic_state.depth;
    const double zp = bed_flux.z_prime;
    const double F = (std::pow(a_over_d, zp) - std::pow(a_over_d, 1.2)) /
                     (std::pow(1.0 - a_over_d, zp) * (1.2 - zp));
    const double flux_F = B * RHO_S * F * hydraulic_state.velocity * hydraulic_state.depth * bed_flux.c_ref;
    std::printf("  eqs. 43-44 flux %.6f kg/s, integral / eqs. 43-44 = %.4f\n",
                flux_F, bed_flux.flux / flux_F);
    check(close(bed_flux.flux, flux_F, 0.25), "plateau flux within 25% of van Rijn eqs. 43-44", Q_PLATEAU);
}

// Tonina et al. (2026) eqs. 31-34 against an independent Python evaluation (6 significant figures)
void checkGrainSize() {
    const double rel_tol = 1e-5;
    struct Case { double slope, q_bf, p_sand, d50_mm, d50_sand, d50_gravel; };
    const Case cases[] = {
        {0.01,   0.156, 0.0455661, 11.4506,  0.511755, 13.2821},   // test link, gravel bed
        {1e-4,   1.0,   0.992852,  0.285979, 0.281879, 2.12623},   // sand bed
        {0.0015, 1.0,   0.47872,   1.99505,  0.400282, 8.72145},   // near P_s = 0.5
    };
    std::printf("\nGrain size, Tonina et al. (2026)\n");
    for (const auto& test_case : cases) {
        const auto bed = grain_size::toninaD50(test_case.slope, test_case.q_bf);
        std::printf("  S %.1e, Q_bf %g m^3/s: P_s %.6f (ref %g), D50 %.6f mm (ref %g)\n",
                    test_case.slope, test_case.q_bf, bed.p_sand, test_case.p_sand, bed.d50_mm, test_case.d50_mm);
        check(close(bed.p_sand, test_case.p_sand, rel_tol), "sand-bed probability", test_case.q_bf);
        check(close(bed.d50_mm, test_case.d50_mm, rel_tol), "Tonina D50", test_case.q_bf);
        check(bed.p_sand > 0.0 && bed.p_sand < 1.0, "sand-bed probability outside (0, 1)", test_case.q_bf);
        check(bed.d50_mm >= test_case.d50_sand && bed.d50_mm <= test_case.d50_gravel,
              "D50 outside the sand and gravel branch values", test_case.q_bf);
    }
}

// Coarse bed whose reference level a = 3 D90 lies above mid-depth over a range of flows: link
// 420545987 of the 786-link network with the CONUS-built parameters (slope, width and Q_bf
// from the sediment CSV, D50 from Tonina et al.). Flux must stay finite, start from near zero
// when the depth first exceeds a, rise with Q, and be continuous where a crosses mid-depth.
void checkCoarseShallowBed() {
    const double slope = 0.021019;
    const double B = hydraulics::solveWidth(3.12, 0.415, 2.045);
    const double d50_mm = grain_size::toninaD50(slope, 4.5693399043841785).d50_mm;
    const hydraulics::Channel channel{slope, MANNING_N, B, d50_mm};
    std::printf("\nCoarse bed, D50 %.2f mm, a = %.4f m\n", d50_mm,
                sediment::grainRoughness(d50_mm));

    double prev_flux = 0.0, first_flux = -1.0, max_flux_upper = 0.0;
    bool any_upper = false, any_lower = false;
    for (double q = 1.4; q <= 20.0; q *= 1.002) {
        const auto hydraulic_state = hydraulics::computeHydraulics(q, channel, RHO_S, false);
        const auto bed_flux = sediment::bedSourcedSuspension(hydraulic_state, d50_mm, RHO_S);
        const double a_over_h = sediment::referenceLevel(d50_mm, hydraulic_state.depth) / hydraulic_state.depth;
        check(finite(bed_flux) && bed_flux.flux >= 0.0, "coarse bed: non-finite or negative flux", q);
        check(bed_flux.flux >= prev_flux, "coarse bed: flux decreased with increasing Q", q);
        prev_flux = bed_flux.flux;
        if (bed_flux.suspending && first_flux < 0.0) first_flux = bed_flux.flux;
        if (bed_flux.suspending && a_over_h > 0.5) {
            any_upper = true;
            max_flux_upper = std::max(max_flux_upper, bed_flux.flux);
        }
        if (bed_flux.suspending && a_over_h <= 0.5) any_lower = true;
    }
    std::printf("  first suspending flux %.4e kg/s; largest with a/h > 0.5 %.4e kg/s\n",
                first_flux, max_flux_upper);
    check(any_upper && any_lower, "coarse bed: sweep does not span a/h = 0.5", 0.0);
    check(first_flux >= 0.0 && first_flux < 1e-2, "coarse bed: flux not near 0 at onset", 0.0);

    // Same flow state on either side of h = 2a
    const double a = sediment::grainRoughness(d50_mm);
    const auto hs_mid = hydraulics::computeHydraulics(4.5, channel, RHO_S, false);
    auto at_depth = [&](double h) {
        hydraulics::HydraulicState hydraulic_state = hs_mid;
        hydraulic_state.depth = h;
        return sediment::bedSourcedSuspension(hydraulic_state, d50_mm, RHO_S).flux;
    };
    const double below = at_depth(2.0 * a * (1.0 - 1e-9));
    const double above = at_depth(2.0 * a * (1.0 + 1e-9));
    std::printf("  flux at h = 2a (1 -/+ 1e-9): %.8e / %.8e kg/s\n", below, above);
    check(below > 0.0 && close(below, above, 1e-6), "coarse bed: flux jumps where a = h/2", 4.5);
}

}  // namespace

int main() {
    sweepDischarge(true);
    sweepDischarge(false);
    checkEdgeCases();
    checkPlateau();
    checkGrainSize();
    checkCoarseShallowBed();
    std::printf("\n%s: %d failure(s)\n", n_fail ? "FAILED" : "PASSED", n_fail);
    return n_fail ? 1 : 0;
}
