// Standalone checks of the well-mixed channel store (src/models/mixed_store.hpp).
// Build and run with `make check-mixed-store`.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "models/mixed_store.hpp"

namespace {

// Routing parameters of the one-link test domain, data/test_one_link/params.csv
constexpr double L = 330.0;     // link length, m
constexpr double LAMBDA = 0.44;
constexpr double V0 = 1.67;     // m/s
constexpr double DT_S = 60.0;   // routing step, s

int n_fail = 0;

void check(bool ok, const char* what) {
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++n_fail;
}

double storeVolume(double q) {  // S(q) = L q^(1 - lambda) / v0, m^3
    return L * std::pow(q, 1.0 - LAMBDA) / V0;
}

// exported + change in storage = inflow, and exported >= 0, over k dt from 1e-6 to 50
void massBalance() {
    double worst = 0.0;
    bool nonnegative = true;
    for (double log_kdt = -6.0; log_kdt <= std::log10(50.0); log_kdt += 0.25) {
        const double k = std::pow(10.0, log_kdt) / DT_S;
        for (double mass : {0.0, 1.0, 1e3}) {
            for (double f_in : {0.0, 0.3, 5.0}) {
                const auto step = mixed_store::advance(mass, f_in, k, DT_S);
                const double scale = std::max({1.0, f_in * DT_S, mass});
                const double residual = step.exported + (step.mass - mass) - f_in * DT_S;
                worst = std::max(worst, std::abs(residual) / scale);
                nonnegative = nonnegative && step.exported >= -1e-12 * scale;
            }
        }
    }
    std::printf("      largest relative mass residual %.3g\n", worst);
    check(worst < 1e-12, "mass balance to round-off");
    check(nonnegative, "exported mass is never negative");
}

// Constant q and inflow concentration c: M -> c S(q), outflow concentration -> c
void steadyState() {
    const double q = 0.155556, c = 1.0;
    const double k = mixed_store::outflowRate(q, V0, LAMBDA, L);
    double mass = 0.0, exported = 0.0;
    for (int n = 0; n < 2000; ++n) {
        const auto step = mixed_store::advance(mass, c * q, k, DT_S);
        mass = step.mass;
        exported = step.exported;
    }
    const double mass_rel = mass / (c * storeVolume(q)) - 1.0;
    const double conc_rel = exported / (q * DT_S) / c - 1.0;
    std::printf("      residence time %.1f s; store / (c S) - 1 = %.3g; outflow c / c - 1 = %.3g\n",
                1.0 / k, mass_rel, conc_rel);
    check(std::abs(mass_rel) < 1e-9, "steady store holds c S(q)");
    check(std::abs(conc_rel) < 1e-9, "steady outflow concentration equals inflow concentration");
}

// Small k dt exports almost nothing; large k dt flushes the store and passes the inflow through
void limits() {
    const double mass = 10.0, f_in = 0.5;
    const double k_small = 1e-9 / DT_S;
    const auto slow = mixed_store::advance(mass, f_in, k_small, DT_S);
    check(slow.exported <= 1e-8 * (f_in * DT_S + mass), "k dt -> 0: store retains everything");

    const double k_large = 50.0 / DT_S;
    const auto fast = mixed_store::advance(mass, f_in, k_large, DT_S);
    const double expected = f_in * DT_S + mass - f_in / k_large;  // store ends at f_in / k
    check(std::abs(fast.exported - expected) <= 1e-12 * expected,
          "k dt large: store flushes to its steady value f_in / k");
}

// One link on a storm hydrograph: q follows the routing ODE, inflow carries concentration c, the
// store starts full at c S(q0). The hourly outflow concentration should stay near c; the
// departure comes from holding k and q constant over each routing step.
void storm() {
    const double c = 1.0;
    const double q0 = 0.01;
    const int n_hours = 72, steps_per_hour = 60, substeps = 60;
    auto q_in = [](double t_hr) {  // m^3/s; triangular storm on a base flow
        const double base = 0.01, peak = 1.0;
        if (t_hr < 6.0 || t_hr > 30.0) return base;
        return t_hr < 12.0 ? base + (peak - base) * (t_hr - 6.0) / 6.0
                           : base + (peak - base) * (30.0 - t_hr) / 18.0;
    };

    double q = q0, mass = c * storeVolume(q0), worst = 0.0;
    for (int h = 0; h < n_hours; ++h) {
        double exported = 0.0, volume = 0.0;
        for (int n = 0; n < steps_per_hour; ++n) {
            const double t_hr = h + n / static_cast<double>(steps_per_hour);
            const double qin = q_in(t_hr);
            // The model stores q at the start of each routing step; use it over the step
            const double k = mixed_store::outflowRate(q, V0, LAMBDA, L);
            const auto step = mixed_store::advance(mass, c * qin, k, DT_S);
            mass = step.mass;
            exported += step.exported;
            volume += q * DT_S;
            // Advance q through the step with small explicit substeps of the routing ODE
            const double h_sub = DT_S / substeps;
            for (int i = 0; i < substeps; ++i) {
                q += h_sub * V0 * std::pow(q, LAMBDA) / ((1.0 - LAMBDA) * L) * (qin - q);
            }
        }
        worst = std::max(worst, std::abs(exported / volume / c - 1.0));
    }
    std::printf("      largest hourly |c_out / c - 1| over the storm: %.4f\n", worst);
    check(worst < 0.05, "storm: hourly outflow concentration within 5% of inflow concentration");
}

} // namespace

int main() {
    std::printf("Mixed channel store checks\n");
    massBalance();
    steadyState();
    limits();
    storm();
    std::printf("%s: %d failure(s)\n", n_fail ? "FAILED" : "OK", n_fail);
    return n_fail ? 1 : 0;
}
