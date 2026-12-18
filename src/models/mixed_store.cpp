#include "mixed_store.hpp"

#include <cmath>

namespace mixed_store {

    double outflowRate(double q, double v0, double lambda, double L) {
        return v0 * std::pow(q, lambda) / L;
    }

    Step advance(double mass, double f_in, double k, double dt_s) {
        const double gain = -std::expm1(-k * dt_s);  // 1 - exp(-k dt), accurate for small k dt
        const double mass_new = mass - mass * gain + f_in * gain / k;
        return {mass_new, f_in * dt_s - (mass_new - mass)};
    }

} // namespace mixed_store
