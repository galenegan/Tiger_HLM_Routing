#pragma once
#include <cmath>

// Well-mixed store of a conservative constituent in a channel link whose water storage obeys the
// routing ODE (src/models/RHS.hpp):
//   dq/dt = v0 q^lambda / ((1 - lambda) L) * (q_in - q)
// That ODE is the water balance dS/dt = q_in - q of a store of volume S(q) = L q^(1 - lambda) / v0,
// with mean velocity v0 q^lambda. A constituent mass M mixed through that volume leaves with the
// outflow at rate (q / S) M, so
//   dM/dt = F_in - k M,   k = q / S(q) = v0 q^lambda / L.
// Holding F_in and k over one step dt gives the exact exponential update in advance().

namespace mixed_store {

    // Outflow rate constant k = v0 q^lambda / L, 1/s (q in m^3/s, L in m)
    inline double outflowRate(double q, double v0, double lambda, double L) {
        return v0 * std::pow(q, lambda) / L;
    }

    struct Step {
        double mass;      // mass held at the end of the step, kg
        double exported;  // mass carried out by the outflow during the step, kg
    };

    // Advances the store by dt_s seconds with inflow f_in (kg/s) and rate k (1/s, k > 0) held
    // constant. exported = f_in dt - change in storage, so mass is conserved to round-off.
    inline Step advance(double mass, double f_in, double k, double dt_s) {
        const double gain = -std::expm1(-k * dt_s);  // 1 - exp(-k dt), accurate for small k dt
        const double mass_new = mass - mass * gain + f_in * gain / k;
        return {mass_new, f_in * dt_s - (mass_new - mass)};
    }

} // namespace mixed_store
