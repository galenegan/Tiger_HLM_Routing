#pragma once

// Well-mixed store of a conservative constituent in a channel link whose water storage obeys the
// routing ODE (src/models/RHS.hpp):
//   dq/dt = v0 q^lambda / ((1 - lambda) L) * (q_in - q)
// That ODE is the water balance dS/dt = q_in - q of a store of volume S(q) = L q^(1 - lambda) / v0,
// with mean velocity v0 q^lambda. A constituent mass M mixed through that volume leaves with the
// outflow at rate (q / S) M, so
//   dM/dt = F_in - k M,   k = q / S(q) = v0 q^lambda / L.
// Holding F_in and k over one step dt gives the exact exponential update in advance().

namespace mixed_store {

    struct Step {
        double mass = 0.0;      // mass held at the end of the step, kg
        double exported = 0.0;  // mass carried out by the outflow during the step, kg
    };

    /**
     * @brief Outflow rate constant k = v0 q^lambda / L of the store.
     * @param q Discharge, m^3/s.
     * @param v0 Reference channel velocity of the routing ODE, m/s.
     * @param lambda Exponent of the routing ODE.
     * @param L Link length, m.
     * @return k, 1/s.
     */
    double outflowRate(double q, double v0, double lambda, double L);

    /**
     * @brief Advances the store over one step with inflow and rate constant held constant.
     * Exported mass = inflow over the step - change in storage, so mass is conserved to round-off.
     * @param mass Mass held at the start of the step, kg.
     * @param f_in Inflow, kg/s.
     * @param k Outflow rate constant, 1/s; must be positive.
     * @param dt_s Step length, s.
     * @return Mass at the end of the step and mass exported during it.
     */
    Step advance(double mass, double f_in, double k, double dt_s);

} // namespace mixed_store
