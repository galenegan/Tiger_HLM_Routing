#include "grain_size.hpp"

#include <cmath>

namespace grain_size {

    // Coefficients are those of Tonina et al. (2026), Table 1

    double sandBedProbability(double slope, double q_bf) {
        const double logit = -12.1362 - 4.2675 * std::log10(slope) - 0.6931 * std::log10(q_bf);
        return 1.0 / (1.0 + std::exp(-logit));
    }

    BedMaterial toninaD50(double slope, double q_bf) {
        const double p_sand = sandBedProbability(slope, q_bf);
        const double d50_sand = 0.9291 * std::pow(slope, 0.1295);
        const double d50_gravel = 258.47 * std::pow(slope, 0.5212) * std::pow(q_bf, 0.3058);
        return {std::pow(d50_sand, p_sand) * std::pow(d50_gravel, 1.0 - p_sand), p_sand};
    }

} // namespace grain_size
