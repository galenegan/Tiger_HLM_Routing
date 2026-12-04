#include "sediment.hpp"

#include <algorithm>

#include "models/hydraulics.hpp"
#include "models/mixed_store.hpp"
#include "models/sediment_closures.hpp"

void SedimentResults::resize(size_t n_owned, size_t n_steps_sed) {
    n_sed_steps = n_steps_sed;
    const size_t n = n_owned * n_sed_steps;
    hillslope_flux.assign(n, 0.0f);
    hillslope_conc.assign(n, 0.0);
    total_flux.assign(n, 0.0f);
    conc.assign(n, 0.0f);
    rouse.assign(n, 0.0f);
    hillslope_exported.assign(n_owned, 0.0);
}

std::pair<size_t, size_t> SupplyStepRange(size_t s,
  size_t n_steps,
  double supply_resolution,
  double dt) {

    // Rounded down and clamped like the results callback; at least one step
    const size_t first = std::min(static_cast<size_t>(s * supply_resolution / dt), n_steps - 1);
    const size_t end = std::clamp(static_cast<size_t>((s + 1) * supply_resolution / dt), first + 1, n_steps);
    return {first, end};
}

double MeanDischargeOverSupplyStep(const std::vector<float>& results,
  size_t local,
  size_t n_steps,
  size_t s,
  double supply_resolution,
  double dt) {

    const auto [first, end] = SupplyStepRange(s, n_steps, supply_resolution, dt);
    const float* row = &results[local * n_steps];
    double sum = 0.0;
    for (size_t n = first; n < end; ++n) {
        sum += row[n];
    }
    return sum / static_cast<double>(end - first);
}

void ComputeSedimentAtLevel(const ModelSetup& setup,
  const Partition& part,
  const RunoffData& supply,
  const std::vector<float>& results,
  size_t n_steps,
  const std::vector<size_t>& nodes_at_level,
  SedimentResults& sed) {

    const ModelConfig& cfg = setup.config;
    const size_t n_sed = sed.n_sed_steps;
    const bool use_supply = setup.supply_info.has_value();
    const double dt_s = cfg.dt * 60.0;

    #pragma omp parallel for schedule(runtime)
    for (size_t i = 0; i < nodes_at_level.size(); ++i) {
        const size_t global = nodes_at_level[i];
        if (!part.owns(global)) continue;
        const size_t local = part.local_of[global];

        const NodeInfo& node = setup.node_map.at(global);
        const SedLinkParams& p = setup.sed_params[global];
        const double B = hydraulics::solveWidth(p.width_a, p.width_b, p.drain_area_km2);
        const float* q_row = &results[local * n_steps];

        // Hillslope-sourced sediment, routed through this link's well-mixed store. Parents sit
        // at lower levels, so their hillslope_conc is complete. Their local indices are valid
        // because sediment runs on one rank only (runRouting).
        if (use_supply) {
            const double A_h = node.params[0];
            const double L = node.params[1];
            const double lambda = node.params[2];
            const double v0 = node.params[3];
            const size_t supply_row = supply.idToIndex.at(node.stream_id);

            std::vector<size_t> parent_local;
            parent_local.reserve(node.parents.size());
            for (size_t parent : node.parents) parent_local.push_back(part.local_of[parent]);

            double mass = sed.hillslope_store[local];
            double exported_chunk = 0.0;
            for (size_t s = 0; s < n_sed; ++s) {
                // supply.data is kg m-2 hr-1
                const double hill = supply.data[supply_row * supply.nTime + s] * A_h / 3600.0;  // kg/s
                const auto [first, end] = SupplyStepRange(s, n_steps, cfg.supply_resolution, cfg.dt);

                double exported = 0.0;  // kg over this supply step
                double volume = 0.0;    // m^3 of water over this supply step
                for (size_t n = first; n < end; ++n) {
                    // Parents deliver their hourly concentration at their routing-step discharge
                    double f_in = hill;
                    for (size_t pl : parent_local) {
                        f_in += sed.hillslope_conc[pl * n_sed + s] * results[pl * n_steps + n];
                    }
                    const double k = mixed_store::outflowRate(q_row[n], v0, lambda, L);
                    const auto step = mixed_store::advance(mass, f_in, k, dt_s);
                    mass = step.mass;
                    exported += step.exported;
                    volume += q_row[n] * dt_s;
                }

                const size_t out = local * n_sed + s;
                sed.hillslope_flux[out] = static_cast<float>(exported / ((end - first) * dt_s));
                sed.hillslope_conc[out] = exported / volume;
                exported_chunk += exported;
            }
            sed.hillslope_store[local] = mass;
            sed.hillslope_exported[local] = exported_chunk;
        }

        for (size_t s = 0; s < n_sed; ++s) {
            const size_t out = local * n_sed + s;

            // Resuspension from the bed
            double bed_sourced = 0.0;
            double bed_conc = 0.0;
            double rouse = 0.0;

            // TODO GCE: double check this...
            if (cfg.bed_source == 1) {
                const double q = MeanDischargeOverSupplyStep(results, local, n_steps, s, cfg.supply_resolution, cfg.dt);
                const auto hs = hydraulics::computeHydraulics(q, p.channel_slope, p.channel_manning_n, p.width_a, p.width_b,
                    p.drain_area_km2, p.d50_mm, cfg.rho_s, cfg.wide_channel);
                const auto bed = sediment::bedSourcedSuspension(hs, B, p.d50_mm, cfg.rho_s);
                bed_sourced = bed.flux;
                bed_conc = bed.flux / q;
                rouse = bed.rouse;
            }

            // Hillslope supply is treated entirely as fine sediment that the bed does not
            // contain, so the two pathways add without double counting
            sed.total_flux[out] = static_cast<float>(sed.hillslope_flux[out] + bed_sourced);
            sed.conc[out] = static_cast<float>(sed.hillslope_conc[out] + bed_conc);
            sed.rouse[out] = static_cast<float>(rouse);
        }
    }

}
