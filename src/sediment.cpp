#include "sediment.hpp"

#include <algorithm>

#include "models/hydraulics.hpp"
#include "models/mixed_store.hpp"
#include "models/sediment_closures.hpp"
#include "utils/units.hpp"

size_t SupplyStepCount(size_t chunk_minutes, int supply_resolution) {
    const size_t resolution = static_cast<size_t>(supply_resolution);
    return (chunk_minutes + resolution - 1) / resolution;
}

void SedimentResults::resize(size_t n_owned, size_t n_steps_sed) {
    n_sed_steps = n_steps_sed;
    const size_t n_values = n_owned * n_sed_steps;
    hillslope_flux.assign(n_values, 0.0f);
    hillslope_conc.assign(n_values, 0.0);
    total_flux.assign(n_values, 0.0f);
    conc.assign(n_values, 0.0f);
    rouse.assign(n_values, 0.0f);
    hillslope_exported.assign(n_owned, 0.0);
}

std::pair<size_t, size_t> SupplyStepRange(size_t supply_step,
  size_t n_steps,
  double supply_resolution,
  double dt) {

    // Rounded down and clamped to the chunk; at least one step
    const size_t first = std::min(static_cast<size_t>(supply_step * supply_resolution / dt), n_steps - 1);
    const size_t end = std::clamp(static_cast<size_t>((supply_step + 1) * supply_resolution / dt),
                                  first + 1, n_steps);
    return {first, end};
}

double MeanDischargeOverSupplyStep(const std::vector<float>& results,
  size_t local,
  size_t n_steps,
  size_t supply_step,
  double supply_resolution,
  double dt) {

    const auto [first, end] = SupplyStepRange(supply_step, n_steps, supply_resolution, dt);
    const float* row = &results[local * n_steps];
    double sum = 0.0;
    for (size_t n = first; n < end; ++n) {
        sum += row[n];
    }
    return sum / static_cast<double>(end - first);
}

void ComputeSedimentAtLevel(const ModelSetup& setup,
  const Partition& part,
  const BoundaryExchange& ex,
  const RunoffData& supply,
  const std::vector<float>& results,
  size_t n_steps,
  const std::vector<size_t>& nodes_at_level,
  SedimentResults& sed) {

    const ModelConfig& cfg = setup.config;
    const size_t n_sed = sed.n_sed_steps;
    const bool use_supply = setup.supply_info.has_value();
    const double dt_s = cfg.dt * SECONDS_PER_MINUTE;

    #pragma omp parallel for schedule(runtime)
    for (size_t i = 0; i < nodes_at_level.size(); ++i) {
        const size_t global = nodes_at_level[i];
        if (!part.owns(global)) continue;
        const size_t local = part.local_of[global];

        const NodeInfo& node = setup.node_map.at(global);
        const SedLinkParams& link_params = setup.sed_params[global];
        const float* q_row = &results[local * n_steps];

        // Hillslope-sourced sediment, routed through this link's well-mixed store. Parents sit
        // at lower levels, so their hillslope_conc is complete; a parent on another rank was
        // received before this pass.
        if (use_supply) {
            const double A_h = node.params[0];
            const double L = node.params[1];
            const double lambda = node.params[2];
            const double v0 = node.params[3];
            const size_t supply_row = supply.idToIndex.at(node.stream_id);

            // Each parent's discharge [n_steps] and hillslope-sourced concentration [n_sed]
            std::vector<std::pair<const float*, const double*>> parent_series;
            parent_series.reserve(node.parents.size());
            for (size_t parent : node.parents) {
                if (part.owns(parent)) {
                    const size_t parent_local = part.local_of[parent];
                    parent_series.emplace_back(&results[parent_local * n_steps],
                                               &sed.hillslope_conc[parent_local * n_sed]);
                } else {
                    parent_series.emplace_back(ex.arrived.at(parent), ex.arrived_conc.at(parent));
                }
            }

            double mass = sed.hillslope_store[local];
            double exported_chunk = 0.0;
            for (size_t s = 0; s < n_sed; ++s) {
                // supply.data is kg m-2 hr-1
                const double hillslope_supply =
                    supply.data[supply_row * supply.nTime + s] * A_h / SECONDS_PER_HOUR;  // kg/s
                const auto [first, end] = SupplyStepRange(s, n_steps, cfg.supply_resolution, cfg.dt);

                double exported = 0.0;  // kg over this supply step
                double volume = 0.0;    // m^3 of water over this supply step
                for (size_t n = first; n < end; ++n) {
                    // Parents deliver their hourly concentration at their routing-step discharge
                    double f_in = hillslope_supply;
                    for (const auto& [q_parent, c_parent] : parent_series) {
                        f_in += c_parent[s] * q_parent[n];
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
                const auto hydraulic_state = hydraulics::computeHydraulics(q, link_params.channel(), cfg.rho_s, cfg.wide_channel);
                const auto bed = sediment::bedSourcedSuspension(hydraulic_state, link_params.d50_mm, cfg.rho_s);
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

double ImportedHillslopeMass(const ModelConfig& cfg,
  const BoundaryExchange& ex,
  size_t n_steps,
  size_t n_sed) {

    const double dt_s = cfg.dt * SECONDS_PER_MINUTE;
    double imported = 0.0;
    for (const auto& [parent, c_parent] : ex.arrived_conc) {
        const float* q_parent = ex.arrived.at(parent);
        for (size_t s = 0; s < n_sed; ++s) {
            const auto [first, end] = SupplyStepRange(s, n_steps, cfg.supply_resolution, cfg.dt);
            for (size_t n = first; n < end; ++n) {
                imported += c_parent[s] * q_parent[n] * dt_s;
            }
        }
    }
    return imported;
}
