#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "boundary_exchange.hpp"
#include "model_setup.hpp"
#include "partition.hpp"

// Sediment results for a single chunk.
// Per-step entries [local * n_sed_steps + s] are link part.global_of[local] at supply step s.
// Hillslope-sourced sediment is routed through a well-mixed store in each link
// (models/mixed_store.hpp), so it reaches downstream links with the travel time of the water.
struct SedimentResults {
    size_t n_sed_steps = 0;
    std::vector<float> hillslope_flux;  // kg/s, hillslope-sourced sediment leaving the link
    // kg/m^3, hillslope-sourced mass / water volume leaving the link. Double, because downstream
    // links rebuild the parent's exported mass from it and float rounding would break mass closure.
    std::vector<double> hillslope_conc;
    std::vector<float> total_flux;  // kg/s, hillslope + bed sourced
    std::vector<float> conc;  // kg/m^3, total concentration
    std::vector<float> rouse;  // Rouse number Z
    std::vector<double> hillslope_exported;  // kg per link, hillslope-sourced mass that left it in this chunk

    // kg per link, hillslope-sourced mass held in the channel. Carried from chunk to chunk;
    // resize() leaves it unchanged.
    std::vector<double> hillslope_store;

    // Sizes the per-step arrays for n_owned links and n_steps_sed supply steps, zeroed, and
    // zeroes hillslope_exported; hillslope_store is unchanged
    void resize(size_t n_owned, size_t n_steps_sed);
};

/**
 * @brief Number of supply steps covering a chunk. The last one is partial when
 * supply_resolution does not divide the chunk, which happens only with the hillslope
 * pathway off: with it on, supply_resolution equals runoff.resolution.
 * @param chunk_minutes Length of the chunk, minutes.
 * @param supply_resolution Length of a supply step, minutes.
 * @return Supply steps in the chunk.
 */
size_t SupplyStepCount(size_t chunk_minutes, int supply_resolution);

/**
 * @brief Routing steps [first, end) that make up a supply step, i.e. the steps in
 * [supply_step * supply_resolution, (supply_step + 1) * supply_resolution) minutes. At least one step.
 * @param supply_step Supply step index within the chunk.
 * @param n_steps Routing steps in the chunk.
 * @param supply_resolution Length of a supply step, minutes.
 * @param dt Length of a routing step, minutes.
 * @return first and end routing step indices.
 */
std::pair<size_t, size_t> SupplyStepRange(
  size_t supply_step,
  size_t n_steps,
  double supply_resolution,
  double dt
);

/**
 * @brief Mean discharge of one link over a supply step (the routing steps of SupplyStepRange).
 * Supply is a rate over that interval, so discharge is averaged over the same interval.
 * @param results Discharge of this rank's links, [local * n_steps + step], m^3/s.
 * @param local Local index of the link.
 * @param n_steps Routing steps in the chunk.
 * @param supply_step Supply step index within the chunk.
 * @param supply_resolution Length of a supply step, minutes.
 * @param dt Length of a routing step, minutes.
 * @return Mean discharge, m^3/s.
 */
double MeanDischargeOverSupplyStep(
  const std::vector<float>& results,
  size_t local,
  size_t n_steps,
  size_t supply_step,
  double supply_resolution,
  double dt
);

/**
 * @brief Computes the sediment results of this rank's links at one level for one chunk:
 * hillslope-sourced sediment through each link's well-mixed store, and bed-sourced suspension
 * from the link's discharge. Parents owned by another rank are read from ex.arrived
 * (discharge) and ex.arrived_conc (hillslope-sourced concentration), so
 * ReceiveConcentrations must have run for this chunk.
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param ex The boundary exchange, with this chunk's arrivals.
 * @param supply This chunk's hillslope supply, kg m-2 hr-1; unused without supply.
 * @param results Discharge of this rank's links, [local * n_steps + step], m^3/s.
 * @param n_steps Routing steps in the chunk.
 * @param nodes_at_level Global indices of the links at this level.
 * @param sed Sediment results, sized by SedimentResults::resize; the entries of this level's
 *        owned links are filled, and their channel stores advanced.
 */
void ComputeSedimentAtLevel(
  const ModelSetup& setup,
  const Partition& part,
  const BoundaryExchange& ex,
  const RunoffData& supply,
  const std::vector<float>& results,
  size_t n_steps,
  const std::vector<size_t>& nodes_at_level,
  SedimentResults& sed
);

/**
 * @brief Hillslope-sourced mass delivered in this chunk by parents owned by other ranks, from
 * their received concentration and discharge, summed as the children receive it.
 * @param cfg The model configuration (supply_resolution and dt).
 * @param ex The boundary exchange, with this chunk's arrivals.
 * @param n_steps Routing steps in the chunk.
 * @param n_sed Supply steps in the chunk.
 * @return Mass, kg.
 */
double ImportedHillslopeMass(
  const ModelConfig& cfg,
  const BoundaryExchange& ex,
  size_t n_steps,
  size_t n_sed
);
