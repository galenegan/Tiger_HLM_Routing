#pragma once

#include <cstddef>
#include <utility>
#include <vector>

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

    void resize(size_t n_owned, size_t n_steps_sed);
};

// Supply steps covering a chunk of chunk_minutes. The last one is partial when
// supply_resolution does not divide the chunk, which happens only with the hillslope
// pathway off: with it on, supply_resolution equals runoff.resolution.
size_t SupplyStepCount(size_t chunk_minutes, int supply_resolution);

// Routing steps [first, end) that make up supply step s, i.e. the steps in
// [s * supply_resolution, (s + 1) * supply_resolution) minutes. At least one step.
std::pair<size_t, size_t> SupplyStepRange(
  size_t s,
  size_t n_steps,
  double supply_resolution,
  double dt
);

// Mean discharge (m^3/s) of one link over supply step s (the routing steps of SupplyStepRange).
// Supply is a rate over that interval, so discharge is averaged over the same interval.
double MeanDischargeOverSupplyStep(
  const std::vector<float>& results,
  size_t local,
  size_t n_steps,
  size_t s,
  double supply_resolution,
  double dt
);

void ComputeSedimentAtLevel(
  const ModelSetup& setup,
  const Partition& part,
  const RunoffData& supply,
  const std::vector<float>& results,
  size_t n_steps,
  const std::vector<size_t>& nodes_at_level,
  SedimentResults& sed
);
