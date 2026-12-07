#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "../model_setup.hpp"
#include "../partition.hpp"
#include "../sediment.hpp"

// Writers for the sediment.flag 1 outputs. Each writes one file per chunk (and per rank in a
// distributed run) holding every variable of its group, for the links the discharge series
// file holds: keep_indices are their local indices into `results`, keep_links their stream IDs.

/**
 * @brief Writes {sediment.hydraulics_file}_{time}{suffix}.nc: depth, velocity, shear velocity,
 * Shields and Froude numbers from the instantaneous discharge at the discharge output times.
 */
void WriteHydraulicsSeries(const ModelSetup& setup,
                           const Partition& part,
                           const std::vector<float>& results,
                           size_t n_steps,
                           const std::vector<size_t>& keep_indices,
                           const std::vector<int>& keep_links,
                           const std::vector<int>& sim_times,
                           const std::string& time_string,
                           const std::string& suffix);

/**
 * @brief Writes {sediment.sediment_series_filepath}_{time}{suffix}.nc: total and
 * hillslope-sourced flux, Rouse number and total concentration, on the supply grid.
 */
void WriteSedimentSeries(const ModelSetup& setup,
                         const SedimentResults& sed,
                         const std::vector<size_t>& keep_indices,
                         const std::vector<int>& keep_links,
                         const std::string& time_string,
                         const std::string& suffix);
