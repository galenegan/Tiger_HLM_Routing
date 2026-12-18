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
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param results Discharge of this rank's links, [local * n_steps + step], m^3/s.
 * @param n_steps Routing steps in the chunk.
 * @param keep_indices Local indices of the links to write.
 * @param keep_links Stream IDs of the same links.
 * @param sim_times Output times, minutes from the chunk start.
 * @param time_string Start time of the chunk, used in the file name and time units.
 * @param suffix File name suffix ("_rank<N>" in a distributed run, else empty).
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
 * @param setup The model setup.
 * @param sed This chunk's sediment results.
 * @param keep_indices Local indices of the links to write.
 * @param keep_links Stream IDs of the same links.
 * @param time_string Start time of the chunk, used in the file name and time units.
 * @param suffix File name suffix ("_rank<N>" in a distributed run, else empty).
 */
void WriteSedimentSeries(const ModelSetup& setup,
                         const SedimentResults& sed,
                         const std::vector<size_t>& keep_indices,
                         const std::vector<int>& keep_links,
                         const std::string& time_string,
                         const std::string& suffix);
