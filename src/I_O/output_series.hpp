#pragma once

#include <netcdf.h>
#include <string>
#include <iostream>
#include <unordered_set>
#include <vector>


/**
 * @brief Read a save list from a file and return the stream IDs.
 */

 struct SaveInfo{
    std::unordered_set<int> stream_ids;
 };

 SaveInfo readSaveList(const std::string& filename);



/**
 * @brief Write a streamflow array to a NetCDF file with optional compression.
 * 
 * @param filename The name of the output NetCDF file.
 * @param results Pointer to the 2D array of results (time steps x links).
 * @param time_vals Pointer to the 1D array of time values.
 * @param linkid_vals Pointer to the 1D array of link IDs.
 * @param n_steps Number of time steps in the results array.
 * @param n_links Number of links in the results array.
 * @param compression_level Compression level for the NetCDF file (0 for no compression).
 * @param long_name long_name attribute of the results variable.
 * @param units units attribute of the results variable.
 * @param var_name Name of the results variable.
 */
void write_timeseries_netcdf(const std::string& filename,
                        const float* results,
                        const int* time_vals,
                        const int* linkid_vals,
                        int n_steps,
                        int n_links,
                        const std::string calendar_str,
                        const std::string time_string,
                        int compression_level = 0,
                        const char* long_name = "Discharge",
                        const char* units = "m^3/s",
                        const char* var_name = "outputs");

// One variable of a multi-variable time series file
struct SeriesVariable {
    const char* name = nullptr;       // NetCDF variable name
    const char* long_name = nullptr;
    const char* units = nullptr;
    const float* data = nullptr;      // n_steps x n_links, time-major like write_timeseries_netcdf
};

/**
 * @brief Write several time series on the same links and times to one NetCDF file, one
 * variable each, with the LinkID and time coordinates written once.
 *
 * @param filename The name of the output NetCDF file.
 * @param variables The variables to write, each n_steps x n_links, time-major.
 * @param time_vals Pointer to the 1D array of time values, minutes from time_string.
 * @param linkid_vals Pointer to the 1D array of link IDs.
 * @param n_steps Number of time steps.
 * @param n_links Number of links.
 * @param calendar_str Calendar attribute of the time variable.
 * @param time_string Start time of the series, "YYYY-MM-DD_HH_MM_SS".
 * @param compression_level Compression level for the NetCDF file (0 for no compression).
 */
void write_multivar_timeseries_netcdf(const std::string& filename,
                                      const std::vector<SeriesVariable>& variables,
                                      const int* time_vals,
                                      const int* linkid_vals,
                                      int n_steps,
                                      int n_links,
                                      const std::string& calendar_str,
                                      const std::string& time_string,
                                      int compression_level = 0);

/**
 * @brief Write only the final time step of a results 2D array to a NetCDF file (no time dimension).
 * 
 * @param filename The name of the output NetCDF file.
 * @param q_final Pointer to the 1D array of final discharge values.
 * @param linkid_vals Pointer to the 1D array of link IDs.
 * @param n_links Number of links in the results array.
 * @param compression_level Compression level for the NetCDF file (0 for no compression).       
 * */
void write_snapshot_netcdf(const std::string& filename,
                        const float* q_final,
                        const int* linkid_vals,         
                        int n_links,
                        int compression_level = 0);