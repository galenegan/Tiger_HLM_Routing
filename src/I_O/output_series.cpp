#include "output_series.hpp"
#include <netcdf.h>
#include <cstring>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <vector>


// Stops the run on any netCDF error, naming the file being written: an output that cannot be
// written (a missing directory, a full disk) is a failed run. Every writer below has its output
// path in a variable named `filename`.
#define NC_CHECK(call) \
do { \
    int status = (call); \
    if (status != NC_NOERR) { \
        throw std::runtime_error("NetCDF error writing " + filename + ": " + nc_strerror(status) + \
                                 " (" __FILE__ ":" + std::to_string(__LINE__) + ")"); \
    } \
} while (0)


/**
 * @brief Read a save list from a file and return the first stream ID.
 */
SaveInfo readSaveList(const std::string& filename) {
    SaveInfo save_info;
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open: " + filename);
    }

    std::string line;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            int id = std::stoi(line);
            save_info.stream_ids.insert(id);
        }
    }
    return save_info;
}

/**
 * @brief Make the time string in the netcdf file cf compliant.
 * Convert YYYY-MM-DD_HH_MM_SS -> YYYY-MM-DD HH:MM:SS (CF-compliant)
 */
static std::string make_cf_time_string(const std::string& t) {
    // Accepts "YYYY-MM-DD_HH_MM_SS" and returns "YYYY-MM-DD HH:MM:SS"
    if (t.size() != 19) {
        throw std::runtime_error("Invalid time string format: " + t);
    }
    std::string out = t;
    out[10] = ' ';
    out[13] = ':';
    out[16] = ':';
    return out;
}

/**
 * @brief Write a streamflow array to a NetCDF file with optional compression.
 */
void write_timeseries_netcdf(const std::string& filename,
                        const float* results,
                        const int* time_vals,
                        const int* linkid_vals,
                        int n_steps,
                        int n_links,
                        const std::string calendar_str,
                        const std::string time_string,
                        int compression_level,
                        const char* long_name,
                        const char* units,
                        const char* var_name) {

    int ncid, sys_dimid, time_dimid;
    int sys_varid, time_varid, results_varid;

    // Create file
    NC_CHECK(nc_create(filename.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid));

    // Define dimensions
    NC_CHECK(nc_def_dim(ncid, "LinkID", n_links, &sys_dimid));
    NC_CHECK(nc_def_dim(ncid, "time", n_steps, &time_dimid));

    // Define coordinate variables
    NC_CHECK(nc_def_var(ncid, "LinkID", NC_INT, 1, &sys_dimid, &sys_varid));
    NC_CHECK(nc_def_var(ncid, "time", NC_INT, 1, &time_dimid, &time_varid));

    // Define main data variable
    int dims[2] = {time_dimid,sys_dimid};
    NC_CHECK(nc_def_var(ncid, var_name, NC_FLOAT, 2, dims, &results_varid));

    // Set compression if requested
    if (compression_level > 0) {
        NC_CHECK(nc_def_var_deflate(ncid, results_varid, 1, 1, compression_level));
    }

    // Add attributes
    NC_CHECK(nc_put_att_text(ncid, sys_varid, "long_name", 36, "ID associated with each stream link"));
    NC_CHECK(nc_put_att_text(ncid, time_varid, "long_name", 5, "Time"));
    std::string cf_time = make_cf_time_string(time_string);
    std::string time_units = "minutes since " + cf_time;
    NC_CHECK(nc_put_att_text(ncid, time_varid, "units", time_units.size(), time_units.c_str()));
    NC_CHECK(nc_put_att_text(ncid, time_varid, "calendar", strlen(calendar_str.c_str()), calendar_str.c_str()));
    NC_CHECK(nc_put_att_text(ncid, results_varid, "long_name", strlen(long_name), long_name));
    NC_CHECK(nc_put_att_text(ncid, results_varid, "units", strlen(units), units));


    // End define mode
    NC_CHECK(nc_enddef(ncid));

    // Write coordinate variables
    NC_CHECK(nc_put_var_int(ncid, sys_varid, linkid_vals));
    NC_CHECK(nc_put_var_int(ncid, time_varid, time_vals));

    // Write main data
    NC_CHECK(nc_put_var_float(ncid, results_varid, results));

    // Close file
    NC_CHECK(nc_close(ncid));
}


/**
 * @brief Write several time series that share links and times to one NetCDF file
 * (parameters documented in output_series.hpp).
 */
void write_multivar_timeseries_netcdf(const std::string& filename,
                                      const std::vector<SeriesVariable>& variables,
                                      const int* time_vals,
                                      const int* linkid_vals,
                                      int n_steps,
                                      int n_links,
                                      const std::string& calendar_str,
                                      const std::string& time_string,
                                      int compression_level) {

    int ncid = 0, sys_dimid = 0, time_dimid = 0;
    int sys_varid = 0, time_varid = 0;
    // Attribute lengths include the terminating null, as in write_timeseries_netcdf
    static const char LINK_LONG_NAME[] = "ID associated with each stream link";
    static const char TIME_LONG_NAME[] = "Time";

    NC_CHECK(nc_create(filename.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid));

    NC_CHECK(nc_def_dim(ncid, "LinkID", n_links, &sys_dimid));
    NC_CHECK(nc_def_dim(ncid, "time", n_steps, &time_dimid));

    NC_CHECK(nc_def_var(ncid, "LinkID", NC_INT, 1, &sys_dimid, &sys_varid));
    NC_CHECK(nc_def_var(ncid, "time", NC_INT, 1, &time_dimid, &time_varid));
    NC_CHECK(nc_put_att_text(ncid, sys_varid, "long_name", sizeof(LINK_LONG_NAME), LINK_LONG_NAME));
    NC_CHECK(nc_put_att_text(ncid, time_varid, "long_name", sizeof(TIME_LONG_NAME), TIME_LONG_NAME));
    const std::string time_units = "minutes since " + make_cf_time_string(time_string);
    NC_CHECK(nc_put_att_text(ncid, time_varid, "units", time_units.size(), time_units.c_str()));
    NC_CHECK(nc_put_att_text(ncid, time_varid, "calendar", calendar_str.size(), calendar_str.c_str()));

    const int dims[2] = {time_dimid, sys_dimid};
    std::vector<int> varids(variables.size());
    for (size_t k = 0; k < variables.size(); ++k) {
        const SeriesVariable& v = variables[k];
        NC_CHECK(nc_def_var(ncid, v.name, NC_FLOAT, 2, dims, &varids[k]));
        if (compression_level > 0) {
            NC_CHECK(nc_def_var_deflate(ncid, varids[k], 1, 1, compression_level));
        }
        NC_CHECK(nc_put_att_text(ncid, varids[k], "long_name", strlen(v.long_name), v.long_name));
        NC_CHECK(nc_put_att_text(ncid, varids[k], "units", strlen(v.units), v.units));
    }

    NC_CHECK(nc_enddef(ncid));

    NC_CHECK(nc_put_var_int(ncid, sys_varid, linkid_vals));
    NC_CHECK(nc_put_var_int(ncid, time_varid, time_vals));
    for (size_t k = 0; k < variables.size(); ++k) {
        NC_CHECK(nc_put_var_float(ncid, varids[k], variables[k].data));
    }

    NC_CHECK(nc_close(ncid));
}


/**
 * @brief Write only the final time step of a results 2D array to a NetCDF file (no time dimension).
 * 
 */
void write_snapshot_netcdf(const std::string& filename,
                        const float* q_final,
                        const int* linkid_vals,
                        int n_links,
                        int compression_level) {

    // NetCDF identifiers
    int ncid, sys_dimid;
    int sys_varid, final_varid;

    // Create file
    NC_CHECK(nc_create(filename.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid));

    // Define dimensions

    NC_CHECK(nc_def_dim(ncid, "LinkID", n_links, &sys_dimid));

    // Define coordinate variables
    NC_CHECK(nc_def_var(ncid, "LinkID", NC_INT, 1, &sys_dimid, &sys_varid));
    NC_CHECK(nc_put_att_text(ncid, sys_varid, "long_name", 36, "ID associated with each stream link"));

    // Define main data variable
    int dims[1] = {sys_dimid};
    NC_CHECK(nc_def_var(ncid, "snapshot", NC_FLOAT, 1, dims, &final_varid));
    NC_CHECK(nc_put_att_text(ncid, final_varid, "long_name", 22, "Final discharge state"));
    NC_CHECK(nc_put_att_text(ncid, final_varid, "units", 6, "m^3/s"));

    // Set compression if requested
    if (compression_level > 0) {
        NC_CHECK(nc_def_var_deflate(ncid, final_varid, 1, 1, compression_level));
    }

    // End define mode
    NC_CHECK(nc_enddef(ncid));

    // Write coordinate variables
    NC_CHECK(nc_put_var_int(ncid, sys_varid, linkid_vals));

    // Write main data
    NC_CHECK(nc_put_var_float(ncid, final_varid, q_final));

    // Close file
    NC_CHECK(nc_close(ncid));
}
