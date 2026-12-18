#include "sediment_output.hpp"

#include <algorithm>

#include "output_series.hpp"
#include "../models/hydraulics.hpp"

void WriteHydraulicsSeries(const ModelSetup& setup,
                           const Partition& part,
                           const std::vector<float>& results,
                           size_t n_steps,
                           const std::vector<size_t>& keep_indices,
                           const std::vector<int>& keep_links,
                           const std::vector<int>& sim_times,
                           const std::string& time_string,
                           const std::string& suffix)
{
    const ModelConfig& cfg = setup.config;
    const size_t n_saved_steps = sim_times.size();
    const size_t n_keep_links = keep_indices.size();
    const size_t output_res_steps = static_cast<size_t>(cfg.output_resolution / cfg.dt);

    const size_t n_values = n_saved_steps * n_keep_links;
    std::vector<float> depth(n_values), velocity(n_values), ustar(n_values), shields(n_values),
        froude(n_values);

    #pragma omp parallel for
    for (size_t i = 0; i < n_saved_steps; ++i) {
        const size_t t = std::min(i * output_res_steps, n_steps - 1);
        for (size_t j = 0; j < n_keep_links; ++j) {
            const size_t local = keep_indices[j];
            // sed_params is indexed by global node index
            const SedLinkParams& link_params = setup.sed_params[part.global_of[local]];
            const hydraulics::HydraulicState hydraulic_state = hydraulics::computeHydraulics(
                results[local * n_steps + t], link_params.channel(), cfg.rho_s, cfg.wide_channel);
            const size_t idx = i * n_keep_links + j;
            depth[idx] = hydraulic_state.depth;
            velocity[idx] = hydraulic_state.velocity;
            ustar[idx] = hydraulic_state.ustar;
            shields[idx] = hydraulic_state.shields;
            froude[idx] = hydraulic_state.froude;
        }
    }

    const std::vector<SeriesVariable> variables = {
        {"depth",    "Flow depth",         "m",   depth.data()},
        {"velocity", "Mean flow velocity", "m/s", velocity.data()},
        {"ustar",    "Shear velocity",     "m/s", ustar.data()},
        {"shields",  "Shields number",     "1",   shields.data()},
        {"froude",   "Froude number",      "1",   froude.data()},
    };
    write_multivar_timeseries_netcdf(cfg.hydraulics_file + "_" + time_string + suffix + ".nc",
                                     variables, sim_times.data(), keep_links.data(),
                                     n_saved_steps, n_keep_links, cfg.calendar, time_string);
}

void WriteSedimentSeries(const ModelSetup& setup,
                         const SedimentResults& sed,
                         const std::vector<size_t>& keep_indices,
                         const std::vector<int>& keep_links,
                         const std::string& time_string,
                         const std::string& suffix)
{
    const ModelConfig& cfg = setup.config;
    const size_t n_sed = sed.n_sed_steps;
    const size_t n_keep_links = keep_indices.size();

    const size_t n_values = n_sed * n_keep_links;
    std::vector<float> flux_out(n_values), hillslope_flux_out(n_values), rouse_out(n_values),
        conc_out(n_values);
    std::vector<int> sed_times(n_sed);

    for (size_t s = 0; s < n_sed; ++s) {
        sed_times[s] = static_cast<int>(s * cfg.supply_resolution);
        for (size_t j = 0; j < n_keep_links; ++j) {
            const size_t src = keep_indices[j] * n_sed + s;
            const size_t idx = s * n_keep_links + j;
            flux_out[idx] = sed.total_flux[src];
            hillslope_flux_out[idx] = sed.hillslope_flux[src];
            rouse_out[idx] = sed.rouse[src];
            conc_out[idx] = sed.conc[src];
        }
    }

    const std::vector<SeriesVariable> variables = {
        {"total_flux",     "Total suspended sediment flux",             "kg/s",   flux_out.data()},
        {"hillslope_flux", "Hillslope-sourced suspended sediment flux", "kg/s",   hillslope_flux_out.data()},
        {"rouse",          "Rouse number",                              "1",      rouse_out.data()},
        {"conc",           "Total suspended sediment concentration",    "kg/m^3", conc_out.data()},
    };
    write_multivar_timeseries_netcdf(cfg.sediment_series_filepath + "_" + time_string + suffix + ".nc",
                                     variables, sed_times.data(), keep_links.data(),
                                     n_sed, n_keep_links, cfg.calendar, time_string);
}
