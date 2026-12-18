
#include "model_setup.hpp"  // Your struct and setupModel() declaration

// C++ standard libraries
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>         // For std::cout, std::endl
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// External libraries
#include "I_O/node_info.hpp"
#include "I_O/output_series.hpp"
#include "I_O/inputs.hpp"
#include "I_O/config_loader.hpp"
#include "I_O/sediment_params.hpp"
#include "models/grain_size.hpp"
#include "models/hydraulics.hpp"
#include "models/sediment_closures.hpp"
#include "utils/run_errors.hpp"
#include "utils/units.hpp"


/**
 * @brief "min / median / max" of a set of values, to 4 significant figures.
 * @param values The values; must not be empty. Taken by value because they are sorted.
 * @return The formatted string.
 */
static std::string spread(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    std::ostringstream out;
    out << std::setprecision(4) << values.front() << " / " << values[values.size() / 2] << " / "
        << values.back();
    return out.str();
}

/**
 * @brief Prints the parsed sediment config, where each link's D50 came from, and the spread over
 * the network of each per-link value and of the grain properties derived from D50.
 * @param setup The model setup, with config and sed_params loaded.
 */
static void printSedimentSummary(const ModelSetup& setup) {
    const ModelConfig& cfg = setup.config;
    std::cout << "  Sediment config:" << std::endl
              << "    wide_channel: " << cfg.wide_channel
              << ", bed_source: " << cfg.bed_source
              << ", hillslope_source: " << cfg.hillslope_source
              << ", rho_s: " << cfg.rho_s << " kg/m^3" << std::endl
              << "    params_file: " << cfg.sediment_parameters_file << std::endl
              << "    hydraulics_file: " << cfg.hydraulics_file << std::endl
              << "    supply_folder: " << cfg.supply_folder
              << " (varname '" << cfg.supply_varname
              << "', id_varname '" << cfg.supply_id_varname
              << "', resolution " << cfg.supply_resolution << " min)" << std::endl
              << "    sediment_series_filepath: " << cfg.sediment_series_filepath << std::endl;

    if (setup.sed_params.empty()) return;

    // Where D50 came from, and the spread of the estimated values
    size_t n_provided = 0, n_qbf_column = 0, n_area_law = 0;
    size_t n_sand = 0, n_slope_outside = 0, n_qbf_outside = 0, n_slope_floored = 0;
    std::vector<double> d50_est, p_sand_est;
    std::vector<double> slopes, roughness, areas, widths, d50s;
    std::vector<double> settling, d_star, shields_crit;  // links with d50_mm > 0
    for (const SedLinkParams& link : setup.sed_params) {
        slopes.push_back(link.channel_slope);
        roughness.push_back(link.channel_manning_n);
        areas.push_back(link.drain_area_km2);
        widths.push_back(link.channel_width);
        d50s.push_back(link.d50_mm);
        if (link.d50_mm > 0.0) {
            settling.push_back(sediment::settlingVelocity(link.d50_mm, cfg.rho_s));
            d_star.push_back(sediment::dStar(link.d50_mm, cfg.rho_s));
            shields_crit.push_back(sediment::criticalShields(link.d50_mm, cfg.rho_s));
        }
        if (link.slope_floored) ++n_slope_floored;
        if (link.d50_origin == D50Origin::Provided) {
            ++n_provided;
            continue;
        }
        (link.d50_origin == D50Origin::QbfColumn ? n_qbf_column : n_area_law) += 1;
        d50_est.push_back(link.d50_mm);
        p_sand_est.push_back(link.p_sand);
        if (link.p_sand > 0.5) ++n_sand;
        const double slope = std::max(link.channel_slope, hydraulics::SLOPE_MIN);
        if (slope < grain_size::SLOPE_CAL_MIN || slope > grain_size::SLOPE_CAL_MAX) ++n_slope_outside;
        if (link.q_bf_m3s < grain_size::QBF_CAL_MIN || link.q_bf_m3s > grain_size::QBF_CAL_MAX) ++n_qbf_outside;
    }
    std::cout << "  D50 source: " << n_provided << " link(s) from d50_mm, " << n_qbf_column
              << " estimated with q_bf_m3s, " << n_area_law << " estimated with Q_bf = "
              << cfg.q_bf_area_coef << " * A^" << cfg.q_bf_area_exp << std::endl;
    std::cout << "  channel_slope not finite or below " << hydraulics::SLOPE_MIN
              << ", set to that value: " << n_slope_floored << " link(s)" << std::endl;
    if (!d50_est.empty()) {
        std::cout << "  Estimated D50 (Tonina et al. 2026), min / median / max: " << spread(d50_est)
                  << " mm; sand-bed probability: " << spread(p_sand_est) << std::endl
                  << "    sand bed (P_s > 0.5): " << n_sand
                  << "; outside calibration range: slope " << n_slope_outside
                  << ", Q_bf " << n_qbf_outside << std::endl;
    }

    std::cout << "  Per-link values, min / median / max over " << setup.sed_params.size()
              << " link(s):" << std::endl
              << "    channel_slope (m/m): " << spread(slopes) << std::endl
              << "    channel_manning_n (s/m^(1/3)): " << spread(roughness) << std::endl
              << "    drain_area_km2: " << spread(areas) << std::endl
              << "    channel width (m): " << spread(widths) << std::endl
              << "    d50_mm: " << spread(d50s) << "; " << (d50s.size() - settling.size())
              << " link(s) with d50_mm 0 have no bed pathway" << std::endl;
    if (!settling.empty()) {
        std::cout << "    over the " << settling.size() << " link(s) with d50_mm > 0:" << std::endl
                  << "      settling velocity (m/s): " << spread(settling) << std::endl
                  << "      D*: " << spread(d_star) << std::endl
                  << "      critical Shields number: " << spread(shields_crit) << std::endl;
    }
}


/**
 * @brief Warns when the initial discharge makes the first fixed-step RK4 step unstable.
 *
 * Linearized about the initial value q0 with no inflow, the routing equation
 * dq/dt = c q^lambda (inflow - q), with c = 60 v0 / ((1 - lambda) L) per minute (SolveLink, RHS),
 * has d(dq/dt)/dq = -(1 + lambda) c q0^lambda. One RK4 step of length dt is stable while
 * dt (1 + lambda) c q0^lambda <= 2.785, where |1 + z + z^2/2 + z^3/6 + z^4/24| = 1 on the negative
 * real axis. Past that, short headwater links overshoot to negative discharge on the first step
 * and then stay at the 1e-8 floor for the rest of the chunk. Inflow lowers the factor, so a link
 * named here may still come through its actual first step.
 * @param setup The model setup, with config, node_map and uini loaded.
 */
static void warnUnstableFirstRK4Step(const ModelSetup& setup) {
    constexpr double RK4_STABILITY_LIMIT = 2.785;
    constexpr double Q_FLOOR = 1e-8;  // discharge floor of SolveLink, m^3/s
    const ModelConfig& cfg = setup.config;
    size_t n_rk4 = 0, n_unstable = 0;
    int worst_id = 0;
    double worst_factor = 0.0, worst_q0 = 0.0;
    double q0_stable = std::numeric_limits<double>::infinity();  // largest q0 stable on every RK4 link
    for (const auto& [index, node] : setup.node_map) {
        // Integrated with RK4, by the same test as SolveLink
        if (!cfg.usesRK4(node.level)) continue;
        ++n_rk4;
        const double L = node.params[1];
        const double lambda = node.params[2];
        const double v0 = node.params[3];
        const double rate = SECONDS_PER_MINUTE * v0 / ((1.0 - lambda) * L);  // per minute
        const double q0 = std::max(static_cast<double>(setup.uini(node.stream_id)), Q_FLOOR);
        const double factor = cfg.dt * (1.0 + lambda) * rate * std::pow(q0, lambda);
        if (lambda > 0.0) {
            q0_stable = std::min(q0_stable, std::pow(RK4_STABILITY_LIMIT / (cfg.dt * (1.0 + lambda) * rate),
                                                     1.0 / lambda));
        }
        if (factor > RK4_STABILITY_LIMIT) {
            ++n_unstable;
            if (factor > worst_factor) {
                worst_factor = factor;
                worst_id = node.stream_id;
                worst_q0 = q0;
            }
        }
    }
    if (n_unstable == 0) return;
    std::cerr << "Warning: from the initial discharge, the first RK4 step is unstable on "
              << n_unstable << " of the " << n_rk4 << " link(s) solved with fixed-step RK4 "
              << "(level <= solver.rk4_level). Their discharge can go negative and stay at the "
              << Q_FLOOR << " m^3/s floor for the first chunk." << std::endl
              << "  Worst: stream_id " << worst_id << ", initial discharge " << worst_q0
              << " m^3/s, dt * |d(dq/dt)/dq| = " << worst_factor << " (stable up to "
              << RK4_STABILITY_LIMIT << ")." << std::endl
              << "  An initial discharge at or below " << q0_stable
              << " m^3/s is stable on every RK4 link." << std::endl;
}


/**
 * @brief Sets up the model by loading configuration, node levels, initial conditions,
 * boundary conditions, runoff data, and output options.    
 */
static ModelSetup loadModelSetup(const char* config_path) {
    ModelSetup setup;

    // ----------------- SETUP --------------------------------------
    std::cout << "_________________MODEL SET UP_____________________ \n" << std::endl;

    // INPUTS --------------------------------------
    // Read user inputs from YAML file
    std::cout << "Loading user inputs from YAML file...";
    setup.config = ConfigLoader::loadConfig(config_path);
    std::cout << "completed!" << std::endl;
    std::cout << "  snapshot_per_year: " << (setup.config.snapshot_per_year ? "true" : "false") << std::endl;

    // Read node levels from CSV file
    std::cout << "Loading network parameters...";
    read_node_levels(setup.config.parameters_file, setup.node_map, setup.level_groups);
    setup.n_links = setup.node_map.size(); //number of links used for allocating results
    std::cout << "completed!" << std::endl;

    // Load sediment params from CSV file
    std::cout << "Loading sediment parameters...";
    if (setup.config.sediment_flag == 1) {
        const BankfullAreaLaw area_law{setup.config.q_bf_area_coef, setup.config.q_bf_area_exp};
        setup.sed_params = loadSedLinkParams(setup.config.sediment_parameters_file, setup.node_map,
                                             area_law);
        std::cout << "completed!" << std::endl;
        printSedimentSummary(setup);
    } else {
        std::cout << "skipped (sediment.flag 0)" << std::endl;
    }


    // Initial conditions (optional, can be set to a constant value)
    std::cout << "Loading initial conditions...";
    setup.uini = loadInitialConditions(setup.config.initial_conditions_flag,
                                     setup.config.initial_value,
                                     setup.config.initial_conditions_filename,
                                     setup.config.initial_conditions_varname,
                                     setup.config.initial_conditions_id_varname,
                                     setup.n_links);
    std::cout << "completed!" << std::endl;
    warnUnstableFirstRK4Step(setup);

    //read boundary conditions from file if they exist
    std::cout << "Loading boundary condition...";
    if(setup.config.boundary_conditions_flag == 1){
        setup.boundary_conditions = readBoundaryConditions(setup.config.boundary_conditions_filename,
                                                          setup.config.boundary_conditions_varname,
                                                          setup.config.boundary_conditions_id_varname);
    }
    std::cout << "completed!" << std::endl;

    // Check if reservoir routing is needed
    // This is a placeholder for future implementation
    std::cout << "Checking if reservoir routing is needed (placeholder)...";
    std::cout << "completed!" << std::endl;


    //Get runoff chunk info
    std::cout << "Loading runoff data chunk info...";
    setup.runoff_info = getRunoffChunkInfo(setup.config.runoff_path,
                                           setup.config.runoff_varname,
                                           setup.config.chunk_size);
    std::cout << "completed!" << std::endl;

    // Getting supply chunk info
    if (setup.config.sediment_flag == 1 && setup.config.hillslope_source == 1) {
        std::cout << "Loading supply data chunk info...";
        setup.supply_info = getRunoffChunkInfo(
            setup.config.supply_folder,
            setup.config.supply_varname,
            setup.config.chunk_size
            );

        if (setup.supply_info->nchunks != setup.runoff_info.nchunks) {
            throw std::runtime_error(
                "Supply folder " + setup.config.supply_folder + " gives " +
                std::to_string(setup.supply_info->nchunks) + " chunks but runoff folder " +
                setup.config.runoff_path + " gives " + std::to_string(setup.runoff_info.nchunks));
        }

        for (int i = 0; i < setup.supply_info->nchunks; i++) {
            if (setup.supply_info->ntime[i] != setup.runoff_info.ntime[i]) {
                throw std::runtime_error(
                    "Chunk " + std::to_string(i) + ": supply file " + setup.supply_info->filenames[i] +
                    " gives " + std::to_string(setup.supply_info->ntime[i]) +
                    " time steps but runoff file " + setup.runoff_info.filenames[i] +
                    " gives " + std::to_string(setup.runoff_info.ntime[i]));
            }
        }
        std::cout << "completed!" << std::endl;
    }


    // OUTPUT OPTIONS------------------------
    std::cout << "Setting up output options...";
    if(setup.config.output_flag == 2) setup.save_info = readSaveList(setup.config.link_list_filename); //read the save list from file
    std::cout << "completed!" << std::endl;
    std::cout << "__________________________________________________ \n" << std::endl;

    
    // Print out memory information ----------------------
    // Kills system above 1TB
    size_t input_memory = setup.n_links * setup.config.chunk_size * sizeof(float); // Memory for input runoff data
    size_t results_memory = setup.n_links * setup.config.chunk_size * setup.config.runoff_resolution * sizeof(float) / setup.config.dt; // Memory for results vector
    size_t output_memory = 0.5 * (setup.n_links * setup.config.chunk_size * setup.config.runoff_resolution * sizeof(float)) / setup.config.output_resolution; // Memory for output results
    size_t total_memory = (input_memory + results_memory + output_memory) / (1024.0 * 1024.0 * 1024.0); // Assuming 1.1x for intermediate results and overhead
    if(total_memory > 500.0){
        std::cout << "Warning: Estimated memory usage (saving level 1 and above) is high. Consider reducing chunk size or ensure saving out levels higher than 1 only. Please monitor your system's memory usage." << std::endl;
    }
    return setup;
}


/**
 * @brief Sets up the model (loadModelSetup); an error in the inputs stops every rank with
 * its message.
 * @param config_path Path to the YAML configuration file.
 * @return The model setup.
 */
ModelSetup setupModel(const char* config_path) {
    try {
        return loadModelSetup(config_path);
    } catch (const std::exception& e) {
        abortRun(e);
    }
}
