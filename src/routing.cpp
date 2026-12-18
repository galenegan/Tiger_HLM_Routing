#include "routing.hpp"

// C++ standard libraries
#include <atomic>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
#include <boost/numeric/odeint.hpp>
using namespace boost::numeric::odeint;
#include <omp.h>
#include <future>

#ifdef USE_GPU_LEVEL0
#include "models/level0_gpu.hpp"
#endif

//my functions
#include "dependency_graph.hpp"
#include "boundary_exchange.hpp"
#include "partition.hpp"
#include "model_setup.hpp"
#include "I_O/output_series.hpp"
#include "I_O/inputs.hpp"
#include "I_O/sediment_output.hpp"
#include "models/RHS.hpp"
#include "utils/time.hpp"
#include "utils/finite.hpp"
#include "utils/run_errors.hpp"
#include "utils/units.hpp"
#include "I_O/sediment_params.hpp"
#include "utils/level_timing.hpp"
#include "sediment.hpp"

//--------------------------------------------------------------------------------------------------
// Function Definitions
//--------------------------------------------------------------------------------------------------
/**
 * @brief Writes q_final, each owned link's discharge at the end of the chunk (the next
 * chunk's initial condition, set by the solver), to the snapshot file.
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param q_final Discharge of each owned link at the end of the chunk, m^3/s.
 * @param stream_ids Stream ID of each owned link, in local index order.
 * @param time_string Start time of the chunk, used in the file name.
 * @param suffix File name suffix ("_rank<N>" in a distributed run, else empty).
 * @param is_last_chunk True for the run's last chunk.
 */
static void WriteSnapshot(const ModelSetup& setup,
                          const Partition& part,
                          const std::vector<float>& q_final,
                          const std::vector<int>& stream_ids,
                          const std::string& time_string,
                          const std::string& suffix,
                          bool is_last_chunk)
{
    const size_t n_owned = part.n_owned();
    std::cout << "  Writing final time step (snapshot) to netcdf...";
    if (!setup.config.snapshot_per_year || is_last_chunk) {
    std::string snapshot_filename = setup.config.snapshot_filepath + "_" + time_string + suffix + ".nc";
    write_snapshot_netcdf(snapshot_filename, q_final.data(), stream_ids.data(), n_owned);
    std::cout << "completed!" << std::endl;

    }
}

/**
 * @brief Writes each link's largest value in the chunk, for links at or above
 * output.max_output_level.
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param results Discharge of this rank's links, [local * n_steps + step], m^3/s.
 * @param n_steps Routing steps in the chunk.
 * @param stream_ids Stream ID of each owned link, in local index order.
 * @param time_string Start time of the chunk, used in the file name.
 * @param suffix File name suffix ("_rank<N>" in a distributed run, else empty).
 */
static void WriteMaximum(const ModelSetup& setup,
                         const Partition& part,
                         const std::vector<float>& results,
                         size_t n_steps,
                         const std::vector<int>& stream_ids,
                         const std::string& time_string,
                         const std::string& suffix)
{
    const size_t n_owned = part.n_owned();
    std::cout << "  Writing maximum values to netcdf...";

    std::vector<size_t> max_keep;
    for (size_t i_link = 0; i_link < n_owned; ++i_link) {
        size_t global_idx = part.global_of[i_link];
        if (setup.node_map.at(global_idx).level >= setup.config.max_output_level) {
            max_keep.push_back(i_link);
        }
    }

    if (!max_keep.empty()) {
        std::vector<float> max_results(max_keep.size(), 0.0f);
        std::vector<int> max_stream_ids(max_keep.size());
        #pragma omp parallel for
        for (size_t j = 0; j < max_keep.size(); ++j) {
            size_t i_link = max_keep[j];
            float local_max = 0.0f;
            for (size_t t = 0; t < n_steps; ++t) {
                float val = results[i_link * n_steps + t];
                if (val > local_max) {
                    local_max = val;
                }
            }
            max_results[j] = local_max;
            max_stream_ids[j] = stream_ids[i_link];
        }
        std::string max_filename = setup.config.max_output_filepath + "_" + time_string + suffix + ".nc";
        write_snapshot_netcdf(max_filename, max_results.data(), max_stream_ids.data(), max_keep.size());
        std::cout << " completed!" << std::endl;
    } else {
        std::cout << " skipped (no links >= max_output_level on this rank)" << std::endl;
    }
}

/**
 * @brief Chooses the links written to the time series files (output.flag 1 or 2).
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param keep_indices Filled with their LOCAL indices: a rank can only write series it computed.
 * @param keep_links Filled with their stream IDs, in the same order.
 */
static void SelectSeriesLinks(const ModelSetup& setup,
                              const Partition& part,
                              std::vector<size_t>& keep_indices,
                              std::vector<int>& keep_links)
{
    if (setup.config.output_flag == 1) {
        std::cout << "Outputting subset by level >= " << setup.config.min_level << "...";
        for (const auto& [id, node] : setup.node_map) {
            if (node.level >= setup.config.min_level && part.owns(node.index)) {
                keep_indices.push_back(part.local_of[node.index]);
                keep_links.push_back(node.stream_id);
            }
        }
    }
    else if (setup.config.output_flag == 2) {
        std::cout << "Outputting subset by list...";
        for (const auto& [id, node] : setup.node_map) {
            if (node.level > 0 && setup.save_info.stream_ids.count(node.stream_id)
                && part.owns(node.index)) {
                keep_indices.push_back(part.local_of[node.index]);
                keep_links.push_back(node.stream_id);
            }
        }
    }
}

/**
 * @brief Writes the discharge of the selected links every output.resolution minutes.
 * @param setup The model setup.
 * @param results Discharge of this rank's links, [local * n_steps + step], m^3/s.
 * @param n_steps Routing steps in the chunk.
 * @param keep_indices Local indices of the links to write.
 * @param keep_links Stream IDs of the same links.
 * @param sim_times Output times, minutes from the chunk start.
 * @param time_string Start time of the chunk, used in the file name and time units.
 * @param suffix File name suffix ("_rank<N>" in a distributed run, else empty).
 */
static void WriteDischargeSeries(const ModelSetup& setup,
                                 const std::vector<float>& results,
                                 size_t n_steps,
                                 const std::vector<size_t>& keep_indices,
                                 const std::vector<int>& keep_links,
                                 const std::vector<int>& sim_times,
                                 const std::string& time_string,
                                 const std::string& suffix)
{
    size_t n_keep_links = keep_indices.size();
    // Number of steps to skip per output
    size_t output_res_steps = static_cast<size_t>(setup.config.output_resolution / setup.config.dt);
    size_t n_saved_steps = (n_steps + output_res_steps - 1) / output_res_steps;
    std::vector<float> discharge_results(n_saved_steps * n_keep_links);

    // Parallel nested loop with fixed indexing
    #pragma omp parallel for
    for (size_t i = 0; i < n_saved_steps; ++i) {
        size_t t = i * output_res_steps;
        if(t >= n_steps) t = n_steps - 1; // clamp to last step
        for (size_t j = 0; j < n_keep_links; ++j) {
            size_t link_index = keep_indices[j];
            size_t idx = i * n_keep_links + j;
            discharge_results[idx] = results[link_index * n_steps + t];
        }
    }

    std::string series_filename = setup.config.series_filepath + "_" + time_string + suffix + ".nc";
    write_timeseries_netcdf(series_filename,
                           discharge_results.data(),
                           sim_times.data(),
                           keep_links.data(),
                           n_saved_steps,
                           n_keep_links,
                           setup.config.calendar,
                           time_string);
}

/**
 * @brief Writes the output results to netCDF files.
 * This function writes the final time step as a snapshot and also writes time series data based on user-defined criteria.
 * @param setup The model setup containing configuration and node information.
 * @param part This rank's partition of the links.
 * @param results The results vector containing the integrated values for each link.
 * @param n_steps The number of time steps in the simulation.
 * @param sim_times The vector of time points corresponding to the results.
 * @param q_final The vector to store final results for each link.
 * @param time_string A string representing the current time in the simulation.
 * @param is_last_chunk True for the run's last chunk.
 * @param sed Sediment results for this chunk, on the supply grid. Unused unless sediment_flag is 1.
 */
void writeOutput(const ModelSetup& setup,
                 const Partition& part,
                 const std::vector<float>& results,
                 size_t n_steps,
                 const std::vector<int>& sim_times,
                 std::vector<float>& q_final,
                 const std::string& time_string,
                 bool is_last_chunk,
                 const SedimentResults& sed)
{
    // Every array here is in local index space: a rank writes only the links it owns.
    // A single-rank run's local order is ascending global. A distributed rank's order is grouped
    // by destination rank, so its files list links in that order; LinkID carries identity.
    const size_t n_owned = part.n_owned();

    // A distributed run writes one file per rank; a single-rank run keeps the original
    // name, so its output stays directly comparable with earlier runs.
    const std::string suffix = part.distributed()
        ? "_rank" + std::to_string(part.rank) : std::string();

    std::vector<int> stream_ids(n_owned);
    for (size_t i_link = 0; i_link < n_owned; ++i_link) {
        stream_ids[i_link] = setup.node_map.at(part.global_of[i_link]).stream_id;
    }

    WriteSnapshot(setup, part, q_final, stream_ids, time_string, suffix, is_last_chunk);
    if (setup.config.max_output == 1) {
        WriteMaximum(setup, part, results, n_steps, stream_ids, time_string, suffix);
    }

    if (setup.config.output_flag == 0) {
        std::cout << "No output requested." << std::endl;
        return;
    }
    std::cout << "  Writing time series to netcdf...";
    std::vector<size_t> keep_indices;
    std::vector<int> keep_links;
    SelectSeriesLinks(setup, part, keep_indices, keep_links);
    if (keep_indices.empty()) {
        std::cout << " skipped (no links >= min_level on this rank)" << std::endl;
        return;
    }

    WriteDischargeSeries(setup, results, n_steps, keep_indices, keep_links, sim_times, time_string, suffix);
    if (setup.config.sediment_flag == 1) {
        WriteHydraulicsSeries(setup, part, results, n_steps, keep_indices, keep_links, sim_times,
                              time_string, suffix);
        WriteSedimentSeries(setup, sed, keep_indices, keep_links, time_string, suffix);
    }

    std::cout << "completed!" << std::endl;
}

/**
 * @brief Solves the ODE for a single link and writes its slice of the results matrix.
 * Every traversal calls SolveLink.
 * Every parent of this link must already have
 * written its slice of @p results before this is entered.
 *
 * Parent inflow is accumulated in routing-table order (node.parents).
 *
 * @param setup The model setup containing configuration and node information.
 * @param runoff The runoff data for the current time chunk.
 * @param results The results vector to store the integrated values for each link.
 * @param node The link to solve.
 * @param n_steps The number of time steps in the simulation.
 * @param total_time_steps The total number of time steps processed so far.
 * @param tc The current time chunk index.
 * @param q_final The vector holding each link's final value from the previous chunk.
 */
static void SolveLink(const ModelSetup& setup,
                      const Partition& part,
                      const BoundaryExchange& ex,
                      const RunoffData& runoff,
                      std::vector<float>& results,
                      const NodeInfo& node,
                      size_t n_steps,
                      size_t total_time_steps,
                      size_t tc,
                      std::vector<float>& q_final)
{
    // results and q_final are in local index space; the link's own slice is here.
    const size_t local = part.local_of[node.index];
    // Prefine items for solver
    auto rk45_dopri_stepper = make_controlled(setup.config.atol,
                            setup.config.rtol,
                            rk45_type());
    double start_time = 0.0;                               // in minutes
    // Through the end of the chunk: results hold steps 0..n_steps-1 and the state at
    // n_steps * dt, the next chunk's start, goes to q_final
    double end_time   = n_steps * setup.config.dt;              // minutes

    const size_t level = node.level;

    // Initialize the inflow series (y_p_series) for this link. This will be used to store inflow from parent nodes or boundary conditions
    std::vector<float> y_p_series(n_steps, 0.0);
    size_t y_p_resolution = setup.config.dt; // Resolution in minutes for y_p_series: one entry per routing step

    //Check for BC
    bool has_bc = (setup.config.boundary_conditions_flag == 1) &&
                (setup.boundary_conditions.idToIndex.find(node.stream_id) != setup.boundary_conditions.idToIndex.end());
    if (has_bc) {
        size_t bc_index = setup.boundary_conditions.idToIndex.at(node.stream_id);
        size_t nTime = setup.boundary_conditions.nTime;
        // y_p_series holds one value per routing step, as for parent inflow. Boundary record k
        // covers minutes [k, k+1) * resolution from the run start; routing step n covers
        // [n, n+1) * dt from the chunk start and takes the record holding its midpoint.
        const double bc_resolution = setup.config.boundary_conditions_resolution;
        for (size_t step = 0; step < n_steps; ++step) {
            const double t_mid = total_time_steps + (step + 0.5) * setup.config.dt;  // minutes
            const size_t bc_time_index = static_cast<size_t>(t_mid / bc_resolution);
            if (bc_time_index < nTime) {
                y_p_series[step] = static_cast<double>(
                    setup.boundary_conditions.data[bc_index * nTime + bc_time_index]
                );
            }
        }
    } else if (level > 0) {
        for (size_t parent_index : node.parents) {
            // A parent on another rank contributes the series received in the boundary
            // exchange; a local one contributes its own slice of results. The two are
            // added in the same routing-table order either way, so where a parent lives
            // cannot change the sum.
            const size_t parent_local = part.local_of[parent_index];
            const float* parent_series = nullptr;
            if (parent_local != Partition::NOT_OWNED) {
                parent_series = results.data() + parent_local * n_steps;
            } else {
                auto it = ex.arrived.find(parent_index);
                if (it == ex.arrived.end()) {
                    std::cerr << "Error: link " << node.index << " needs parent "
                              << parent_index << " from rank " << part.rank_of[parent_index]
                              << ", which did not arrive in the boundary exchange."
                              << std::endl;
                    exit(EXIT_FAILURE);
                }
                parent_series = it->second;
            }
            #pragma omp simd //vectorization
            for (size_t t = 0; t < n_steps; ++t) {
                y_p_series[t] += parent_series[t];
            }
        }
    }

    // If reservoir routing is not needed, we can proceed with the ODE integration
    // This is a placeholder for future implementation
    if(setup.config.reservoir_routing_flag == 0){
        //Get initial condition for this link
        double q0;
        if(tc == 0){
            q0 = setup.uini(node.stream_id); // initial condition for this link from user
        }else{
            q0 = q_final[local]; // final step from the previous chunk, in local index space

            if (q0 <= 0.0) {
                std::cerr << "Warning: Initial discharge for link " << node.index << " is non-positive." << std::endl;
                exit(EXIT_FAILURE);
            }
        }
        //  Parameters for the ODE
        const double A_h = node.params[0]; // hillslope area in m^2
        const double lambda_1 = node.params[2];
        const double L_i = node.params[1]; // stream link length in m
        const double v_0 = node.params[3]; // reference channel velocity in m/s
        const double invtau = 60.0 * v_0 / ((1.0 - lambda_1) * L_i);

        //runoff pointer
        const size_t runoff_index = runoff.idToIndex.at(node.stream_id);
        const float* runoff_ptr = &runoff.data[runoff_index * runoff.nTime];

        //solve ODE
        // Callback function to store results
        auto callback = [&](const double& x, const double t) {
            // Observer times are multiples of dt
            const size_t step_idx = static_cast<size_t>(t / setup.config.dt + 0.5);
            const float q = static_cast<float>(std::max(x, 1e-8));
            if (step_idx < n_steps) results[local * n_steps + step_idx] = q;
            else q_final[local] = q;
        };
        RHS rhs(runoff_ptr, runoff.nTime, setup.config.runoff_resolution,
                y_p_series, y_p_resolution,
                A_h,lambda_1,invtau);

        //integrator based on level
        if(setup.config.usesRK4(level)){
            integrate_const(rk4_stepper, rhs, q0, start_time, end_time, setup.config.dt, callback);
        }else{
            integrate_const(rk45_dopri_stepper,
                            rhs,
                            q0,
                            start_time,
                            end_time,
                            setup.config.dt,                       // time step in minutes
                            callback);
        }
    }else{
        // Placeholder for reservoir routing logic
        //exit code with failure
        std::cerr << "Reservoir routing is not implemented yet. Exiting..." << std::endl;
        exit(EXIT_FAILURE);
    }
}

/**
 * @brief Integrates the ODEs for each link at a given level.
 * This function uses OpenMP to parallelize the integration process for each link.
 * Every link at a level is independent: a link's parents all sit at lower levels and
 * were solved before the barrier that closed the previous level.
 *
 * @param setup The model setup containing configuration and node information.
 * @param runoff The runoff data for the current time chunk.
 * @param results The results vector to store the integrated values for each link.
 * @param level The current level of links being processed.
 * @param nodes_at_level The vector of node indices at the current level.
 * @param n_steps The number of time steps in the simulation.
 * @param total_time_steps The total number of time steps processed so far.
 * @param tc The current time chunk index.
 * @param q_final The vector to store final results for each link.
 * @param profiler Per-level timer. Records the level's wall time and each link's solve
 *                 time when enabled; a no-op otherwise. Does not affect results.
 */
void IntegrateLinksAtLevel(const ModelSetup& setup,
                           const Partition& part,
                           const BoundaryExchange& ex,
                           const RunoffData& runoff,
                           std::vector<float>& results,
                           size_t level,
                           const std::vector<size_t>& nodes_at_level,
                           size_t n_steps,
                           size_t total_time_steps,
                           size_t tc,
                           std::vector<float>& q_final,
                           LevelProfiler& profiler)
{
    profiler.beginLevel(tc, level, nodes_at_level.size());

    // Solve ODE for each link at this level.
    // The schedule is set at runtime from profiling.omp_schedule, so static, dynamic and
    // guided can be compared without a rebuild. It defaults to static, as before.
    #pragma omp parallel for schedule(runtime)
    for (size_t i = 0; i < nodes_at_level.size(); ++i) {
        double link_start = profiler.enabled() ? omp_get_wtime() : 0.0;
        size_t link_index = nodes_at_level[i];
        if (!part.owns(link_index)) continue;  // another rank solves this one
        const NodeInfo& node = setup.node_map.at(link_index);  // Safe to access from multiple threads

        SolveLink(setup, part, ex, runoff, results, node, n_steps, total_time_steps, tc, q_final);

        if (profiler.enabled()) profiler.recordLink(omp_get_wtime() - link_start);
    }

    // Outside the loop, so this runs after the implicit barrier and the level's wall
    // time includes the wait.
    profiler.endLevel();
}

//--------------------------------------------------------------------------------------------------
// Dependency-driven traversal
//--------------------------------------------------------------------------------------------------
/**
 * @brief Solves one link, then releases its downstream link if it was the last parent.
 * This is where the dependency is enforced; there is no barrier.
 *
 * Parents may finish in any order. Exactly one of them reads back the old value 1 and
 * spawns the child, so the child is spawned once: no lost wakeup, no double spawn.
 * acq_rel also publishes this link's writes to results and acquires the other parents',
 * so the child reads complete parent series.
 *
 * @param ctx Shared context for the chunk being solved.
 * @param link_index The link to solve.
 */
static void SolveAndRelease(TaskContext ctx, size_t link_index)
{
    const NodeInfo& node = ctx.setup.node_map.at(link_index);
    SolveLink(ctx.setup, ctx.part, ctx.ex, ctx.runoff, ctx.results, node,
              ctx.n_steps, ctx.total_time_steps, ctx.tc, ctx.q_final);

    const size_t child_index = ctx.graph.child[link_index];
    if (child_index == DependencyGraph::NO_CHILD) return;  // an outlet releases nothing
    // A child on another rank is released by the boundary exchange after this chunk, not
    // by a counter here. Its rank does not count this parent in its in-degree.
    if (!ctx.part.owns(child_index)) return;

    if (ctx.pending[child_index].fetch_sub(1, std::memory_order_acq_rel) == 1) {
        // ctx is firstprivate, not shared: the task is deferred, and this frame is gone
        // long before another thread runs it. Sharing it would leave the task reading a
        // dead stack frame -- which segfaults late and at random, not here.
        #pragma omp task firstprivate(ctx, child_index) default(shared)
        SolveAndRelease(ctx, child_index);
    }
}

#ifdef USE_GPU_LEVEL0
static void ReleaseOnly(TaskContext ctx, size_t link_index)
{
    const size_t child_index = ctx.graph.child[link_index];
    if (child_index == DependencyGraph::NO_CHILD) return;
    if (!ctx.part.owns(child_index)) return;
    if (ctx.pending[child_index].fetch_sub(1, std::memory_order_acq_rel) == 1) {
        #pragma omp task firstprivate(ctx, child_index) default(shared)
        SolveAndRelease(ctx, child_index);
    }
}
#endif

/**
 * @brief Solves every link in the network by dependency rather than by level.
 * A link becomes eligible as soon as its own upstream links are done, so a finished
 * headwater branch runs downstream while other branches are still upstream.
 *
 * NOTE ON STACK: tasks run nested inside barrier waits, so stack depth grows with
 * concurrency, and Boost's integrate_const is not cheap in stack. Set OMP_STACKSIZE
 * generously. Check here first if this path crashes at width.
 *
 * @param setup The model setup containing configuration and node information.
 * @param runoff The runoff data for the current time chunk.
 * @param results The results vector to store the integrated values for each link.
 * @param graph The dependency graph, built once for the run.
 * @param pending Per-link countdown, reset here for this chunk.
 * @param n_steps The number of time steps in the simulation.
 * @param total_time_steps The total number of time steps processed so far.
 * @param tc The current time chunk index.
 * @param q_final The vector to store final results for each link.
 */
void IntegrateLinksByDependency(const ModelSetup& setup,
                                const Partition& part,
                                const BoundaryExchange& ex,
                                const RunoffData& runoff,
                                std::vector<float>& results,
                                const DependencyGraph& graph,
                                std::vector<std::atomic<int>>& pending,
                                size_t n_steps,
                                size_t total_time_steps,
                                size_t tc,
                                std::vector<float>& q_final)
{
    // Reset the countdown for this chunk. The network never changes, so this is a copy
    // of the in-degrees rather than a rebuild of the graph 
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < pending.size(); ++i) {
        pending[i].store(graph.in_degree[i], std::memory_order_relaxed);
    }

    TaskContext ctx{setup, part, ex, runoff, results, graph, pending.data(), q_final,
                    n_steps, total_time_steps, tc};

    #pragma omp parallel default(shared)
    {
        // One thread seeds the headwaters; every other thread is already at the closing
        // barrier and starts taking tasks immediately.
        #pragma omp single
        {
            for (size_t source_index : graph.sources) {
#ifdef USE_GPU_LEVEL0
                if (setup.node_map.at(source_index).level == 0) {
                    #pragma omp task firstprivate(ctx, source_index) default(shared)
                    ReleaseOnly(ctx, source_index);
                    continue;
                }
#endif
                #pragma omp task firstprivate(ctx, source_index) default(shared)
                SolveAndRelease(ctx, source_index);
            }
        }
    }
}

/**
 * @brief Processes a single chunk of runoff data.
 * This function reads runoff data from a netCDF file, sets up the time series, initializes the results matrix,
 * and integrates the ODEs for each link at different levels.
 * It also handles the output of results to netCDF files.   
 * @param setup The model setup containing configuration and node information.
 * @param tc The current time chunk index.
 * @param total_time_steps The total number of time steps processed so far.
 * @param q_final The vector to store final results for each link.  
 * @param startIndex The start index for the current chunk.
 */

/**
 * @brief Reads the next chunk's runoff on a worker thread while this one is solved.
 */
class RunoffPrefetcher {
public:
    explicit RunoffPrefetcher(bool enabled) : enabled_(enabled) {}

    /// Begin reading `tc` in the background. No-op when disabled.
    template <typename ReadFn>
    void start(int tc, ReadFn read) {
        if (!enabled_) return;
        pending_ = std::async(std::launch::async, [read, tc] { return read(tc); });
        pending_tc_ = tc;
    }

    /// The runoff for `tc`, and the seconds the solve had to wait for it.
    template <typename ReadFn>
    std::pair<RunoffData, double> take(int tc, ReadFn read) {
        const auto t0 = std::chrono::high_resolution_clock::now();
        RunoffData data = (enabled_ && pending_.valid() && pending_tc_ == tc)
                        ? pending_.get() : read(tc);
        const std::chrono::duration<double> waited =
            std::chrono::high_resolution_clock::now() - t0;
        return {std::move(data), waited.count()};
    }

    /// Block until no read is in flight, so netCDF has a single user again.
    void wait_idle() { if (pending_.valid()) pending_.wait(); }

    /// Drop any read started for a chunk that will never be processed.
    void stop() { if (pending_.valid()) pending_.get(); }

private:
    bool enabled_;
    int pending_tc_ = -1;
    std::future<RunoffData> pending_;
};

/**
 * @brief Prints the hillslope-sourced sediment mass balance of one chunk on this rank:
 * supplied + received from upstream ranks = exported at the network outlets + passed to
 * downstream ranks + change in the channel store.
 * The residual is round-off when the routing is conservative. On one rank the two
 * cross-rank terms are zero.
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param sed This chunk's sediment results, with the stores at the end of the chunk.
 * @param supplied Mass supplied by the hillslopes of this rank's links in this chunk, kg.
 * @param imported Mass delivered by parents on other ranks in this chunk, kg.
 * @param store_before Total channel store of this rank at the start of the chunk, kg.
 * @param tc Index of the chunk.
 */
static void PrintHillslopeMassBalance(const ModelSetup& setup,
                                      const Partition& part,
                                      const SedimentResults& sed,
                                      double supplied,
                                      double imported,
                                      double store_before,
                                      size_t tc)
{
    // Where each link drains: 0 nowhere (network outlet), 1 a link on this rank, 2 another rank
    std::vector<char> drains_to(setup.n_links, 0);
    for (const auto& [index, node] : setup.node_map) {
        for (size_t parent : node.parents) drains_to[parent] = part.owns(index) ? 1 : 2;
    }
    double exported = 0.0, passed = 0.0, store_after = 0.0;
    for (size_t local = 0; local < part.n_owned(); ++local) {
        store_after += sed.hillslope_store[local];
        const char dest = drains_to[part.global_of[local]];
        if (dest == 0) exported += sed.hillslope_exported[local];
        else if (dest == 2) passed += sed.hillslope_exported[local];
    }
    const double change = store_after - store_before;
    const double residual = supplied + imported - exported - passed - change;
    std::cout << "  Hillslope sediment mass balance, chunk " << tc << ": supplied " << supplied
              << " kg";
    if (part.distributed()) {
        std::cout << " + received from upstream ranks " << imported << " kg";
    }
    std::cout << " = exported at outlets " << exported << " kg";
    if (part.distributed()) {
        std::cout << " + passed to downstream ranks " << passed << " kg";
    }
    std::cout << " + change in channel store " << change << " kg; residual " << residual
              << " kg (" << (supplied != 0.0 ? residual / supplied : 0.0) << " of supplied)"
              << std::endl;
}

void ProcessChunk(const ModelSetup& setup,
                  const Partition& part,
                  BoundaryExchange& ex,
                  size_t tc,
                  size_t& total_time_steps,
                  std::vector<float>& q_final,
                  RunoffData& runoff,
                  const RunoffData& supply,
                  double supplied_mass,
                  double read_seconds,
                  RunoffPrefetcher& prefetch,
                  std::vector<float>& results,
                  const DependencyGraph& graph,
                  std::vector<std::atomic<int>>& pending,
                  LevelProfiler& profiler,
                  SedimentResults& sed)
{
    std::cout << "Processing chunk/file " << tc + 1 << " of " << setup.runoff_info.nchunks << ":" << std::endl;

    // The start index within the file is precomputed in runRouting, because the prefetch
    // needs the next chunk's offset while this one is still being solved.

    //Compute starttime for this chunk
    std::string time_string = addTimeDelta(setup.config.start_date, setup.config.calendar, total_time_steps); //time string to store the start time for this chunk
    std::cout << "  Start time for this chunk: " << time_string << std::endl;

    // ----------------- RUNOFF DATA --------------------------------------
    std::cout << "  Runoff from netcdf file: " << setup.runoff_info.filenames[tc] << std::endl;
    // With prefetching this is the WAIT for the read, not the read itself.
    std::cout << "  Total read in time: " << read_seconds << " seconds" << std::endl;

    // -------------------- TIME SERIES SETUP --------------------------------------  
    // User defined parameters for simulation time (user input)
    size_t t_final = runoff.nTime * setup.config.runoff_resolution; // minutes in a file chunk from input file
    size_t n_steps = t_final / setup.config.dt; // number of steps based on dt 
    // Times to store results for outputs
    std::vector<int> sim_times; // still in minutes for NetCDF
    size_t output_res_steps = static_cast<size_t>(setup.config.output_resolution / setup.config.dt);
    // output_resolution and dt both in minutes → steps per output
    for (size_t step = 0; step < n_steps; step += output_res_steps) {
        sim_times.push_back(static_cast<int>(step * setup.config.dt)); // store time in minutes
    }

    // Initialize the results matrix
    std::cout << "  Allocating space for results...";
    auto alloc_start = std::chrono::high_resolution_clock::now();
    size_t required_size = n_steps * part.n_owned();
    // Only resize if vector is smaller than needed
    if (results.size() < required_size) {
        results.resize(required_size);
    }
    auto alloc_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> alloc_elapsed = alloc_end - alloc_start;
    std::cout << "completed!" << std::endl;
    std::cout << "  Total allocation time: " << alloc_elapsed.count() << " seconds" << std::endl;

    //  -------------- SOLVING ODEs ----------------------------------
    std::cout << "  Starting integration for each link..."  << std::flush;
    auto solve_start = std::chrono::high_resolution_clock::now();
    // Every series this rank needs from upstream ranks, before any link is solved. The
    // call blocks, so a waiting rank sleeps rather than spinning.
    // Next chunk's length, so its receive can be posted now and arrive during this solve
    size_t next_n_steps = 0;
    if (tc + 1 < static_cast<size_t>(setup.runoff_info.nchunks)) {
        const size_t next_t_final = setup.runoff_info.ntime[tc + 1] * setup.config.runoff_resolution;
        next_n_steps = next_t_final / setup.config.dt;
    }
    const double boundary_wait = ReceiveBoundaries(ex, n_steps, tc, next_n_steps);
    WaitSends(ex, static_cast<int>(tc % 2));
    if (setup.config.traversal == "counter") {
        // Dependency-driven: a link runs as soon as its own upstream links are done.
#ifdef USE_GPU_LEVEL0
        IntegrateLevel0GPU(setup, part, runoff, results, setup.level_groups.at(0), n_steps, tc, q_final);
#endif
        IntegrateLinksByDependency(setup, part, ex, runoff, results, graph, pending, n_steps, total_time_steps, tc, q_final);
    } else {
            // Level-synchronous: loop through each level and process nodes.
            for (const auto& [level, nodes_at_level] : setup.level_groups) {
    #ifdef USE_GPU_LEVEL0
                if (level == 0) {
                    IntegrateLevel0GPU(setup, part, runoff, results, nodes_at_level, n_steps, tc, q_final);

//                     // DEBUG: CPU cross-check for first 3 level-0 links
//                     if (tc <= 1) {
//                         size_t n_check = std::min((size_t)3, nodes_at_level.size());
//                         for (size_t dbg_i = 0; dbg_i < n_check; ++dbg_i) {
//                             size_t li = nodes_at_level[dbg_i];
//                             if (!part.owns(li)) continue;
//                             const NodeInfo& nd = setup.node_map.at(li);
//                             size_t local = part.local_of[nd.index];
// 
//                             double q0_cpu;
//                             if (tc == 0) q0_cpu = setup.uini(nd.stream_id);
//                             else q0_cpu = q_final[local];
// 
//                             const double A_h = nd.params[0];
//                             const double lambda_1 = nd.params[2];
//                             const double L_i = nd.params[1];
//                             const double v_0 = nd.params[3];
//                             const double invtau_cpu = 60.0 * v_0 / ((1.0 - lambda_1) * L_i);
// 
//                             const size_t runoff_index = runoff.idToIndex.at(nd.stream_id);
//                             const float* runoff_ptr = &runoff.data[runoff_index * runoff.nTime];
// 
//                             std::vector<float> y_p_series(n_steps, 0.0f);
//                             RHS rhs(runoff_ptr, setup.config.runoff_resolution,
//                                     y_p_series, static_cast<size_t>(setup.config.dt),
//                                     A_h, lambda_1, invtau_cpu);
// 
//                             double q0_val = q0_cpu;
//                             float cpu_last = 0.0f;
//                             auto callback = [&](const double& x, const double t) {
//                                 size_t step_idx = static_cast<size_t>(t / setup.config.dt);
//                                 if (step_idx >= n_steps) step_idx = n_steps - 1;
//                                 cpu_last = std::max(static_cast<float>(x), 1e-8f);
//                             };
//                             integrate_const(rk4_stepper, rhs, q0_val,
//                                             0.0, (double)(n_steps-1)*setup.config.dt,
//                                             setup.config.dt, callback);
// 
//                             float gpu_last = results[local * n_steps + (n_steps - 1)];
//                             std::cout << "    [CROSS-CHECK tc=" << tc << "] stream_id=" << nd.stream_id
//                                       << " global=" << nd.index
//                                       << " local=" << local
//                                       << " q0=" << q0_cpu
//                                       << " cpu_last=" << cpu_last
//                                       << " gpu_last=" << gpu_last
//                                       << " diff%=" << (std::abs(gpu_last - cpu_last) / std::max(cpu_last, 1e-8f) * 100.0f)
//                                       << "\n" << std::flush;
//                         }
//                     }

                    continue;
                }
    #endif
                IntegrateLinksAtLevel(setup, part, ex, runoff, results, level, nodes_at_level, n_steps, total_time_steps, tc, q_final, profiler);
                
            }
        }
    // Hand this rank's cut-edge series to the ranks downstream of it.
    SendBoundaries(ex, results, n_steps, tc);

    // Calculating sediment results
    double store_before = 0.0;
    double imported_mass = 0.0;
    double conc_wait = 0.0;
    if (setup.config.sediment_flag == 1) {
        for (double m : sed.hillslope_store) store_before += m;

        sed.resize(part.n_owned(), SupplyStepCount(t_final, setup.config.supply_resolution));
        // Hillslope-sourced sediment passes from parent to child, so parents on other ranks
        // must have finished their own pass. The bed pathway needs only each link's own discharge.
        if (setup.supply_info) {
            conc_wait = ReceiveConcentrations(ex, sed.n_sed_steps);
            imported_mass = ImportedHillslopeMass(setup.config, ex, n_steps, sed.n_sed_steps);
        }
        for (const auto& [level, nodes_at_level] : setup.level_groups) {
            ComputeSedimentAtLevel(setup, part, ex, supply, results, n_steps, nodes_at_level, sed);
        }
        if (setup.supply_info) SendConcentrations(ex, sed.hillslope_conc, sed.n_sed_steps, tc);
    }
    std::cout << "completed!" << std::endl;
    auto solve_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> solve_elapsed = solve_end - solve_start ;
    std::cout << "  Total integration time: " << solve_elapsed.count() << " seconds" << std::endl;
    std::cout << "  Total boundary wait time: " << boundary_wait << " seconds" << std::endl;
    if (part.distributed() && setup.config.sediment_flag == 1 && setup.supply_info) {
        std::cout << "  Total concentration wait time: " << conc_wait << " seconds" << std::endl;
    }
    if (setup.config.sediment_flag == 1 && setup.supply_info) {
        PrintHillslopeMassBalance(setup, part, sed, supplied_mass, imported_mass, store_before, tc);
    }

    // Append this chunk's per-level rows now, so a job that is killed part way through a
    // multi-chunk run still leaves the levels it did finish on disk.
    profiler.writeChunk();

    // Update total time steps for the next chunk
    total_time_steps += t_final; //time in minutes for this chunk

    // -----------OUTPUT --------------------------------------------
    // netCDF is not thread safe here, so no read may be in flight when the writer
    // opens a file.
    prefetch.wait_idle();
    auto write_start = std::chrono::high_resolution_clock::now();
    bool is_last_chunk = (tc + 1 == static_cast<size_t>(setup.runoff_info.nchunks));
    writeOutput(setup, part, results, n_steps, sim_times, q_final, time_string, is_last_chunk, sed);
    auto write_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> write_elapsed = write_end - write_start;
    std::cout << "  Total write time: " << write_elapsed.count() << " seconds" << std::endl;
    
}


/**
 * @brief Start index of each chunk within its own file. Runoff and supply folders may split
 * their files differently, so each gets its own offsets.
 * @param info The folder's chunk layout.
 * @param chunk_size Time steps per chunk.
 * @return Start index of each chunk in its file.
 */
static std::vector<size_t> getChunkStart(const RunoffChunkInfo& info, size_t chunk_size) {
    std::vector<size_t> chunk_start(info.nchunks, 0);
    for (int tc = 1; tc < info.nchunks; ++tc) {
        const bool same_file = info.filenames[tc] == info.filenames[tc - 1];
        chunk_start[tc] = same_file ? chunk_start[tc - 1] + chunk_size : 0;
    }
    return chunk_start;
}


/**
 * @brief Checks one chunk of sediment supply against the runoff read for the same chunk.
 * Throws if the step counts differ or if any link owned by this rank is missing from the
 * supply file. Also calculates the mass of sediment associated with that supply file to
 * help verify that we aren't losing mass in the output.
 * @param setup The model setup.
 * @param part This rank's partition of the links.
 * @param runoff This chunk's runoff.
 * @param supply This chunk's hillslope supply, kg m-2 hr-1.
 * @param tc Index of the chunk.
 * @return Mass supplied to this rank's links in the chunk, kg.
 */
static double ValidateSupplyChunkAndCalculateMass(const ModelSetup& setup, const Partition& part,
                                const RunoffData& runoff, const RunoffData& supply, int tc) {
    const std::string& supply_file = setup.supply_info->filenames[tc];
    const double dt_hr = setup.config.supply_resolution / MINUTES_PER_HOUR;
    double mass = 0.0;

    if (supply.nTime != runoff.nTime) {
        throw std::runtime_error(
            "Chunk " + std::to_string(tc) + ": supply file " + supply_file + " gives " +
            std::to_string(supply.nTime) + " time steps but runoff file " +
            setup.runoff_info.filenames[tc] + " gives " + std::to_string(runoff.nTime));
    }

    size_t n_missing = 0;
    int first_missing = 0;
    for (size_t local = 0; local < part.n_owned(); ++local) {
        const NodeInfo& node = setup.node_map.at(part.global_of[local]);
        const int stream_id = node.stream_id;
        const auto it = supply.idToIndex.find(stream_id);
        if (it == supply.idToIndex.end()) {
            if (n_missing == 0) first_missing = stream_id;
            ++n_missing;
            continue;
        }
        const float* row = &supply.data[it->second * supply.nTime];
        double row_sum = 0.0;
        for (size_t t = 0; t < supply.nTime; ++t) {
            const double value = row[t];
            if (!isFiniteValue(value) || value < 0.0) {
                throw std::runtime_error(
                    "Chunk " + std::to_string(tc) + ": supply value " + std::to_string(value) +
                    " at stream_id " + std::to_string(stream_id) + ", step " + std::to_string(t) +
                    " of " + supply_file + "; supply must be finite and >= 0");
            }
            row_sum += value;
        }
        mass += row_sum * node.params[0] * dt_hr; // params[0] = A_h, m^2
    }
    if (n_missing > 0) {
        throw std::runtime_error(
            "Chunk " + std::to_string(tc) + ": " + std::to_string(n_missing) + " of " +
            std::to_string(part.n_owned()) + " links on rank " + std::to_string(part.rank) +
            " are missing from supply file " + supply_file + " (variable '" +
            setup.config.supply_id_varname + "'), first missing stream_id " +
            std::to_string(first_missing));
    }

    return mass;
}


//-------------------------------------------------------------------------------------------------
// MAIN FUNCTION
//-------------------------------------------------------------------------------------------------
/**
 * @brief Runs the routing process for the given model setup.
 * This function processes runoff data in time chunks, integrates the ODEs for each link,
 * and outputs the results to netCDF files.
 * @param setup The model setup containing configuration, node information, and other parameters.
 */
static void routeAllChunks(const ModelSetup& setup, int rank, int n_ranks){
    std::cout << "_________________STARTING ROUTING_________________ \n" << std::endl;
    // Which links this rank owns. Without mpi.partition_file this is one rank owning
    // everything, with local index == global index, i.e. the behaviour before
    // partitioning existed.
    Partition part = LoadPartition(setup.n_links, setup.config.mpi_partition_file,
                                   rank, n_ranks, setup.config.parameters_file);

    SedimentResults sed;
    // Channels start with no hillslope-sourced sediment; the store then carries across chunks
    sed.hillslope_store.assign(part.n_owned(), 0.0);

    std::vector<float> q_final(part.n_owned()); //final value per owned link, local indices

    std::cout << "  Traversal: " << setup.config.traversal
              << (setup.config.traversal == "counter" ? " (dependency-driven)"
                                                      : " (level-synchronous)") << std::endl;

    // Per-level timing, off unless profiling.level_timing is 1
    LevelProfiler profiler;
    if (setup.config.profile_level_timing == 1) {
        if (setup.config.traversal == "counter") {
            // The counter traversal has no levels to time
            std::cout << "  Note: profiling.level_timing does not apply to the counter "
                      << "traversal. Per-level timing is off for this run." << std::endl;
        } else {
            profiler.enable(setup.config.profile_filepath);
        }
    }

    // Built once: the network is fixed for the whole run, so only the countdown is reset
    // per chunk. Costs nothing on the level path beyond the setup pass.
    // The graph is needed by the counter traversal and by the exchange (for child[]), so
    // it is built whenever either applies.
    DependencyGraph graph;
    std::vector<std::atomic<int>> pending;
    if (setup.config.traversal == "counter" || part.distributed()) {
        graph = BuildDependencyGraph(setup, part);
    }
    if (setup.config.traversal == "counter") {
        pending = std::vector<std::atomic<int>>(setup.n_links);
    }
    if (part.distributed()) {
        GroupLocalIndicesByDestination(part, graph.child, DependencyGraph::NO_CHILD);
    }
    BoundaryExchange ex = BuildBoundaryExchange(part, graph);
    int depth = 0;
    const char* how;
    if (setup.config.mpi_lookahead_chunks < 0) {
        depth = RankGraphDepth(part, graph);
        ex.lookahead = (depth + 1) / 2;   // ceil(depth/2), matched measured optima
        how = "auto";
    } else {
        ex.lookahead = setup.config.mpi_lookahead_chunks;
        how = ex.lookahead ? "set" : "lockstep";
    }
    if (part.distributed()) {
        std::cout << "  Pipelining: lookahead_chunks = " << ex.lookahead
                  << " (" << how;
        if (depth) std::cout << ", rank-graph depth " << depth;
        std::cout << ")" << std::endl;
    }

    //reserving max size up front
    size_t max_size = static_cast<size_t>(setup.config.chunk_size * setup.config.runoff_resolution * part.n_owned() / setup.config.dt);
    // Two results buffers when most links are sent, so the next solve overlaps the send
    const size_t n_results = ex.double_buffered() ? 2 : 1;
    std::vector<std::vector<float>> results(n_results);
    for (auto& r : results) r.reserve(max_size);

    // Precomputed because the prefetch needs chunk t+1's offset while chunk t is still solving.
    std::vector<size_t> chunk_start = getChunkStart(setup.runoff_info, setup.config.chunk_size);
    std::vector<size_t> supply_start;
    if (setup.supply_info) supply_start = getChunkStart(*setup.supply_info, setup.config.chunk_size);

    // Lambdas for reading runoff and sediment supply
    auto read_chunk = [&setup, &chunk_start](int tc) {
        return readTotalRunoff(setup.runoff_info.filenames[tc],
                               setup.config.runoff_varname,
                               setup.config.runoff_id_varname,
                               chunk_start[tc],
                               setup.config.chunk_size);
    };

    auto read_supply = [&setup, &supply_start](int tc) {
        return readTotalRunoff(setup.supply_info->filenames[tc],
                                setup.config.supply_varname,
                                setup.config.supply_id_varname,
                                supply_start[tc],
                                setup.config.chunk_size
                                );
    };

    // process chunks
    size_t total_time_steps = 0; // keep tract of total simulation time
    RunoffPrefetcher prefetch(setup.config.prefetch_runoff != 0);
    for(int tc = 0; tc < setup.runoff_info.nchunks; ++tc){
        // Blocks only if the read has not finished; with prefetching on it usually has,
        // because it ran during the previous chunk's solve.
        auto [runoff, waited] = prefetch.take(tc, read_chunk);
        RunoffData supply{};
        double supplied_mass = 0.0;
        if (setup.supply_info) {
            supply = read_supply(tc);
            supplied_mass = ValidateSupplyChunkAndCalculateMass(setup, part, runoff, supply, tc);
            std::cout << "  Supplied sediment mass, chunk " << tc << ", rank " << part.rank
                      << ": " << supplied_mass << " kg" << std::endl;
        }
        // Start the next read now, so it overlaps this chunk's integration.
        if (tc + 1 < setup.runoff_info.nchunks) prefetch.start(tc + 1, read_chunk);
        ProcessChunk(setup, part, ex, tc, total_time_steps, q_final, runoff, supply, supplied_mass,
                     waited, prefetch, results[tc % n_results], graph, pending, profiler, sed);
    }
    prefetch.stop();
    FinishBoundaries(ex);   // no message may still be in flight at MPI_Finalize
    std::cout << "__________________________________________________ \n" << std::endl;

    profiler.printSummary();
}


/**
 * @brief Runs the routing (routeAllChunks); an error on any rank stops every rank with its
 * message.
 * @param setup The model setup containing configuration, node information, and other parameters.
 * @param rank This process's MPI rank.
 * @param n_ranks Number of MPI ranks.
 */
void runRouting(const ModelSetup& setup, int rank, int n_ranks){
    try {
        routeAllChunks(setup, rank, n_ranks);
    } catch (const std::exception& e) {
        abortRun(e);
    }
}
// End of file: Tiger_HLM_Routing/src/routing.cpp
