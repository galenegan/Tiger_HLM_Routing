#pragma once

#include <exception>

/**
 * @brief Stops the whole run after an exception on this rank: prints
 * "Error on rank N: <message>" to stderr and calls MPI_Abort, which ends every rank.
 * @param e The exception that ended the run.
 */
[[noreturn]] void abortRun(const std::exception& e);
