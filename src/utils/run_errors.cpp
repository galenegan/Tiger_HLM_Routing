#include "run_errors.hpp"

#include <cstdlib>
#include <iostream>

#include <mpi.h>

void abortRun(const std::exception& e) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::cerr << "Error on rank " << rank << ": " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    std::exit(EXIT_FAILURE);  // not reached; MPI_Abort is not declared [[noreturn]]
}
