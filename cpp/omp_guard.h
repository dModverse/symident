// Exception handling for OpenMP loops.

#pragma once

#include <exception>

// Stores the first exception thrown inside an OpenMP loop and rethrows it after the loop, since an
// exception that leaves a parallel region terminates the process.
struct OmpGuard {
  std::exception_ptr ex;
  void capture() {
    #pragma omp critical(omp_guard)
    { if (!ex) ex = std::current_exception(); }
  }
  void rethrow() const { if (ex) std::rethrow_exception(ex); }
};
