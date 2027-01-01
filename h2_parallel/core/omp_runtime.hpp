#pragma once
// ---------------------------------------------------------------------------
// The OpenMP runtime library for the H2 code; include this, not <omp.h>.
//
// OpenMP is optional (enable_openmp).  Without it the compiler ignores the
// pragmas, so every region runs on the one calling thread, and <omp.h>'s
// functions are not linked: the calls the code makes are answered here for
// that thread.
// ---------------------------------------------------------------------------

#ifdef _OPENMP

#include <omp.h>

#else

#include <chrono>

struct omp_lock_t { bool held = false; };

inline int omp_get_max_threads() { return 1; }
inline int omp_get_num_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline int omp_in_parallel() { return 0; }
inline void omp_set_num_threads(int) {}
inline double omp_get_wtime() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
inline void omp_init_lock(omp_lock_t* lock) { lock->held = false; }
inline void omp_destroy_lock(omp_lock_t*) {}
inline void omp_set_lock(omp_lock_t* lock) { lock->held = true; }
inline void omp_unset_lock(omp_lock_t* lock) { lock->held = false; }
inline int omp_test_lock(omp_lock_t* lock) {
    if (lock->held) return 0;
    lock->held = true;
    return 1;
}

#endif
