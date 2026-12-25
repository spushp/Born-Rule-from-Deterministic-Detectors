/* Portability helpers shared by all simulation programs.
 * M_PI is not part of ISO C; the OpenMP stub lets the programs build (single-threaded)
 * with compilers that lack OpenMP support, e.g. Apple clang without libomp. */
#ifndef COMPAT_H
#define COMPAT_H
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_thread_num(void) { return 0; }
#endif
#endif
