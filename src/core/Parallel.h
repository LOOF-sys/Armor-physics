#pragma once
#include <algorithm>
#include <omp.h>

namespace ap {

inline int maxThreads() { return omp_get_max_threads(); }

// Calls f(begin, end, threadIndex) over [0, n) in dynamically scheduled chunks.
template <class F>
inline void parallelChunks(int n, int chunk, F&& f) {
    if (n <= 0) return;
    const int nChunks = (n + chunk - 1) / chunk;
    if (nChunks == 1) { f(0, n, 0); return; }
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nChunks; ++c) {
        const int b = c * chunk;
        const int e = std::min(n, b + chunk);
        f(b, e, omp_get_thread_num());
    }
}

} // namespace ap
