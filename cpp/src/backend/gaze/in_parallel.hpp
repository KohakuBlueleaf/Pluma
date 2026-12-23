// A loop on all threads whose fault does not depend on them (private to backend/gaze).
#pragma once

#include <cstddef>
#include <exception>

namespace bolt::gaze {

    // Runs `each(k)` for k below n; the first fault by number is thrown again.
    template <class Each> void in_parallel(std::size_t n, Each&& each) {
        std::size_t faulty = n;
        std::exception_ptr fault;
#pragma omp parallel for schedule(dynamic)
        for (std::size_t k = 0; k < n; ++k) {
            try {
                each(k);
            } catch (...) {
#pragma omp critical(gaze_parallel_fault)
                if (k < faulty) {
                    faulty = k;
                    fault = std::current_exception();
                }
            }
        }
        if (fault) {
            std::rethrow_exception(fault);
        }
    }

}  // namespace bolt::gaze
