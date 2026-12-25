// A loop on all threads, wherever it stands.
#pragma once

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>

namespace bolt {

    // Runs `each(k)` for k below n, `together` numbers after each other by one thread; the first fault by number is
    // thrown again. In no parallel region it opens one of its own. Inside one its work is tasks: whoever has
    // nothing left to do there takes them up. While the caller waits for them it runs no task but these (a tied task
    // is taken up only by a thread whose waiting ones it descends from), so a lock that the caller holds, or a buffer
    // of its thread, meets no other caller's work.
    template <class Each> void for_all(std::size_t n, std::size_t together, Each&& each) {
        const std::size_t blocks = (n + together - 1) / together;
        std::size_t faulty = n;
        std::exception_ptr fault;
        const auto run = [&](std::size_t block) {
            std::size_t k = block * together;
            try {
                for (const std::size_t end = std::min(n, k + together); k < end; ++k) {
                    each(k);
                }
            } catch (...) {
#pragma omp critical(bolt_for_all_fault)
                if (k < faulty) {
                    faulty = k;
                    fault = std::current_exception();
                }
            }
        };
        if (omp_in_parallel()) {
            // As many tasks as threads at most, each of which takes blocks as long as there are any: with a task a
            // block so many would wait at a time that gcc's library runs further loops on their callers alone.
            std::atomic<std::size_t> next{0};
            const std::size_t tasks = std::min(blocks, static_cast<std::size_t>(omp_get_num_threads()));
#pragma omp taskloop grainsize(1) default(shared)
            for (std::size_t task = 0; task < tasks; ++task) {
                for (std::size_t block = next++; block < blocks; block = next++) {
                    run(block);
                }
            }
        } else {
#pragma omp parallel for schedule(dynamic, 1)
            for (std::size_t block = 0; block < blocks; ++block) {
                run(block);
            }
        }
        if (fault) {
            std::rethrow_exception(fault);
        }
    }

}  // namespace bolt
