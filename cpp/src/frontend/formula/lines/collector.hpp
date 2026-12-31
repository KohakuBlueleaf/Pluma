// What the lines of a cell's elements add to the sums of its tables.
#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "../formula_tau.hpp"

namespace bolt::detail::tables {

    struct Triple {
        int source, destination;
        Real weight;
        Moment mom;
        int gap = -1;  // of Collector::gaps
    };

    struct SinkEntry {
        int source;
        Real weight;
        Moment mom;
        int gap = -1;
    };

    // What the weight of a gap is made of: the density of the line that found it and the elements at its two
    // ends, whose lines can find it too (-1: none); `sum`: of the densities, one over the weight.
    struct Gap {
        Real origin = 0.0;
        int from = -1, to = -1;
        Real sum = 0.0;
    };

    // What the lines of one element (an in-entry, a state with lines of its own) add to the sums, in their
    // order. The elements are taken by many threads and added up one after the other (Collector::take), so
    // that no sum depends on the threads.
    struct Booked {
        int state = 0;
        Real w = 0.0;
        bool from_entry = false;
        int gap = -1;
    };
    // Where an arrival was, for FormulaTables.
    struct Noted {
        int piece = 0, side = 1, patch = 0, left = -1;
        Vec3 point{}, travel{};
        Real length = 0.0;
    };
    struct Weighed {
        enum class Into { RAYS, LAW_X, LAW } into = Into::RAYS;
        int state = 0;
        std::uint64_t key = 0;  // of the law's pair of states
        Colour w;
        int gap = -1;
    };

    // A line of a response's law on its pair of states.
    struct LawTerm {
        int leaving = 0, arriving = 0;
        Colour w;
    };

    struct Collector {
        std::vector<Triple> triples;
        std::vector<SinkEntry> sinks;
        // The gaps of an element's lines, and the one in hand.
        std::vector<Gap> gaps;
        int gap = -1;
        // Of an element, until it is taken: its arrivals the law answers, the weights of its response's lines,
        // and the rounding allowance of each response.
        std::vector<Booked> booked;
        // Where the tables' making is noted: by gap the number of its line, by booked arrival its place.
        std::vector<long> line_of_gap;
        std::vector<Noted> noted;
        std::vector<Weighed> weighed;
        std::vector<std::pair<int, Real>> allowances;
        std::vector<Real> arrived, arrived_x, arrived_z;
        std::vector<Colour> rays_x;
        // THE TERMS ACCUMULATED, by arriving state, for the rounding bounds of the kind's own tests (nothing
        // below changes a sum): the number of additions made into the arrival weights arrived_x /
        // arrived_z (only the arrivals the law answers are added) and the sum of the magnitudes of those
        // terms, the number of terms accumulated into the sums of the lines'
        // weights (`rays_x`, `law_x` for the arrivals from an in-entry; `law` for those from inside), and the
        // largest rounding allowance of the arrival response's own passivity test.
        std::vector<long> x_den_ops, z_den_ops, x_num_terms, z_num_terms;
        std::vector<Real> x_den_mass, z_den_mass, response_allowance;
        // The material's accounts over the arrivals whose lobes all have budgets: the arrival
        // weight, the lattice's excess and shortfall against the budgets, the quadrature
        // loss, the largest sum of branches and budgets, and the first fault of the response's tests.
        std::map<int, LobeAccounts> by_lobe;
        Real unrepresented_no_patch = 0.0, unrepresented_no_square = 0.0;
        // The first rays R (arrival-weighted, a channel mean) whose leaving side holds no patch, or a patch
        // with no square for the line's direction: R does not need one, the account says how much of it has
        // none.
        Real first_rays_no_patch = 0.0, first_rays_no_square = 0.0;
        // The meetings of a state's line with its own plane that the test found (a rounding artefact:
        // excluded).
        long own_plane_hits = 0;
        Real material_weight = 0.0, material_excess = 0.0, material_shortfall = 0.0, material_loss = 0.0,
             response_top = 0.0;
        std::string response_fault;
        // The law's lines in the order they were taken, for the arrivals from inside and from an in-entry: each
        // arriving state adds up its own (matrix_of).
        std::vector<LawTerm> law, law_x;
        // The accounts of where the lines of an arrival's response go (arrival-weighted, a channel mean): from
        // inside to leaving states / lost, from an in-entry (the wide density, the rays being R) to leaving
        // states / lost.
        Real z_to_states = 0.0, z_lost = 0.0, x_to_states = 0.0, x_lost = 0.0;
        long lines = 0, probes = 0, crossings = 0, segments = 0, unplaced = 0, arrivals = 0, law_lost = 0,
             law_draws = 0;
        // The response's mass by part (the law's weights times the arrivals' weights).
        Real mass_branches = 0.0, mass_wide = 0.0, mass_narrow = 0.0;
        // The lines that end in matter or meet no face, and the weight of the lines of a
        // state's own measure that point below the plane they start on.
        long matter_ends = 0, open_ends = 0;
        Real matter_weight = 0.0, open_weight = 0.0, below_weight = 0.0;

        // The sums by arriving state, for `states` of them.
        void begin(std::size_t states) {
            for (std::vector<Real>* sum :
                 {&arrived, &arrived_x, &arrived_z, &x_den_mass, &z_den_mass, &response_allowance}) {
                sum->assign(states, 0.0);
            }
            for (std::vector<long>* count : {&x_den_ops, &z_den_ops, &x_num_terms, &z_num_terms}) {
                count->assign(states, 0);
            }
            rays_x.assign(states, Colour{});
        }
        // Adds what the elements `begin` to `end` (without it) found, each sort of sum by one thread and in the
        // elements' order.
        void take(const std::vector<Collector>& found, std::size_t begin, std::size_t end);
        // Adds the accounts of one element: single numbers, and those by lobe.
        void take_accounts(const Collector& c);
        // Weighs again what the element's lines found, where elements at its gaps' ends have other densities
        // now. (Its accounts of the material, which are read per unit of weight, stay as they were.)
        void weigh_by(const std::vector<Real>& densities);
    };

}  // namespace bolt::detail::tables
