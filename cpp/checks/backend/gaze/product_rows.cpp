// Callback::row against Callback::run: every element of every product a cell says, on keyed numbers in
// the cell's in-entries, its private unknowns and what lines laid there, is the row's sum over them.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "bolt/backend/assembly/assemble.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/frontend/handmade/arrangements.hpp"
#include "bolt/frontend/triangles/scene_unified.hpp"
#include "bolt/scene/named_scenes.hpp"

namespace {
    using namespace bolt;

    using Vectors = std::vector<std::vector<Colour>>;

    std::uint64_t drawn = 0;
    std::vector<Colour> numbers(int n) {
        std::vector<Colour> v(static_cast<std::size_t>(n));
        for (Colour& c : v) {
            c = {keyed_uniform(1, drawn, 0, 0), keyed_uniform(1, drawn, 1, 0), keyed_uniform(1, drawn, 2, 0)};
            ++drawn;
        }
        return v;
    }

    std::vector<std::span<const Colour>> spans(const Vectors& v) {
        return {v.begin(), v.end()};
    }

    // The sum of a row's items over the vectors it names.
    class Sum : public Receiver {
    public:
        Sum(const std::vector<Colour>& in, const Vectors& sets, const Vectors& incident, const Vectors& laid)
            : in_(in), sets_(sets), incident_(incident), laid_(laid) {}
        void add(const Unknown& u, Colour w) override {
            const auto k = static_cast<std::size_t>(u.index);
            value = value + w * (u.set.kind == SetKind::IN ? in_.at(k) : sets_.at(set(u)).at(k));
        }
        void add_incident(const Unknown& u, Colour w) override {
            const auto k = static_cast<std::size_t>(u.index);
            value = value + w * (after_response ? laid_ : incident_).at(set(u)).at(k);
        }
        Colour value{};
        // Whether the product reads what was laid after the response (a side of squares states no incident light).
        bool after_response = false;

    private:
        static std::size_t set(const Unknown& u) { return static_cast<std::size_t>(u.set.index); }
        const std::vector<Colour>& in_;
        const Vectors &sets_, &incident_, &laid_;
    };

    struct Tally {
        long elements = 0, not_zero = 0;
        Real error = 0;
    };

    void compare(const UnifiedCell& cell, int in_count, std::map<std::string, Tally>* tallies) {
        const std::vector<Colour> in = numbers(in_count);
        Vectors sets, incident, laid, none;
        for (const PrivateSet& s : cell.field.sets) {
            sets.push_back(numbers(s.count));
            incident.push_back(numbers(s.count));
            laid.push_back(numbers(s.count));
            none.emplace_back(static_cast<std::size_t>(s.count));
        }
        for (const auto& [name, item] : cell.callbacks.items) {
            if (!item.row) {
                continue;
            }
            std::map<std::string, std::vector<Colour>> products;
            CellVectors v;
            v.in_field = in;
            v.private_solutions = spans(sets);
            v.right_hand_sides = spans(laid);
            v.incident = spans(incident);
            v.relation_landed = v.relation_incident = spans(none);
            v.products = &products;
            item.run(v);
            for (std::size_t p = 0; p < item.products.size(); ++p) {
                const std::vector<Colour>& made = products.at(item.products[p]);
                for (std::size_t k = 0; k < made.size(); ++k) {
                    Sum row(in, sets, incident, laid);
                    row.after_response = item.products[p] == "leaving_landed";
                    if (!item.row(static_cast<int>(p), static_cast<int>(k), {1, 1, 1}, row)) {
                        break;
                    }
                    Tally& t = (*tallies)[item.products[p]];
                    ++t.elements;
                    const Colour d = row.value - made[k];
                    const Real size = std::max({std::abs(made[k].x), std::abs(made[k].y), std::abs(made[k].z)});
                    t.not_zero += size > 0 ? 1 : 0;
                    t.error = std::max(t.error, std::max({std::abs(d.x), std::abs(d.y), std::abs(d.z)}) /
                                                    (size > 0 ? size : Real(1)));
                }
            }
        }
    }

    bool print(const char* scene, const std::map<std::string, Tally>& tallies) {
        bool ok = !tallies.empty();
        for (const auto& [name, t] : tallies) {
            const bool good = t.error <= numerics().check_read_exact;
            std::printf("%s, %s: %ld elements, %ld not zero, largest relative difference %.3g%s\n", scene, name.c_str(),
                        t.elements, t.not_zero, double(t.error), good ? "" : "  FAILS");
            ok = ok && good;
        }
        return ok;
    }

}  // namespace

int main() {
    bool ok = true;
    for (const char* name : {"mirror_patch", "glossy_gold", "cell_medium"}) {
        const auto scene = std::make_shared<const Scene>(load_scene(name, 16, 16));
        UnifiedScene u = unified_scene(scene, 4, 4);
        const AssembledScene entries = assemble(u.cells, 4, 4, 1);
        std::map<std::string, Tally> tallies;
        for (std::size_t c = 0; c < u.cells.size(); ++c) {
            UnifiedCell& cell = u.cells[c];
            if (cell.geometry.has_region() && cell.callbacks.express) {
                cell.field = cell.callbacks.express(entries.cell_entries[c]);
                compare(cell, entries.cell_entries[c].in_count(), &tallies);
            }
        }
        ok = print(name, tallies) && ok;
    }
    ArrangementCounts counts;
    counts.n = counts.K = 4;
    counts.passage = {3, 6, 4, 11};
    Arrangement room = make_arrangement("room_product", 16, 16, counts);
    std::map<std::string, Tally> tallies;
    for (const HandmadeCell& h : room.cells) {
        compare(h.cell, h.entries.in_count(), &tallies);
    }
    ok = print("room_product", tallies) && ok;
    return ok ? 0 : 1;
}
