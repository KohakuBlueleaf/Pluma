#include "world_turned.hpp"

#include <algorithm>
#include <exception>
#include <map>
#include <optional>

#include "bolt/backend/carry/goes_on.hpp"
#include "bolt/backend/carry/walk.hpp"
#include "bolt/core/for_all.hpp"
#include "bolt/core/keyed.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "../../sources/points/piece_points.hpp"

namespace bolt::gaze {

    namespace {

        // What a number decides (with the key of its line).
        enum Purpose : std::uint64_t {
            PURPOSE_POINT_U = 1,
            PURPOSE_POINT_V,
            PURPOSE_SQUARE_U,
            PURPOSE_SQUARE_V,
            PURPOSE_LATTICE_PICK,
            PURPOSE_LINE  // + 2 i, + 2 i + 1
        };
        constexpr std::uint64_t TURNED_STREAM = 0x7475726e65645f31ULL;
        constexpr std::uint64_t KEY_STEP = 0x51ed2701f3a5c2b7ULL;
        constexpr std::uint64_t KEY_LINE = 0x2545f4914f6cdd1dULL;
        constexpr std::uint64_t KEY_ENTRY = 0x9e3779b97f4a7c15ULL;

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        // A sum by private set and unknown, or by out-entry (set -1).
        using Laid = std::map<std::pair<int, int>, Colour>;

        class Rows : public Receiver {
        public:
            Rows(Laid* row, Laid* incident, Real gain) : row_(row), incident_(incident), gain_(gain) {}
            void add(const Unknown& u, Colour w) override { put(row_, u, w); }
            void add_incident(const Unknown& u, Colour w) override { put(incident_, u, w); }

        private:
            void put(Laid* to, const Unknown& u, Colour w) const {
                if (to != nullptr) {
                    Colour& sum = (*to)[{u.set.kind == SetKind::PRIVATE ? u.set.index : -1, u.index}];
                    sum = sum + gain_ * w;
                }
            }
            Laid *row_, *incident_;
            Real gain_;
        };

        struct Entry {
            Laid row, incident;
            // The weight that left the first events along ray lines; the largest channel of each line's
            // there, and where such a line left the cell, summed.
            Colour turned{};
            Real started = 0, left = 0;
            long lines = 0, segments = 0;
        };

        struct Walker {
            const RayPart& rays;
            const int max_events;
            const Real branch_target;

            struct Packet {
                Line line;
                Real gain = 1;
                int events = 0;
                bool lattice_met = false;
            };

            // The branches of an event thinned with the total kept: what a line that is dropped carried goes to the
            // strongest, and what one that stays gains is taken from it. So every draw leaves what the event left, not
            // only their mean, and what leaves the cell is never more than what was turned.
            void thin(std::vector<Packet>* branches, Real scale) const {
                const auto weight = [](const Packet& p) { return largest(p.line.weight); };
                const auto strongest =
                    std::max_element(branches->begin(), branches->end(), [&](const Packet& a, const Packet& b) {
                        return weight(a) * a.gain < weight(b) * b.gain;
                    });
                for (auto one = branches->begin(); one != branches->end(); ++one) {
                    if (one == strongest || !(weight(*one) > 0)) {
                        continue;
                    }
                    const Real carries = weight(*one) * one->gain, theirs = weight(*strongest) * strongest->gain;
                    // (Never so rare that the strongest could not give what this one gains.)
                    const Real kept = std::max(
                        branch_survival(weight(*one) / scale, one->gain, branch_target, numerics().walk_cut_weight),
                        carries / (carries + theirs));
                    if (!(kept < 1)) {
                        continue;
                    }
                    const bool stays = keyed_uniform(one->line.key, 0, 0, BRANCH_DRAW) < kept;
                    const Real now = stays ? carries / kept : Real(0);
                    one->gain = now / weight(*one);
                    strongest->gain = (carries + theirs - now) / weight(*strongest);
                }
            }

            // The ray line `index` of the event `a` of the packet.
            Packet child(const Packet& p, const Answer& a, int index, bool of_lattice) const {
                const std::uint64_t purpose = PURPOSE_LINE + 2 * static_cast<std::uint64_t>(index);
                const LineDraw d =
                    rays.line(a.handle, index,
                              {keyed_uniform(p.line.key, 0, 0, purpose), keyed_uniform(p.line.key, 0, 0, purpose + 1)});
                Packet out;
                out.line.start = Line::Start::LEAVE;
                out.line.carries = Line::Carries::LIGHT;
                out.line.handle = a.handle;
                out.line.origin = d.origin;
                out.line.direction = d.direction;
                out.line.weight = p.line.weight * d.weight;
                out.line.key = mix64(p.line.key ^ (KEY_LINE * static_cast<std::uint64_t>(index + 1)));
                out.gain = p.gain;
                out.events = p.events + 1;
                out.lattice_met = p.lattice_met || of_lattice;
                return out;
            }

            // One line for the lattices of an event: drawn by what each carries, with what they carry together. (Drawn
            // evenly and times their count, as other walks do, a line can carry more than arrived.)
            Packet one_for_all(std::vector<Packet> lattice, Real u) const {
                Real all = 0;
                for (const Packet& l : lattice) {
                    all += largest(l.line.weight);
                }
                std::size_t at = 0;
                Real before = largest(lattice[0].line.weight);
                while (at + 1 < lattice.size() && !(u * all < before)) {
                    before += largest(lattice[++at].line.weight);
                }
                Packet one = lattice[at];
                const Real its = largest(one.line.weight);
                one.line.weight = (its > 0 ? all / its : Real(0)) * one.line.weight;
                return one;
            }

            // The ray lines of the event `a` of the packet, pushed: every branch, and of the lobes' lattices every line
            // where the packet meets its first, one after that.
            void branch(const Packet& p, const Answer& a, Real scale, std::vector<Packet>* stack, Entry* first) const {
                if (!rays.line || a.lines < 1) {
                    return;
                }
                const int first_of_lattice = a.lines - std::clamp(a.handle.lattice, 0, a.lines);
                std::vector<Packet> branches, lattice;
                for (int i = 0; i < a.lines; ++i) {
                    (i < first_of_lattice ? branches : lattice).push_back(child(p, a, i, i >= first_of_lattice));
                }
                if (first != nullptr) {
                    for (const std::vector<Packet>* part : {&branches, &lattice}) {
                        for (const Packet& c : *part) {
                            first->turned = first->turned + c.gain * c.line.weight;
                            first->started += c.gain * largest(c.line.weight);
                        }
                    }
                }
                if (p.lattice_met && !lattice.empty()) {
                    lattice = {one_for_all(std::move(lattice), keyed_uniform(p.line.key, 0, 0, PURPOSE_LATTICE_PICK))};
                }
                if (branches.size() > 1) {
                    thin(&branches, scale);
                }
                for (const std::vector<Packet>* part : {&branches, &lattice}) {
                    for (const Packet& c : *part) {
                        if (c.gain > 0 && largest(c.line.weight) > scale * numerics().walk_cut_weight &&
                            c.events < max_events) {
                            stack->push_back(c);
                        }
                    }
                }
            }

            // A line of light entering the cell: what it lays after its first event.
            void walk(const Line& line, Entry* out) const {
                const Real scale = largest(line.weight);
                std::vector<Packet> stack;
                {
                    // The first event's row is the part's own; its ray lines are what is followed.
                    Rows none(nullptr, nullptr, 1);
                    const Answer a = rays.answer(line, none);
                    ++out->segments;
                    if (a.kind != Answer::Kind::EVENT) {
                        return;
                    }
                    branch({line, 1, 0, false}, a, scale, &stack, out);
                }
                while (!stack.empty()) {
                    Packet p = stack.back();
                    stack.pop_back();
                    p.line.key = mix64(p.line.key ^ KEY_STEP);
                    Rows rows(&out->row, &out->incident, p.gain);
                    const Answer a = rays.answer(p.line, rows);
                    ++out->segments;
                    if (a.kind == Answer::Kind::EVENT) {
                        branch(p, a, scale, &stack, nullptr);
                    } else if (a.kind == Answer::Kind::PASS) {
                        out->left += p.gain * largest(a.weight);
                    }
                }
            }
        };

        // The triplets of one target set by in-entry, as a block kept by the in-entries' pieces.
        struct Triplets {
            std::vector<int> rows, cols;
            std::vector<Colour> vals;
            void add(int row, int col, Colour v) {
                if (largest(v) > 0) {
                    rows.push_back(row);
                    cols.push_back(col);
                    vals.push_back(v);
                }
            }
        };

        RowTable by_row(const Triplets& t, int count) {
            RowTable out;
            out.start.assign(static_cast<std::size_t>(count) + 1, 0);
            for (const int r : t.rows) {
                ++out.start[static_cast<std::size_t>(r) + 1];
            }
            for (std::size_t r = 0; r + 1 < out.start.size(); ++r) {
                out.start[r + 1] += out.start[r];
            }
            std::vector<int> next(out.start.begin(), out.start.end() - 1);
            out.cols.resize(t.cols.size());
            out.vals.resize(t.vals.size());
            for (std::size_t k = 0; k < t.rows.size(); ++k) {
                const std::size_t at = static_cast<std::size_t>(next[static_cast<std::size_t>(t.rows[k])]++);
                out.cols[at] = t.cols[k];
                out.vals[at] = t.vals[k];
            }
            return out;
        }

        // The factor that brings a sum of lines to what it stands for (0 where no line carried any).
        Real toward(Real wanted, Real found) {
            return found > 0 ? wanted / found : Real(0);
        }

    }  // namespace

    std::vector<Real> add_turned(const CellGeometry& geometry, const FieldBuildCounts& lines, Asset* asset) {
        FieldPart& part = asset->broad;
        std::vector<Real> leaving(static_cast<std::size_t>(asset->entries.in_count()));
        asset->turned_incident.assign(part.sets.size(), RowTable{});
        if (!part.first_rays || !asset->rays.present()) {
            return leaving;
        }
        const std::vector<Colour>& turned = *part.first_rays;
        const CellEntries& e = asset->entries;
        const int K = geometry.K;
        const Walker walker{asset->rays, lines.max_events, WalkOptions{}.branch_target};
        std::vector<Entry> found(turned.size());
        std::exception_ptr failure;
        const int pieces = static_cast<int>(e.pieces.size());
        for_all(static_cast<std::size_t>(pieces), 1, [&](std::size_t number) {
            const int p = static_cast<int>(number);
            try {
                const EntryPiece& piece = e.pieces[static_cast<std::size_t>(p)];
                const FaceGeometry& face = geometry.faces[static_cast<std::size_t>(piece.face)];
                const Frame frame = face.frame();
                const PiecePoints points(piece.polygons);
                const EntryGroup group = e.in_group[static_cast<std::size_t>(p)];
                // As many positions as the builder gives a plain piece: two strata a position count squared.
                const int positions = 2 * lines.l_p * lines.l_p, side = lines.l_d;
                for (int k = 0; k < group.count; ++k) {
                    const std::size_t i = static_cast<std::size_t>(group.first + k);
                    if (!(largest(turned[i]) > 0) || !(points.area() > 0)) {
                        continue;
                    }
                    const std::uint64_t stream =
                        mix64(TURNED_STREAM ^ lines.stream ^ (KEY_ENTRY * static_cast<std::uint64_t>(i + 1)));
                    const Real each = Real(1) / static_cast<Real>(positions * side * side);
                    // The line of the number `ray`, at the share `along` of the piece and in the part (a, b) of the
                    // square's `parts` a side.
                    const auto send = [&](std::uint64_t ray, Real along, int a, int b, int parts) {
                        const auto u = [&](Purpose what) { return keyed_uniform(stream, ray, 0, what); };
                        Line line;
                        line.start = Line::Start::ENTER;
                        line.carries = Line::Carries::LIGHT;
                        line.face = piece.face;
                        line.st = points.at(along, u(PURPOSE_POINT_V));
                        line.origin = face.point(line.st);
                        const Vec2 sq{(static_cast<Real>(k % K) +
                                       (static_cast<Real>(a) + u(PURPOSE_SQUARE_U)) / static_cast<Real>(parts)) /
                                          static_cast<Real>(K),
                                      (static_cast<Real>(k / K) +
                                       (static_cast<Real>(b) + u(PURPOSE_SQUARE_V)) / static_cast<Real>(parts)) /
                                          static_cast<Real>(K)};
                        line.direction = face_square_direction(frame, sq, false);
                        line.weight = {each, each, each};
                        line.key = mix64(stream ^ ray);
                        walker.walk(line, &found[i]);
                        ++found[i].lines;
                    };
                    const auto along = [&](std::uint64_t ray) {
                        return keyed_uniform(stream, ray, 0, PURPOSE_POINT_U);
                    };
                    std::uint64_t ray = 0;
                    for (int s = 0; s < positions; ++s) {
                        for (int d = 0; d < side * side; ++d, ++ray) {
                            send(ray, (static_cast<Real>(s) + along(ray)) / static_cast<Real>(positions), d % side,
                                 d / side, side);
                        }
                    }
                    // Where none met anything sharp though light is turned there, the first further one that does
                    // stands for it. Each is drawn over the whole entry: in strata, taken in turn, the first would be
                    // kept too often.
                    for (int n = 0; n < lines.further_lines && !(found[i].started > 0); ++n, ++ray) {
                        send(ray, along(ray), 0, 0, 1);
                    }
                }
            } catch (...) {
#pragma omp critical(bolt_gaze_turned_failure)
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        });
        if (failure) {
            std::rethrow_exception(failure);
        }
        const std::size_t sets = part.sets.size();
        std::vector<Triplets> row(sets + 1), incident(sets);  // the last of `row`: OUT
        Real all = 0, missed = 0;
        for (std::size_t i = 0; i < found.size(); ++i) {
            const Colour want = turned[i], have = found[i].turned;
            const Colour factor{toward(want.x, have.x), toward(want.y, have.y), toward(want.z, have.z)};
            const Colour lost{have.x > 0 ? Real(0) : want.x, have.y > 0 ? Real(0) : want.y,
                              have.z > 0 ? Real(0) : want.z};
            all += e.in_measure[i] * (want.x + want.y + want.z);
            missed += e.in_measure[i] * (lost.x + lost.y + lost.z);
            for (const auto& [to, w] : found[i].row) {
                row.at(to.first < 0 ? sets : static_cast<std::size_t>(to.first))
                    .add(to.second, static_cast<int>(i), factor * w);
            }
            for (const auto& [to, w] : found[i].incident) {
                if (to.first >= 0) {
                    incident.at(static_cast<std::size_t>(to.first)).add(to.second, static_cast<int>(i), factor * w);
                }
            }
            leaving[i] = largest(want) * toward(found[i].left, found[i].started);
            asset->made.lines += found[i].lines;
            asset->made.segments += found[i].segments;
        }
        asset->turned_missed = all > 0 ? missed / all : Real(0);
        std::vector<int> piece_of;
        for (const EntryRef& r : e.in_ref) {
            piece_of.push_back(r.piece);
        }
        const auto table = [&](const Triplets& t) {
            return make_sparse_block(t.rows, t.cols, t.vals, piece_of, pieces);
        };
        for (std::size_t s = 0; s <= sets; ++s) {
            if (row[s].vals.empty()) {
                continue;
            }
            Block b;
            b.from = {SetKind::IN, 0};
            b.to = s < sets ? SetId{SetKind::PRIVATE, static_cast<int>(s)} : SetId{SetKind::OUT, 0};
            b.payload = table(row[s]);
            part.blocks.push_back(std::move(b));
        }
        for (std::size_t k = 0; k < sets; ++k) {
            asset->turned_incident[k] = by_row(incident[k], part.sets[k].count);
        }
        return leaving;
    }

}  // namespace bolt::gaze
