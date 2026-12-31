#include "world_asset.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include "bolt/backend/carry/rays_from_field.hpp"
#include "bolt/core/numerics.hpp"
#include "bolt/core/squares.hpp"
#include "../../demand/operator_levels.hpp"
#include "world_own_lines.hpp"
#include "world_rings.hpp"
#include "world_shut.hpp"
#include "world_turned.hpp"

namespace bolt::gaze {

    namespace {

        using Sets = std::vector<std::vector<Colour>>;

        // The most rounds of the feedback among private unknowns (a structural stop: a cell that
        // absorbs anything ends long before).
        constexpr int MAX_FEEDBACK = 1 << 16;
        // What a private unknown gives on to no exit and no loss but for a smaller share than this would take more
        // rounds than that to settle.
        constexpr Real LEAST_WAY_OUT = Real(32) / MAX_FEEDBACK;

        [[noreturn]] void refuse(int cell, const std::string& what) {
            throw std::invalid_argument("gaze: cell " + std::to_string(cell) + ": " + what);
        }

        Real largest(Colour c) {
            return std::max({c.x, c.y, c.z});
        }

        Sets zero_sets(const FieldPart& part) {
            Sets out;
            for (const PrivateSet& s : part.sets) {
                out.emplace_back(static_cast<std::size_t>(s.count));
            }
            return out;
        }

        // The blocks a read uses (a row on a product) are no part of the solve.
        bool is_read_row(const Block& b) {
            return b.from.kind == SetKind::PRODUCT || b.to.kind == SetKind::PRODUCT;
        }

        // The part's blocks divided: the broad ones, and the KEPT ones as one table by piece.
        void divide(const FieldPart& given, int cell, Asset* asset) {
            const CellEntries& e = asset->entries;
            FieldPart& broad = asset->broad;
            broad.sets = given.sets;
            broad.quadrature = given.quadrature;
            broad.first_rays = given.first_rays;
            std::vector<int> rows, cols, piece_of_column;
            std::vector<Colour> vals;
            for (const Block& b : given.blocks) {
                if (is_read_row(b)) {
                    continue;
                }
                if (b.from.kind == SetKind::OUT || b.to.kind == SetKind::IN) {
                    refuse(cell, "a block goes from IN or PRIVATE to OUT or PRIVATE");
                }
                if (b.arrival != Arrival::KEPT) {
                    broad.blocks.push_back(b);
                    continue;
                }
                if (b.from.kind != SetKind::IN || b.to.kind != SetKind::OUT) {
                    refuse(cell, "a KEPT block that does not go from the in-entries to the out-entries");
                }
                if (b.format() == BlockFormat::APPLY) {
                    refuse(cell, "a KEPT block with no stored values: what passes cannot be read");
                }
                const SparseBlock t = triplets_of(b);
                rows.insert(rows.end(), t.rows.begin(), t.rows.end());
                cols.insert(cols.end(), t.cols.begin(), t.cols.end());
                vals.insert(vals.end(), t.vals.begin(), t.vals.end());
            }
            for (const EntryRef& r : e.in_ref) {
                piece_of_column.push_back(r.piece);
            }
            asset->through = make_sparse_block(rows, cols, vals, piece_of_column, static_cast<int>(e.pieces.size()));
        }

        // y += the broad blocks into OUT, p += those into PRIVATE, from the light x on the in-entries
        // (null: none) and `held` on the private unknowns.
        void apply_broad(const FieldPart& part, const std::vector<Colour>* x, const Sets& held, std::vector<Colour>* y,
                         Sets* p) {
            for (const Block& b : part.blocks) {
                if (b.from.kind == SetKind::IN && x == nullptr) {
                    continue;
                }
                const std::vector<Colour>& from =
                    b.from.kind == SetKind::IN ? *x : held[static_cast<std::size_t>(b.from.index)];
                if (b.to.kind == SetKind::OUT ? y != nullptr : p != nullptr) {
                    apply_block(b, from, b.to.kind == SetKind::OUT ? *y : (*p)[static_cast<std::size_t>(b.to.index)]);
                }
            }
        }

        Real size_of(const Sets& sets) {
            Real sum = 0;
            for (const std::vector<Colour>& s : sets) {
                for (const Colour c : s) {
                    sum += c.x + c.y + c.z;
                }
            }
            return sum;
        }

        // What the rings hold of it, every light as often as it goes round.
        Real size_in(const std::vector<Ring>& rings, const Sets& sets) {
            Real sum = 0;
            for (const Ring& ring : rings) {
                for (const int k : ring.unknowns) {
                    sum += sets[static_cast<std::size_t>(ring.set)][static_cast<std::size_t>(k)][ring.channel];
                }
            }
            return sum;
        }

        // p = first + M p, by its series; `what` names it in a refusal. `first` holds the rounds of its rings already.
        // `again` (null: not wanted): p without `first`, the same terms, added.
        Sets settled(const FieldPart& part, const std::vector<Ring>& rings, Sets first, int cell, const char* what,
                     Sets* again = nullptr) {
            Sets p = zero_sets(part), wave = std::move(first);
            const auto add = [&wave](Sets* to) {
                for (std::size_t s = 0; s < wave.size(); ++s) {
                    for (std::size_t k = 0; k < wave[s].size(); ++k) {
                        (*to)[s][k] = (*to)[s][k] + wave[s][k];
                    }
                }
            };
            Real last = size_of(wave), total = 0;
            for (int round = 0; last > 0; ++round) {
                add(&p);
                if (again && round > 0) {
                    add(again);
                }
                total += last - size_in(rings, wave);
                Sets next = zero_sets(part);
                apply_broad(part, nullptr, wave, nullptr, &next);
                const Real now = size_of(next), ratio = now / last;
                // What is still to come, if the rounds go on shrinking as the last one did.
                if (ratio < 1 && now / (1 - ratio) <= numerics().solve_stop * total) {
                    break;
                }
                if (!std::isfinite(now) || round >= MAX_FEEDBACK) {
                    refuse(cell, std::string(what) + " does not settle among its private unknowns");
                }
                wave = std::move(next);
                last = now;
            }
            return p;
        }

        // The directions of the squares: whether a line that comes in by square k of a face and goes on
        // straight can leave by square q of another.
        class Straight {
        public:
            explicit Straight(const CellGeometry& g) : K_(g.K) {
                for (const FaceGeometry& f : g.faces) {
                    frames_.push_back(f.frame());
                }
            }
            bool operator()(int face_in, int k, int face_out, int q) {
                std::vector<char>& held = made_[{face_in, face_out}];
                const std::size_t squares = static_cast<std::size_t>(K_ * K_);
                if (held.empty()) {
                    held.assign(squares * squares, 0);
                    // Regular directions of every square; one the lattice misses counts as turned.
                    const int side = K_ * DIRECTIONS;
                    for (int b = 0; b < side; ++b) {
                        for (int a = 0; a < side; ++a) {
                            const Vec2 s{(static_cast<Real>(a) + Real(0.5)) / static_cast<Real>(side),
                                         (static_cast<Real>(b) + Real(0.5)) / static_cast<Real>(side)};
                            const Vec3 w = face_square_direction(frames_[static_cast<std::size_t>(face_in)], s, false);
                            const Frame& out = frames_[static_cast<std::size_t>(face_out)];
                            if (dot(w, out.m) > 0) {
                                const std::size_t from =
                                    static_cast<std::size_t>(a / DIRECTIONS + K_ * (b / DIRECTIONS));
                                held[from * squares + static_cast<std::size_t>(face_square_of(out, w, K_))] = 1;
                            }
                        }
                    }
                }
                return held[static_cast<std::size_t>(k) * squares + static_cast<std::size_t>(q)] != 0;
            }

        private:
            static constexpr int DIRECTIONS = 16;  // a side of a square: a lattice, a structural count
            const int K_;
            std::vector<Frame> frames_;
            std::map<std::pair<int, int>, std::vector<char>> made_;
        };

        // phi (B2): of the lines that enter by the reversed in-entry the part that leaves without a broad
        // event, by the largest channel: what passes is a column of K, and `leaving` what is turned. (The
        // row of K is the same number for a reciprocal operator; of a table made by lines the column holds
        // exactly, the row only to their noise.)
        void through_shares(int cell, const CellGeometry& geometry, const std::vector<Real>& leaving, Asset* asset) {
            const CellEntries& e = asset->entries;
            std::vector<Real> back = leaving;
            asset->turns.assign(static_cast<std::size_t>(e.out_count()), 0);
            asset->passing_share.assign(static_cast<std::size_t>(e.out_count()), Real(0));
            Straight straight(geometry);
            const auto reversed = [&](int piece, int square) {
                return reversed_square(square, geometry.K) + e.in_group[static_cast<std::size_t>(piece)].first;
            };
            for (std::size_t k = 0; k < asset->through.vals.size(); ++k) {
                const std::size_t i = static_cast<std::size_t>(asset->through.cols[k]),
                                  j = static_cast<std::size_t>(asset->through.rows[k]);
                back[i] += largest(asset->through.vals[k]);
                asset->passing_share[j] += e.in_measure[i] / e.out_measure[j] * largest(asset->through.vals[k]);
                const EntryRef in = e.in_ref[i], out = e.out_ref[j];
                if (!straight(e.pieces[static_cast<std::size_t>(in.piece)].face, in.square,
                              e.pieces[static_cast<std::size_t>(out.piece)].face, out.square)) {
                    asset->turns[j] = 1;
                }
            }
            for (int j = 0; j < e.out_count(); ++j) {
                const EntryRef ref = e.out_ref[static_cast<std::size_t>(j)];
                const std::size_t i = static_cast<std::size_t>(reversed(ref.piece, ref.square));
                if (!(back[i] <= 1 + numerics().gaze_row_excess)) {
                    refuse(cell, "in-entry " + std::to_string(i) + " passes and turns more than arrives (phi " +
                                     std::to_string(back[i]) + ")");
                }
                asset->through_share.push_back(back[i]);
                if (leaving[i] > 0) {
                    asset->turns[static_cast<std::size_t>(j)] = 1;
                }
            }
        }

        // m on the private unknowns, and r (B2).
        void reflected_shares(int cell, const Shut& shut, Asset* asset) {
            const CellEntries& e = asset->entries;
            const FieldPart& part = asset->broad;
            std::vector<Colour> uniform;
            for (const Real nu : e.in_measure) {
                uniform.push_back({nu, nu, nu});
            }
            asset->reflected_share.assign(static_cast<std::size_t>(e.out_count()), Colour{});
            Sets first = zero_sets(part);
            const Sets none = zero_sets(part);
            apply_broad(part, &uniform, none, &asset->reflected_share, &first);
            asset->private_measure = settled(part, asset->rings, std::move(first), cell, "uniform light");
            asset->shut_in = largest(shut.of(uniform, asset->private_measure)) /
                             std::accumulate(e.in_measure.begin(), e.in_measure.end(), Real(0));
            apply_broad(part, nullptr, asset->private_measure, &asset->reflected_share, nullptr);
            for (std::size_t j = 0; j < asset->reflected_share.size(); ++j) {
                Colour& r = asset->reflected_share[j];
                r = (1 / e.out_measure[j]) * r;
                const Real row = largest(r) + asset->through_share[j];
                if (!std::isfinite(row)) {
                    refuse(cell, "the row of out-entry " + std::to_string(j) + " is not finite");
                }
                asset->largest_row = std::max(asset->largest_row, row);
                asset->rows_above_one += row > 1 + numerics().gaze_row_excess ? 1 : 0;
            }
        }

        // The emission by out-entry parted by its history (docs/gaze.md 11): `own` is e_p; e_y stands in DIRECT
        // already, and what the private unknowns hold after an event is known.
        void part_emission(const Sets& own, Asset* asset) {
            asset->emitted_apart[SCATTERED].resize(asset->emitted_out.size());
            apply_broad(asset->broad, nullptr, own, &asset->emitted_apart[DIRECT], nullptr);
            apply_broad(asset->broad, nullptr, asset->emitted_again, &asset->emitted_apart[SCATTERED], nullptr);
        }

        void keep_laid(const Sets& first, const Sets& met, Asset* asset) {
            if (asset->parts) {
                asset->parts->laid_out = asset->emitted_out;
                asset->parts->laid = first;
                asset->parts->laid_again = met;
            }
        }

        // The same of a lamp by its own lines: all of it is what its cell scattered of them.
        void scatter_own_lines(const UnifiedCell& cell, int number, const FieldBuildCounts& builder, Asset* asset) {
            Sets first = zero_sets(asset->broad);
            follow_own_lines(cell, builder, asset, &first);
            keep_laid(first, zero_sets(asset->broad), asset);
            sum_rings(asset->rings, &first);
            asset->emitted_private =
                settled(asset->broad, asset->rings, std::move(first), number, "what its own lines laid");
            apply_broad(asset->broad, nullptr, asset->emitted_private, &asset->emitted_out, nullptr);
            asset->emitted_apart[SCATTERED] = asset->emitted_out;
            asset->emitted_again = asset->emitted_private;
        }

        // The cell's own emission after any scattering inside it: p = e_p + M p, e = e_y + E p.
        void emit(const UnifiedCell& cell, int number, const FieldBuildCounts& builder, Asset* asset) {
            asset->emitted_out.assign(static_cast<std::size_t>(asset->entries.out_count()), Colour{});
            asset->emitted_private = zero_sets(asset->broad);
            asset->emitted_again = zero_sets(asset->broad);
            const bool by_lines = cell.declaration.source == SourceAsks::RAYS;
            if (!cell.callbacks.express_source || by_lines) {
                asset->emits_by_lines = cell.source.present();
                if (asset->emits_by_lines) {
                    scatter_own_lines(cell, number, builder, asset);
                }
                return;
            }
            asset->bound.source.field = cell.callbacks.express_source(asset->entries);
            const std::vector<SourceVector>& given = asset->bound.source.field;
            asset->emits_by_lines = given.empty() && cell.source.present();
            if (asset->emits_by_lines) {
                scatter_own_lines(cell, number, builder, asset);
                return;
            }
            // `met`: of `first` what had an event inside before it came there.
            Sets first = zero_sets(asset->broad), met = first;
            for (const SourceVector& v : given) {
                std::vector<Colour>* to = nullptr;
                if (v.set.kind == SetKind::OUT) {
                    to = &asset->emitted_out;
                } else if (v.set.kind == SetKind::PRIVATE && static_cast<std::size_t>(v.set.index) < first.size()) {
                    to = &first[static_cast<std::size_t>(v.set.index)];
                } else {
                    refuse(number, "a source vector that is not on OUT or on a private set of the cell");
                }
                if (v.values.size() != to->size()) {
                    refuse(number, "a source vector of another size than its set");
                }
                for (std::size_t k = 0; k < to->size(); ++k) {
                    (*to)[k] = (*to)[k] + v.values[k];
                    if (v.scattered && v.set.kind == SetKind::PRIVATE) {
                        Colour& m = met[static_cast<std::size_t>(v.set.index)][k];
                        m = m + v.values[k];
                    }
                }
            }
            const std::optional<std::vector<Colour>>& turned = asset->broad.first_rays;
            const auto any = [](Colour c) { return largest(c) > 0; };
            if (turned && std::any_of(turned->begin(), turned->end(), any) && size_of(first) > 0) {
                refuse(number,
                       "it sends light on by the lines of its events (first_rays) and gives its lamp's light on "
                       "its private unknowns, which do not say what those events do to it: it has to ask for "
                       "its source's rays (Declaration::source)");
            }
            Sets own = first;
            const auto each = [&](const auto& of) {
                for (std::size_t s = 0; s < met.size(); ++s) {
                    for (std::size_t k = 0; k < met[s].size(); ++k) {
                        of(s, k);
                    }
                }
            };
            each([&](std::size_t s, std::size_t k) { own[s][k] = own[s][k] - met[s][k]; });
            keep_laid(first, met, asset);
            asset->emitted_apart[DIRECT] = asset->emitted_out;
            asset->emitted_again = again_in_rings(asset->rings, own);
            sum_rings(asset->rings, &first);
            asset->emitted_private = settled(asset->broad, asset->rings, std::move(first), number, "its own emission",
                                             &asset->emitted_again);
            each([&](std::size_t s, std::size_t k) {
                Colour& again = asset->emitted_again[s][k];
                again = again + met[s][k];
            });
            apply_broad(asset->broad, nullptr, asset->emitted_private, &asset->emitted_out, nullptr);
            part_emission(own, asset);
        }

    }  // namespace

    // What the cell does once before any solve, told which unknowns can never hold light: those that hold none when
    // radiance 1 arrives by every in-entry and that the cell's own emission does not light. That is a property of
    // the cell; no light of any frame enters.
    void before_any_solve(Asset* asset) {
        std::vector<char> dark_in(static_cast<std::size_t>(asset->entries.in_count()), 0);
        std::vector<std::vector<char>> dark(asset->private_measure.size());
        std::vector<std::span<const char>> spans;
        for (std::size_t s = 0; s < dark.size(); ++s) {
            for (std::size_t k = 0; k < asset->private_measure[s].size(); ++k) {
                const Colour held = asset->private_measure[s][k] + asset->emitted_private[s][k];
                dark[s].push_back(largest(held) > 0 ? 0 : 1);
            }
            spans.push_back(dark[s]);
        }
        std::map<std::string, std::vector<Colour>> products;
        for (const auto& [name, item] : asset->bound.callbacks.items) {
            if (item.when != CallbackWhen::BEFORE_SOLVE) {
                continue;
            }
            CellVectors v;
            v.dark_in = dark_in;
            v.dark_private = spans;
            v.products = &products;
            item.run(v);
        }
    }

    std::shared_ptr<const Asset> make_asset(const UnifiedCell& cell, int number, CellEntries entries,
                                            const FieldBuildCounts& builder) {
        auto asset = std::make_shared<Asset>();
        asset->levels = std::make_shared<const LazyLevels>();
        asset->entries = std::move(entries);
        const CellEntries& e = asset->entries;
        FieldPart part;
        if (cell.callbacks.express) {
            part = cell.callbacks.express(e);
            asset->made = part.made;
        } else if (cell.rays.present()) {
            // The builder's part with the shares of a cell that knows no receiver.
            BuiltFieldPart built = build_field_part(cell, e, builder);
            part = std::move(built.part);
            asset->made.lines = built.total_rays;
            asset->made.segments = built.total_answers;
        } else {
            refuse(number, "a region and neither `express` nor a ray part to build its field part from");
        }
        for (PrivateSet& set : part.sets) {
            if (!builder.private_places) {
                set.places.clear();
            }
        }
        check_first_rays(part, e.in_count());
        divide(part, number, asset.get());
        asset->bound = cell;
        asset->bound.field = std::move(part);
        if (!cell.rays.present() || cell.declaration.gives == Gives::FIELD_ONLY) {
            asset->bound.rays = rays_from_field(asset->bound, e);
        }
        asset->rays = asset->bound.rays;
        const std::size_t own = asset->broad.blocks.size();
        const std::vector<Real> leaving = add_turned(cell.geometry, builder, asset.get());
        if (builder.keep_parts) {
            asset->parts = std::make_shared<AssetParts>();
            asset->parts->turned.assign(asset->broad.blocks.begin() + static_cast<std::ptrdiff_t>(own),
                                        asset->broad.blocks.end());
            asset->parts->leaving = leaving;
        }
        const Shut shut = shut_in(&asset->broad, LEAST_WAY_OUT);
        std::vector<Block> turned(asset->broad.blocks.begin() + static_cast<std::ptrdiff_t>(own),
                                  asset->broad.blocks.end());
        asset->rings = sum_rings(&asset->broad, asset->entries);
        if (!asset->rings.empty()) {
            asset->turned = std::move(turned);
        }
        through_shares(number, cell.geometry, leaving, asset.get());
        reflected_shares(number, shut, asset.get());
        emit(cell, number, builder, asset.get());
        before_any_solve(asset.get());
        asset->face_in.resize(cell.geometry.faces.size());
        asset->face_out.resize(cell.geometry.faces.size());
        const auto face_of = [&](const EntryRef& r) {
            return static_cast<std::size_t>(e.pieces[static_cast<std::size_t>(r.piece)].face);
        };
        for (int i = 0; i < e.in_count(); ++i) {
            asset->face_in[face_of(e.in_ref[static_cast<std::size_t>(i)])].push_back(i);
        }
        for (int j = 0; j < e.out_count(); ++j) {
            asset->face_out[face_of(e.out_ref[static_cast<std::size_t>(j)])].push_back(j);
        }
        return asset;
    }

}  // namespace bolt::gaze
