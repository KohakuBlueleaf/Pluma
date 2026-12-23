#include "world_divide.hpp"

#include <algorithm>
#include <array>
#include <mutex>
#include <utility>

#include "bolt/backend/assembly/assemble.hpp"

namespace bolt::gaze {

    namespace {

        // The two parts that stand for all (Interface::parts): nothing lands on a shared one.
        constexpr int EXPOSED = 0, SHARED = 1;

    }  // namespace

    FacesMet::FacesMet() {
        faces_.parts.resize(2);
        faces_.parts[SHARED].shared = true;
        faces_.face_start.assign(1, 0);
        faces_.piece_entry_start.assign(1, 0);
    }

    void FacesMet::add_region(const UnifiedCell& cell, int c) {
        const AssemblyCell a = assembly_cell(cell);
        slots_[c].number = static_cast<int>(faces_.regions.size());
        cell_of_.push_back(c);
        faces_.regions.push_back(place_region(a.region, a.pose));
        faces_.cell_n.push_back(a.n);
        faces_.cell_K.push_back(a.K);
        faces_.face_start.push_back(faces_.face_start.back() + faces_.regions.back().face_count());
        for (const std::array<int, 2>& g : a.grid_counts) {
            faces_.face_nu.push_back(g[0]);
            faces_.face_nv.push_back(g[1]);
            faces_.grid.emplace_back(static_cast<std::size_t>(g[0] * g[1]));
        }
    }

    void FacesMet::add_pieces(const CutCell& cut, int c) {
        Slot& slot = slots_.at(c);
        slot.first_piece = static_cast<int>(faces_.pieces.size());
        const int entries = 2 * faces_.squares_of(slot.number);
        for (std::size_t k = 0; k < cut.entries.pieces.size(); ++k) {
            const EntryPiece& p = cut.entries.pieces[k];
            const std::size_t face = static_cast<std::size_t>(faces_.face_index(slot.number, p.face));
            faces_.grid[face][static_cast<std::size_t>(p.iu + faces_.face_nu[face] * p.iv)].push_back(
                static_cast<int>(faces_.pieces.size()));
            faces_.pieces.push_back(
                {slot.number, p.face, cut.across[k].cell >= 0 ? SHARED : EXPOSED, p.iu, p.iv, p.polygons, p.area});
            faces_.piece_entry_start.push_back(faces_.piece_entry_start.back() + entries);
        }
    }

    std::vector<FaceRef> FacesMet::faces_of(const std::vector<int>& cells) const {
        // By the cells' numbers in the world: the order the cells were met in decides nothing.
        std::vector<int> ordered = cells;
        std::sort(ordered.begin(), ordered.end());
        std::vector<FaceRef> out;
        for (const int c : ordered) {
            const int number = slots_.at(c).number;
            for (int f = 0; f < faces_.face_count(number); ++f) {
                out.push_back({number, f});
            }
        }
        return out;
    }

    std::vector<int> FacesMet::without_pieces(const std::vector<int>& cells) const {
        std::vector<int> out;
        for (const int c : cells) {
            const auto at = slots_.find(c);
            if (at == slots_.end() || at->second.first_piece < 0) {
                out.push_back(c);
            }
        }
        return out;
    }

    World::Division FacesMet::divide(const Carrier& carrier, int cell, int piece, Vec3 d,
                                     const std::vector<int>& may_meet, const std::function<const CutCell&(int)>& cut) {
        World::Division out;
        // Adds the pieces of the cells listed, and the regions of all that may be met.
        const auto grow = [&](const std::vector<int>& with_pieces) {
            std::vector<const CutCell*> cuts;
            for (const int c : with_pieces) {
                cuts.push_back(&cut(c));
            }
            const std::unique_lock<std::shared_mutex> lock(mutex_);
            bool grown = false;
            const auto region = [&](int c) {
                if (!slots_.count(c)) {
                    add_region(carrier.cell(c), c);
                    grown = true;
                }
            };
            for (const int c : may_meet) {
                region(c);
            }
            for (std::size_t k = 0; k < with_pieces.size(); ++k) {
                region(with_pieces[k]);
                if (slots_.at(with_pieces[k]).first_piece < 0) {
                    add_pieces(*cuts[k], with_pieces[k]);
                    grown = true;
                }
            }
            if (grown) {
                index_ = std::make_unique<ReceiverIndex>(faces_);
            }
        };
        const auto lacking = [&] {
            const std::shared_lock<std::shared_mutex> lock(mutex_);
            const auto known = [&](int c) { return slots_.count(c) != 0; };
            const bool all = std::all_of(may_meet.begin(), may_meet.end(), known);
            return !all || !without_pieces({cell}).empty();
        };
        if (lacking()) {
            grow({cell});
        }
        for (;;) {
            std::vector<int> missing;
            {
                const std::shared_lock<std::shared_mutex> lock(mutex_);
                const int own = slots_.at(cell).first_piece + piece;
                const std::vector<FaceRef> faces = faces_of(may_meet);
                const auto landed = [&](const Vec2* medians) {
                    Landing l = land(faces_, *index_, faces, own, d, medians, medians == nullptr);
                    out.faces_tested += l.faces_tested;
                    out.clips += l.splits;
                    return l;
                };
                if (!without_pieces(may_meet).empty()) {
                    // Which cells take a part of the piece, by the division by faces alone.
                    const Vec2 medians{};
                    std::vector<int> met;
                    for (const Landing::Class& k : landed(&medians).classes) {
                        if (k.face >= 0) {
                            const auto after =
                                std::upper_bound(faces_.face_start.begin(), faces_.face_start.end(), k.face);
                            met.push_back(cell_of_[static_cast<std::size_t>(after - faces_.face_start.begin() - 1)]);
                        }
                    }
                    std::sort(met.begin(), met.end());
                    met.erase(std::unique(met.begin(), met.end()), met.end());
                    missing = without_pieces(met);
                }
                if (missing.empty()) {
                    // (A cell that takes no part needs no pieces: the same division either way.)
                    Landing l = landed(nullptr);
                    out.sky = l.sink;
                    out.lost = l.lost;
                    for (Landing::Overlap& o : l.overlaps) {
                        const int number = faces_.pieces[static_cast<std::size_t>(o.piece)].cell;
                        const int c = cell_of_[static_cast<std::size_t>(number)];
                        out.met.push_back({c, o.piece - slots_.at(c).first_piece, o.share, std::move(o.receiver)});
                    }
                    return out;
                }
            }
            grow(missing);
        }
    }

}  // namespace bolt::gaze
