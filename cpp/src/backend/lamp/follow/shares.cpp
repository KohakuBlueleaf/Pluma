#include "../follow.hpp"

#include <algorithm>
#include <unordered_map>

namespace bolt {
    namespace lamp_detail {

        std::vector<std::unique_ptr<SubCells>> make_sub_cells(const Carrier& carrier, const AssembledScene& scene) {
            std::vector<std::unique_ptr<SubCells>> out(static_cast<std::size_t>(carrier.count()));
#pragma omp parallel for schedule(dynamic, 1)
            for (int c = 0; c < carrier.count(); ++c) {
                const UnifiedCell& cell = carrier.cell(c);
                if (cell.geometry.has_region()) {
                    out[static_cast<std::size_t>(c)] =
                        std::make_unique<SubCells>(cell.geometry, scene.cell_entries[static_cast<std::size_t>(c)]);
                }
            }
            return out;
        }

        std::vector<Real> stage_shares(const std::vector<ExitRecord>& records, const std::vector<int>& beam_key,
                                       ShareSetting setting, const std::vector<std::unique_ptr<SubCells>>& sub,
                                       const std::vector<Real>* receiver, std::map<std::array<int, 4>, Real>* table,
                                       int stage) {
            std::vector<Real> r(records.size(), ray_share(setting, true, nullptr, 0.0));
            if (setting != ShareSetting::NEEDED) {
                return r;
            }
            // The statistic of a beam is BY CHANNEL (as an event bundle's): a red light on one half of the
            // piece and a green on the other with equal totals is even in the mean of the channels and a
            // jump in each; the beam's share is the largest of the three channels'.
            struct Beam {
                bool made = false;
                std::array<BeamCount, 3> count;
                SubShares measure{};
                int cell = 0, piece = 0;
            };
            // By (key, out-entry) and, pooled over the entries of one piece by position quarter, by
            // (key, cell, piece).
            // The beam: (key, in-face, out-entry) in one word (out-entry 32 bits, in-face 8, key 24).
            const auto pair_key = [](int key, int in_face, int out) {
                return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(key)) << 40) |
                       (static_cast<std::uint64_t>(static_cast<std::uint32_t>(in_face) & 0xFFu) << 32) |
                       static_cast<std::uint64_t>(static_cast<std::uint32_t>(out));
            };
            const auto piece_key = [](int key, int in_face, int cell, int piece) {
                std::uint64_t h = static_cast<std::uint64_t>(static_cast<std::uint32_t>(key));
                h = h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint64_t>(static_cast<std::uint32_t>(in_face));
                h = h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint64_t>(static_cast<std::uint32_t>(cell));
                return h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint64_t>(static_cast<std::uint32_t>(piece));
            };
            struct Pool {
                bool made = false;
                std::array<BinCount, 3> count;
                std::vector<Real> measure;
            };
            std::unordered_map<std::uint64_t, Beam> beams;
            std::unordered_map<std::uint64_t, Pool> pieces;
            beams.reserve(records.size() / 8 + 16);
            // Pass 1: the pooled sums by (key, in-face, piece), for the grids' sides.
            std::unordered_map<std::uint64_t, std::array<Real, 2>> sums;
            for (std::size_t i = 0; i < records.size(); ++i) {
                const ExitRecord& x = records[i];
                const Colour w = x.p.weight;
                const SubCells& cells = *sub[static_cast<std::size_t>(x.p.cell)];
                const Real weight = (w.x + w.y + w.z) / 3.0;
                std::array<Real, 2>& sq =
                    sums[piece_key(beam_key[i], x.in_face, x.p.cell, cells.piece_of(true, x.out_local))];
                sq[0] += weight;
                sq[1] += weight * weight;
            }
            for (std::size_t i = 0; i < records.size(); ++i) {
                const ExitRecord& x = records[i];
                const Colour w = x.p.weight;
                const SubCells& cells = *sub[static_cast<std::size_t>(x.p.cell)];
                Beam& beam = beams[pair_key(beam_key[i], x.in_face, x.out)];
                if (!beam.made) {
                    beam.made = true;
                    beam.measure = cells.measure(true, x.out_local);
                    beam.cell = x.p.cell;
                    beam.piece = cells.piece_of(true, x.out_local);
                }
                const int at = cells.of(true, x.out_local, x.st, x.local_direction);
                const std::uint64_t pk = piece_key(beam_key[i], x.in_face, beam.cell, beam.piece);
                Pool& pool = pieces[pk];
                const std::array<Real, 2>& sq = sums.at(pk);
                const PieceGrid& grid = cells.grid(beam.piece, grid_side(sq[0] * sq[0] / sq[1], 1));
                if (!pool.made) {
                    pool.made = true;
                    for (BinCount& c : pool.count) {
                        c = BinCount(grid.side * grid.side);
                    }
                    pool.measure = grid.measure;
                }
                const int grid_at = grid.cell(Vec2{x.st});
                for (std::size_t ch = 0; ch < 3; ++ch) {
                    const Real weight = ch == 0 ? w.x : ch == 1 ? w.y : w.z;
                    beam.count[ch].add(at, weight);
                    pool.count[ch].add(grid_at, weight);
                }
            }
            std::unordered_map<std::uint64_t, Real> share;
            share.reserve(beams.size());
            for (const auto& [id, beam] : beams) {
                const int key = static_cast<int>(id >> 40), in_face = static_cast<int>((id >> 32) & 0xFFu),
                          out = static_cast<int>(id & 0xFFFFFFFFULL);
                const Pool& pool = pieces.at(piece_key(key, in_face, beam.cell, beam.piece));
                const Real spread = receiver ? (*receiver)[static_cast<std::size_t>(out)] : 0.0;
                Real need = 0.0;
                for (std::size_t ch = 0; ch < 3; ++ch) {
                    const BeamStat stat = beam_stat(beam.count[ch], beam.measure, pool.count[ch], pool.measure);
                    need = std::max(need, ray_share(setting, true, &stat, spread));
                }
                share[id] = need;
                if (table) {
                    (*table)[{key, stage, out, in_face}] = share[id];
                }
            }
            for (std::size_t i = 0; i < records.size(); ++i) {
                r[i] = share[pair_key(beam_key[i], records[i].in_face, records[i].out)];
            }
            return r;
        }

        EventShares make_event_shares(const Carrier& carrier, const AssembledScene& scene,
                                      const std::vector<EventRecord>& records, ShareSetting setting,
                                      const std::vector<std::unique_ptr<SubCells>>& sub,
                                      const std::vector<Real>* receiver) {
            EventShares out;
            out.r.assign(static_cast<std::size_t>(carrier.count()), {});
            for (int c = 0; c < carrier.count(); ++c) {
                out.r[static_cast<std::size_t>(c)].assign(scene.cell_entries[static_cast<std::size_t>(c)].pieces.size(),
                                                          ray_share(setting, true, nullptr, 0.0));
            }
            if (setting != ShareSetting::NEEDED) {
                return out;
            }
            // The statistic of a bundle at a piece is BY CHANNEL (the share is the largest of the
            // three: a red light on one half and a green light on the other with equal totals is
            // even in the mean over the channels and a jump in each), and BY POSITION: each real event
            // is counted ONCE (its weight, its square), in the position quarter of its point, the
            // degrees of freedom those of the position classes (position_stat). Only an event whose
            // response depends on its arriving direction (EventRecord::directional) is also counted,
            // once, in ONE joint (position, direction) class of the sub-cells (beam_stat's own form).
            struct Bundle {
                bool made = false, directional = false;
                std::array<PositionCount, 3> position;
                std::array<BinCount, 3> pooled;
                std::array<BeamCount, 3> joint;
                std::array<BinCount, 3> pooled_joint;
                SubShares measure{};
                std::array<Real, 4> position_measure{};
                std::vector<Real> pooled_measure;
            };
            // Pass 1: the pooled sums by (bundle, cell, piece), for the grid's side.
            std::map<std::array<int, 3>, std::array<Real, 2>> sums;
            const auto mean_weight = [](const Colour& w) { return (w.x + w.y + w.z) / 3.0; };
            for (const EventRecord& e : records) {
                std::array<Real, 2>& sq = sums[{e.bundle, e.cell, e.piece}];
                const Real w = mean_weight(e.weight);
                sq[0] += w;
                sq[1] += w * w;
            }
            std::map<std::array<int, 3>, Bundle> bundles;
            for (const EventRecord& e : records) {
                const std::array<int, 3> key{e.bundle, e.cell, e.piece};
                const SubCells& cells = *sub[static_cast<std::size_t>(e.cell)];
                const CellEntries& en = scene.cell_entries[static_cast<std::size_t>(e.cell)];
                const int first_out = en.out_group[static_cast<std::size_t>(e.piece)].first;
                Bundle& b = bundles[key];
                const std::array<Real, 2>& sq = sums.at(key);
                const PieceGrid& grid = cells.grid(e.piece, grid_side(sq[0] * sq[0] / sq[1], 1));
                if (!b.made) {
                    b.made = true;
                    b.measure = cells.measure(true, first_out);
                    for (int s = 0; s < SUB_CELLS; ++s) {
                        b.position_measure[static_cast<std::size_t>(s % 4)] += b.measure[static_cast<std::size_t>(s)];
                    }
                    for (int ch = 0; ch < 3; ++ch) {
                        b.pooled[static_cast<std::size_t>(ch)] = BinCount(grid.side * grid.side);
                        b.pooled_joint[static_cast<std::size_t>(ch)] = BinCount(grid.side * grid.side);
                    }
                    b.pooled_measure = grid.measure;
                }
                // The event is a point of the piece, counted ONCE by position (the index of the
                // sub-cell modulo 4 does not depend on the direction given).
                const int position = cells.of(true, first_out, e.st, Vec3{0.0, 0.0, 1.0}) % 4;
                const int at = grid.cell(e.st);
                int joint = -1;
                if (e.directional) {
                    b.directional = true;
                    joint = cells.of(true, first_out, e.st, e.local_direction);
                }
                for (int ch = 0; ch < 3; ++ch) {
                    const Real w = ch == 0 ? e.weight.x : ch == 1 ? e.weight.y : e.weight.z;
                    b.position[static_cast<std::size_t>(ch)].add(position, w);
                    b.pooled[static_cast<std::size_t>(ch)].add(at, w);
                    if (joint >= 0) {
                        b.joint[static_cast<std::size_t>(ch)].add(joint, w);
                        b.pooled_joint[static_cast<std::size_t>(ch)].add(at, w);
                    }
                }
            }
            for (const auto& [key, b] : bundles) {
                const int cell = key[1], piece = key[2];
                const CellEntries& en = scene.cell_entries[static_cast<std::size_t>(cell)];
                Real spread = 0.0;
                if (receiver != nullptr) {
                    const EntryGroup g = en.out_group[static_cast<std::size_t>(piece)];
                    for (int k = 0; k < g.count; ++k) {
                        spread +=
                            (*receiver)[static_cast<std::size_t>(scene.numbering.out_global[static_cast<std::size_t>(
                                cell)][static_cast<std::size_t>(g.first + k)])];
                    }
                    spread = g.count > 0 ? spread / static_cast<Real>(g.count) : 0.0;
                }
                // Several bundles on one piece (several pencils, several origins): the largest share
                // any of them needs (a sharp bundle must go on as lines whatever the others do).
                // The share of the bundle is the largest of its three channels' (and, where an event
                // depends on its direction, of the joint statistic's); only then the maximum over bundles.
                Real need = 0.0;
                for (std::size_t ch = 0; ch < 3; ++ch) {
                    const BeamStat by_position =
                        position_stat(b.position[ch], b.position_measure, b.pooled[ch], b.pooled_measure);
                    need = std::max(need, ray_share(setting, true, &by_position, spread));
                    if (b.directional) {
                        const BeamStat by_joint =
                            beam_stat(b.joint[ch], b.measure, b.pooled_joint[ch], b.pooled_measure);
                        need = std::max(need, ray_share(setting, true, &by_joint, spread));
                    }
                }
                Real& r = out.r[static_cast<std::size_t>(cell)][static_cast<std::size_t>(piece)];
                r = std::max(r, need);
            }
            return out;
        }

    }  // namespace lamp_detail
}  // namespace bolt
