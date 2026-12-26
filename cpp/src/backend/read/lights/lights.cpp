#include "bolt/backend/read/lights.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "visible_bin.hpp"

namespace bolt {

    using namespace light_maps;

    void LightMaps::index_cost(ReadStats& stats) const {
        stats.index_vertices += support_boxes_.empty() ? 0 : 3 * opaque_support_.size();
        stats.index_boxes += support_boxes_.size();
        stats.index_bytes += support_boxes_.capacity() * sizeof(SupportBox) + sizeof(support_boxes_);
    }

    LightMaps::LightMaps(const Carrier& carrier, const std::vector<ReadLightMap>& maps, bool edge, int patch_split,
                         DirectOptions direct)
        : carrier_(carrier), maps_(static_cast<std::size_t>(carrier.count())),
          edges_(static_cast<std::size_t>(carrier.count())), mapped_(static_cast<std::size_t>(carrier.count()), 0),
          edge_ramp_(edge), patch_split_(std::max(0, patch_split)),
          pencil_base_(static_cast<std::size_t>(carrier.count()), 0), bins_(static_cast<std::size_t>(carrier.count())),
          direct_(direct) {
        direct_.lines = std::max(1, direct_.lines);
        direct_.queries = std::max(1, direct_.queries);
        // SHARE and MARCH read the edge of the pencil's map: its field is made for them too.
        const bool probes = direct_.form == DirectForm::SHARE || direct_.form == DirectForm::MARCH;
        std::size_t support_budget = 0;
        for (const ReadLightMap& m : maps) {
            if (m.cell >= 0 && m.cell < carrier.count() && m.map != nullptr) {
                maps_[static_cast<std::size_t>(m.cell)].push_back(m.map);
                if (edge_ramp_ && direct_.form == DirectForm::RAMP && !m.map->pencil.views.empty()) {
                    const auto& face = m.map->pencil.views.front();
                    support_budget = std::max(support_budget, static_cast<std::size_t>(face.width) * face.height);
                }
            }
        }
        for (int c = 0; c < carrier.count(); ++c) {
            const std::size_t i = static_cast<std::size_t>(c);
            const UnifiedCell& cell = carrier.cell(c);
            if (complete_support_ && cell.geometry.has_region() && !cell.abilities.has(Ability::EMPTY)) {
                const auto& mesh = cell.abilities.triangles;
                const auto room = support_budget - opaque_support_.size() - excluded_.size();
                if (!cell.abilities.has(Ability::LENDS_TRIANGLES) || !cell.abilities.has(Ability::PASSES_UNCHANGED) ||
                    (!mesh.empty() && room == 0)) {
                    complete_support_ = false;
                } else if (mesh.size() > room) {
                    Vec3 low = mesh[0].p[0], high = low;
                    for (const auto& t : mesh) {
                        if (t.cover_varies || t.cover != 1) {
                            complete_support_ = false;
                            break;
                        }
                        for (Vec3 p : t.p) {
                            low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
                            high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
                        }
                    }
                    if (complete_support_) {
                        const Vec3 centre = cell.placement.to_world(0.5 * (low + high));
                        Real radius = 0;
                        for (const auto& t : mesh) {
                            for (Vec3 p : t.p) {
                                const Vec3 d = cell.placement.to_world(p) - centre;
                                radius = std::max(radius, std::hypot(d.x, d.y, d.z));
                            }
                        }
                        excluded_.push_back({centre, radius});
                    }
                } else {
                    for (const auto& t : cell.abilities.triangles) {
                        if (t.cover_varies || t.cover != 1) {
                            complete_support_ = false;
                            break;
                        }
                        opaque_support_.push_back({cell.placement.to_world(t.p[0]), cell.placement.to_world(t.p[1]),
                                                   cell.placement.to_world(t.p[2])});
                    }
                }
            }
            // A source with a REST (the part of an emitter that is no pencil: `emit_rest`, `rest_power`) has light the
            // maps do not carry, and no connection could be made for the rest alone: every light of a source is
            // taken once, so such a cell is not mapped; its connection is the cell's own `toward` (the whole source).
            const bool has_rest =
                static_cast<bool>(cell.source.emit_rest) &&
                (cell.source.rest_power.x > 0.0 || cell.source.rest_power.y > 0.0 || cell.source.rest_power.z > 0.0);
            if (has_rest || cell.source.pencils.empty() || maps_[i].size() != cell.source.pencils.size()) {
                continue;
            }
            bool shapes = true;
            for (std::size_t k = 0; k < maps_[i].size(); ++k) {
                const PencilMap& map = *maps_[i][k];
                const bool parallel = cell.source.pencils[k].shape == SourcePencil::Shape::PARALLEL;
                shapes = shapes && !map.pencil.views.empty() &&
                         (map.pencil.views.front().kind == PencilKind::PARALLEL) == parallel;
            }
            if (shapes) {
                mapped_[i] = 1;
                cells_.push_back(c);
                // The edge field of each PARALLEL map whose pencil declares a width: for every lattice
                // cell the offset to the nearest cell that has a 4-neighbour with another first
                // meeting (the change of lit and shadow for a receiver in it), by two passes of the
                // 8-point sequential distance transform, made once a map.
                edges_[i].resize(maps_[i].size());
                for (std::size_t k = 0; (edge || patch_split_ > 0 || probes) && k < maps_[i].size(); ++k) {
                    const PencilMap& map = *maps_[i][k];
                    const SourcePencil& sp = cell.source.pencils[k];
                    const bool parallel = sp.shape == SourcePencil::Shape::PARALLEL;
                    if (!(parallel ? sp.width > 0.0 : sp.spacing > 0.0)) {
                        continue;
                    }
                    edges_[i][k].resize(map.pencil.views.size());
                    for (std::size_t vw = 0; vw < map.pencil.views.size(); ++vw) {
                        EdgeField& f = edges_[i][k][vw];
                        const PencilView& v = map.pencil.views[vw];
                        f.width = v.width;
                        f.height = v.height;
                        const int w = f.width, h = f.height;
                        // The distance field holds offsets in 16 bits: a lattice wider than that cannot be held.
                        if (w >= 16000 || h >= 16000) {
                            throw std::invalid_argument("light map: a lattice side of 16000 or more");
                        }
                        const std::size_t n = static_cast<std::size_t>(w) * h;
                        const std::int16_t far = 16000;
                        f.dx.assign(n, far);
                        f.dy.assign(n, far);
                        f.partner.assign(n, -1);
                        const auto changes = [&](int x, int y, int ox, int oy) {
                            return surface_changes(v, map.at(vw, x, y), x, y, map.at(vw, ox, oy), ox, oy);
                        };
                        for (int y = 0; y < h; ++y) {
                            for (int x = 0; x < w; ++x) {
                                const int nx[4] = {x - 1, x + 1, x, x}, ny[4] = {y, y, y - 1, y + 1};
                                for (int q = 0; q < 4; ++q) {
                                    if (nx[q] < 0 || nx[q] >= w || ny[q] < 0 || ny[q] >= h) {
                                        continue;
                                    }
                                    if (changes(x, y, nx[q], ny[q])) {
                                        const std::size_t at = static_cast<std::size_t>(y) * w + x;
                                        f.dx[at] = 0;
                                        f.dy[at] = 0;
                                        f.partner[at] = ny[q] * w + nx[q];
                                        break;
                                    }
                                }
                            }
                        }
                        const auto relax = [&](int x, int y, int ox, int oy) {
                            const int sx = x + ox, sy = y + oy;
                            if (sx < 0 || sx >= w || sy < 0 || sy >= h) {
                                return;
                            }
                            const std::size_t from = static_cast<std::size_t>(sy) * w + sx;
                            if (f.dx[from] == far) {
                                return;
                            }
                            const int cx = f.dx[from] + ox, cy = f.dy[from] + oy;
                            const std::size_t at = static_cast<std::size_t>(y) * w + x;
                            const long mine = f.dx[at] == far ? std::numeric_limits<long>::max()
                                                              : static_cast<long>(f.dx[at]) * f.dx[at] +
                                                                    static_cast<long>(f.dy[at]) * f.dy[at];
                            if (static_cast<long>(cx) * cx + static_cast<long>(cy) * cy < mine) {
                                f.dx[at] = static_cast<std::int16_t>(cx);
                                f.dy[at] = static_cast<std::int16_t>(cy);
                                f.partner[at] = f.partner[from];
                            }
                        };
                        for (int y = 0; y < h; ++y) {
                            for (int x = 0; x < w; ++x) {
                                relax(x, y, -1, 0);
                                relax(x, y, 0, -1);
                                relax(x, y, -1, -1);
                                relax(x, y, 1, -1);
                            }
                            for (int x = w - 1; x >= 0; --x) {
                                relax(x, y, 1, 0);
                            }
                        }
                        for (int y = h - 1; y >= 0; --y) {
                            for (int x = w - 1; x >= 0; --x) {
                                relax(x, y, 1, 0);
                                relax(x, y, 0, 1);
                                relax(x, y, -1, 1);
                                relax(x, y, 1, 1);
                            }
                            for (int x = 0; x < w; ++x) {
                                relax(x, y, -1, 0);
                            }
                        }
                    }
                }
                make_bins(cell, bins_[i]);
            }
        }
        // Is the direct light fixed for an event (`fixed_direct`)? A finite emitter may draw another point whatever
        // the first draw gave, so this is decided by the declarations, never by what was observed.
        for (int i = 0; i < carrier.count(); ++i) {
            const UnifiedCell& cell = carrier.cell(i);
            if (!(cell.abilities.has(Ability::EMPTY) || cell.abilities.has(Ability::FIXED_TRANSMISSION))) {
                fixed_direct_ = false;
            }
            if (mapped(i)) {
                for (const SourcePencil& sp : cell.source.pencils) {
                    if (sp.shape != SourcePencil::Shape::PARALLEL) {
                        fixed_direct_ = false;
                    }
                }
            }
        }
        // The sky's beams that the bulk proofs are made for (7.3): a PARALLEL pencil with a width, in the field,
        // whose edge ramp is made.
        sky_index_.resize(static_cast<std::size_t>(carrier.count()));
        for (const int c : cells_) {
            const UnifiedCell& cell = carrier.cell(c);
            auto& index = sky_index_[static_cast<std::size_t>(c)];
            index.assign(cell.source.pencils.size(), -1);
            for (std::size_t k = 0; k < index.size(); ++k) {
                const SourcePencil& sp = cell.source.pencils[k];
                if (edge_ramp_ && sp.shape == SourcePencil::Shape::PARALLEL && sp.width > 0.0 && sp.in_field &&
                    !edges_[static_cast<std::size_t>(c)][k].empty()) {
                    index[k] = static_cast<int>(sky_beams_.size());
                    sky_beams_.push_back({maps_[static_cast<std::size_t>(c)][k], sp.width,
                                          cell.placement.to_world(sp.centre), sp.radius});
                }
            }
        }
        if (complete_support_ && edge_ramp_ && direct_.form == DirectForm::RAMP && opaque_support_.size() >= RUN) {
            const auto reachable = [&](int c) {
                const auto i = static_cast<std::size_t>(c);
                const auto& pencils = carrier.cell(c).source.pencils;
                for (std::size_t k = 0; k < bins_[i].size(); ++k) {
                    if (!bins_[i][k].shaped || pencils[k].shape != SourcePencil::Shape::HEMISPHERE) {
                        continue;
                    }
                    const auto& face = maps_[i][k]->pencil.views.front();
                    if (opaque_support_.size() + excluded_.size() <=
                        static_cast<std::size_t>(face.width) * face.height) {
                        return true;
                    }
                }
                return false;
            };
            if (std::any_of(cells_.begin(), cells_.end(), reachable)) {
                support_boxes_ = support_boxes(opaque_support_);
            }
        }
        if (patch_split_ > 0) {
            for (const int c : cells_) {
                pencil_base_[static_cast<std::size_t>(c)] = pencil_total_;
                pencil_total_ += carrier.cell(c).source.pencils.size();
            }
            shards_ = std::make_unique<PatchShard[]>(PATCH_SHARDS);
        }
    }

}  // namespace bolt
