// The abilities of a unified cell (docs/implementation/unified_cell.md 5.1): a flag exists only
// where a short cut across the cell's boundary equals the general path. Every stage
// that uses a short cut has an identity that it equals the general path and runs the
// general path where the flag is absent. A flag with data says its data's form here;
// the data is valid when the flag is set.
#pragma once
#include <span>

#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <vector>

#include "bolt/unified/lent_triangles.hpp"
#include "bolt/unified/ray_part.hpp"

namespace bolt {

    enum class Ability {
        // The content is triangles, lent with their pose.
        LENDS_TRIANGLES,
        // The source has an analytic description (flat polygons of uniform radiance).
        ANALYTIC_SOURCE,
        // The response at an event has an analytic description.
        ANALYTIC_KERNEL,
        // The cell is empty: its operator is geometry alone (the table of section 4).
        EMPTY,
        // Private unknowns stay in the solve.
        PRIVATE_UNKNOWNS,
        // The source has a field part.
        SOURCE_FIELD,
        // The cell is a source only.
        SOURCE_ONLY,
        // A line the cell does not meet leaves its region as it entered: its weight and
        // direction unchanged, nothing taken off it, no crossing but its two faces (a pass
        // that is the identity where the cell is not met). A stage may then cross the cell
        // without asking it (the pencil's map across cells that lend); without the flag the
        // cell is a MEETING AT ITS FACE and answers the line itself.
        PASSES_UNCHANGED,
        // Every line goes on straight through the cell with a part of its weight, which `RayPart::transmit` takes of a
        // segment too, whatever else becomes of it: many things that answer as one (docs/cells.md, "The group").
        PASSES_IN_PART,
        // Some pieces of the content are PERFECT FLAT MIRRORS (a plane, one reflected line with
        // no spread and the weight of its reflectance): `Abilities::mirrors` lists them. A stage
        // that carries a regular pencil of lines may then lay what the mirror reflects by the
        // IMAGE pencil (the pencil's image across the plane is a regular pencil too) instead of
        // by the reflected lines one by one; without the flag the cell answers every line.
        FLAT_MIRRORS,
        // Some events are CERTIFIED DIFFUSE SURFACE POINTS: `Abilities::diffuse_point` says, by an
        // event's handle, that the event is one opaque Lambert surface by the field and nothing else
        // (the stronger form of ANALYTIC_KERNEL, for a read-out that computes the incident integral once
        // at surface points and interpolates it among the points of one surface). Without the flag a stage
        // never asks; an event the callback answers with nothing carries no promise.
        DIFFUSE_SURFACE_POINT,
        // All met sides of the lent triangles are opaque, purely diffuse by the
        // field with the side's normal and constant albedo per triangle. Their
        // reflected radiance is direction independent; a RADIANCE row on that
        // side reads reflection alone. Surface emission remains separate, even
        // if the side also reflects. No medium or other scattering support.
        // This certifies the response law, NOT spatially constant illumination.
        DIFFUSE_SUPPORT,
        // PRIVATE emission may leave by the private exit block before any interaction.
        // The KEPT block contains unturned transit. Uniform diffuse rows publish
        // scattered_arrival, scattered_slopes, and flight_exit_delta if tagged.
        FLIGHT_PARTITION,
        SURFACE_CUBATURE,
        // The transmittance of a straight segment between fixed ends does not depend on the key of the line that asks
        // (no draw decides whether a surface in the cell stops it): the same answer at every repetition.
        FIXED_TRANSMISSION,
    };

    // A perfect flat mirror piece (the cell's frame): the triangle, the weight (a channel
    // each) the reflected line carries, and the cell's key of it (the key of a Visibility
    // record). It reflects on the side its corners run counter-clockwise on, and on the other where it is two-sided.
    struct FlatMirror {
        std::array<Vec3, 3> p;
        Colour reflectance{};
        std::uint64_t key = 0;
        bool two_sided = false;
    };

    // An emitter described: a flat polygon of uniform radiance (the cell's frame).
    struct AnalyticEmitter {
        // Its vertices, counter-clockwise about `normal`.
        std::vector<Vec3> vertices;
        Vec3 normal{};
        // The radiance it emits toward the side its normal looks to.
        Colour radiance{};
        // The surface covers a share of itself alone and emits that share of the radiance: it is not even.
        bool covered = false;
    };

    // The certificate of a diffuse surface point (Ability::DIFFUSE_SURFACE_POINT). The vectors are unit
    // vectors of the cell's frame toward the side met. THE GUARANTEE: at a certified event the field law's
    // TRUE sampling measure is
    //     reflectance / pi x max(0, law_normal . omega) x 1[geometric_normal . omega > 0] dOmega,
    // NOT renormalised after the cut, the same for every direction the event is seen from on that side
    // (here the two normals are one vector: a certificate is given only where they are); where
    // `RayPart::density` is known its value is that; and the event's answer has `lines == 0`, no `value`
    // and `segment_row_items == 0`. What the event reads is `reflectance / pi x E`, E the integral of the
    // arriving radiance against that measure's angular part; E is the field law's incident term only
    // (emission, direct connections and maps are the read's own and are not in it). `reflectance` is the
    // dimensionless albedo rho (pi belongs to the kernel), a channel may be 0: the reader multiplies by the
    // query point's own albedo once and never divides. `surface` (>= 0) numbers the connected surface the
    // point is on (one side, one material, connected through the edges of its fragments): unique in the
    // cell and valid while the cell's build is, never a patch index; `side` is the Visibility record's
    // (+1 front, -1 back); `point` is the event's point.
    struct DiffuseSurfacePoint {
        int surface = -1;
        int chart = -1;
        int side = 1;
        Vec3 point{};
        Vec3 geometric_normal{};
        Vec3 law_normal{};
        Colour reflectance{};
    };

    // The normal (the cell's frame) about which the `kernel` of a surface's event takes its cosine: the kernel is 0
    // below its plane and below that of the geometric normal. `lambert`: it is in proportion to that cosine and to
    // nothing else. Zero: the cell does not say.
    struct EventLaw {
        Vec3 normal{};
        bool lambert = false;
    };

    // A sample of a spatial observation, not a ray or a primitive. The cell supplies
    // incident irradiance before applying the query material. Chart IDs are opaque.
    struct SurfaceDatum {
        Vec3 position;
        Real area;
        Colour irradiance;
        // The patch, for the projection by direction; else the arriving state the irradiance is of.
        int support_key = -1;
    };
    struct SurfaceMetric {
        std::array<std::vector<std::pair<Real, Real>>, 3> coordinates{};
        Vec3 lattice(Vec3 point, Real step) const {
            Real out[3];
            for (int k = 0; k < 3; ++k) {
                const auto& v = coordinates[k];
                const Real x = point[k];
                if (v.size() < 2) {
                    out[k] = x / step;
                    continue;
                }
                size_t j = 1;
                while (j + 1 < v.size() && v[j].first < x)
                    ++j;
                const auto [a, b] = v[j - 1];
                const auto [c, d] = v[j];
                out[k] = b + (x - a) * ((d - b) / (c - a));
            }
            return {out[0], out[1], out[2]};
        }
    };
    struct SurfaceChart {
        int id;
        Real pitch;
        std::vector<SurfaceDatum> points;
        // A single uniform arrival term, followed only by its optional slopes,
        // can be evaluated on this chart at the actual event position. Negative
        // keys -1-j refer to whole reflected radiance on a diffuse leaving row j.
        std::vector<int> arrivals;
        // Optional monotone chart coordinates for a planar sheet. Knots define
        // the basis only; integration, derivatives and affine fits stay physical.
        SurfaceMetric metric{};
        Vec3 map(Vec3 x) const { return metric.lattice(x, pitch); }
    };
    // What the charts of a cell's surfaces are cut from, by patch: its chart (-1: none), its surface, whether nothing
    // can ever light it; and the patches beside it, a list one after another.
    struct ChartPatches {
        std::vector<int> chart, surface, first{0}, beside;
        std::vector<char> dark;
    };
    struct Abilities {
        // The set flags, one bit an Ability.
        std::uint32_t flags = 0;
        // LENDS_TRIANGLES: the triangles.
        LentTriangles triangles;
        // FLAT_MIRRORS: the perfect flat mirror pieces.
        std::vector<FlatMirror> mirrors;
        // ANALYTIC_SOURCE: the emitters (their number is Source::analytic_count).
        std::vector<AnalyticEmitter> emitters;
        // ANALYTIC_KERNEL: the response at an event is a Lambert law of this albedo (a
        // channel each), by the event's handle.
        std::function<Colour(const Handle&)> albedo;
        // DIFFUSE_SURFACE_POINT: the certificate of the event of this handle, or nothing where the cell
        // gives none (never inferred by the asker from `density`, from `lines == 0` or from the normals).
        std::function<std::optional<DiffuseSurfacePoint>(const Handle&)> diffuse_point;
        // By the event's handle. Empty: the cell never says.
        std::function<EventLaw(const Handle&)> law;

        // DIFFUSE_SUPPORT only, indexed in the public triangles array.
        std::vector<Colour> diffuse_albedo;

        // Remove the projected incidence of the line tail before limiting slopes.
        // Arguments: flux by first private set; copy of the post-first arrival and slopes.
        std::function<void(std::span<const Colour>, std::vector<Colour>&, std::vector<Colour>&)> separate_tail;
        // Convert the complementary *leaving* flux, not incident flux, to radiance.
        std::function<std::vector<Colour>(std::span<const Colour>)> directional_landed;
        // Arriving and leaving light by direction, joined across the patches of a chart. The last as below: such a
        // state takes no part, in its own direction only, and a query that asks for a direction no patch about the
        // point knows is answered no.
        std::function<DirectionalProjection(std::span<const Colour>, std::span<const Colour>, std::span<const char>)>
            project_directions;
        // Immutable arrival, slopes and diffuse exit mean: public PRODUCTs only. The last, by arriving state, 1 where
        // the arrival is not known: such a patch takes no part, neither in a point nor in the spacing nor in the
        // metric (empty: all are known).
        std::function<std::vector<SurfaceChart>(const std::vector<Colour>&, const std::vector<Colour>&,
                                                const std::vector<Colour>&, const std::vector<char>&)>
            surface_cubature;
        // The charts whose coordinates a dark strip stretches, at the given physical spacing of nodes, each by its id
        // and its metric (the one the chart's own cubature uses); a chart with no such strip is not in the list.
        std::function<std::vector<std::pair<int, SurfaceMetric>>(Real)> receiver_barriers;
        // For another realisation of the charts.
        std::function<ChartPatches()> chart_patches;

        bool has(Ability a) const { return (flags >> static_cast<unsigned>(a)) & 1u; }
        void set(Ability a) { flags |= 1u << static_cast<unsigned>(a); }
        void clear(Ability a) { flags &= ~(1u << static_cast<unsigned>(a)); }
    };

}  // namespace bolt
