// The walk that the first half's steps have in common (docs/read_halves.md 4a, 4b): a path from cell to cell until it
// ends or an event ends it, with the light it meets and the rows the cells write noted in a record. A camera line on
// its way to its events, the continued lines of Ray and those of Flight are each a walk.
#pragma once

#include <optional>
#include <vector>

#include "../direction_view.hpp"
#include "../line_keys.hpp"
#include "bolt/backend/read/front/ask.hpp"

namespace bolt::front {

    using namespace line_keys;

    // A path on its way.
    struct World::Packet {
        // EMPTY: in the empty space from `point` (`cell` is the one it has just left, or -1); ENTER: entering `cell`
        // by `face` at `st`; INSIDE: starting inside `cell`; LEAVE: leaving the event `handle` of `cell`.
        enum class At { EMPTY, ENTER, INSIDE, LEAVE } at = At::EMPTY;
        Vec3 point{}, direction{};
        int cell = -1, face = -1;
        Vec2 st;
        Handle handle;
        Colour weight{1.0, 1.0, 1.0};
        std::uint64_t key = 0;
        int events = 0, steps = 0;
        // The run it branched from and what its share of that run is over.
        int from = -1;
        Real divisor = 1.0;
        // Its share of the camera line, no control counted, and the gain of the sharp branches drawn on its way.
        Real share = 1.0, branch_gain = 1.0;
        // The event it left took the sources' light by connection, or by the maps, and nothing has turned it since;
        // the part of a surface emitter's hit that is still its own.
        bool connected = false, mapped_taken = false;
        Real hit_share = 1.0;
        // By place: the density of the line's direction and where it left; the lamp it hits says the share. Negative:
        // `hit_share` does.
        Real hit_density = -1.0;
        Vec3 hit_from{};
        // A lobe's lattice has gone on whole before.
        bool lattice_spent = false;
        // A continued line (of the lattice of a camera event); its first crossing is still to come.
        bool continued = false, crossing_ahead = false;
        // The camera's map met nothing: the line leaves every region.
        bool leaves = false;
        // Its place in the raster of its lattice's directions, or -1.
        int direction_sample = -1;
        // Its pixel is still to be cut (first of all), and it goes on beyond the cells that have answered for its area.
        bool to_cut = false, past_cut = false;
        // What its run is marked with (Run::marks).
        std::uint8_t marks = 0;
    };

    // The question a cell put while it answered (Receiver::project).
    struct CellQuestion {
        int chart = -1;
        Vec3 point{}, away{};
        Colour carried{};
        std::vector<WideTerm> law;
    };

    // A cell writes its row straight into the record. Its question is kept where one is wanted; the answer is no, so
    // that the row is written too.
    class RowNotes : public bolt::Receiver {
    public:
        explicit RowNotes(std::vector<Weight>* out, CellQuestion* question = nullptr)
            : out_(out), question_(question) {}
        void add(const Unknown& unknown, Colour weight) override {
            if (out_ != nullptr) {
                out_->push_back(Weight::of(unknown, weight));
            }
        }

        bool project(int chart, Vec3 x, Vec3 away, Colour carried, std::span<const WideTerm> law) override {
            if (question_ != nullptr) {
                question_->chart = chart;
                question_->point = x;
                question_->away = away;
                question_->carried = carried;
                question_->law.assign(law.begin(), law.end());
            }
            return false;
        }

    private:
        std::vector<Weight>* out_;
        CellQuestion* question_;
    };

    inline bool is_zero(Colour c) {
        return c.x == 0 && c.y == 0 && c.z == 0;
    }

    // The lines of one camera line, from its start or from its events: what both steps have in common.
    class World::Walk {
    protected:
        Walk(const World& world, Record& record, ReadStats& stats) : w_(world), out_(record), st_(stats) {}
        virtual ~Walk() = default;

        // Follows what is on the stack.
        void run();
        // The pixel of the line is asked for as an area: what it leaves to the line and where that goes on stand in
        // `p`.
        virtual void cut(Packet&) {}
        // An event: whether the path goes on in `p`. `row`: where its row begins among the weights.
        virtual bool event(Packet& p, const Line& line, const Answer& a, std::uint32_t row) = 0;
        // A cell has answered the line and written the weights from `first` on for it.
        virtual void wrote(const Packet&, const Answer&, std::uint32_t) {}
        // Sees to the light of a slot that the line it sends does not keep.
        virtual void open_slot(const Packet& p, const Event& e, const GoesOn& g, std::uint64_t key, Real floor) = 0;

        const UnifiedCell& cell(int i) const { return w_.in_.cells ? w_.in_.cells(i) : w_.carrier_.cell(i); }
        bool known(int i) const { return w_.in_.known == nullptr || (*w_.in_.known)[static_cast<std::size_t>(i)] != 0; }
        Real uniform(const Packet& p, std::uint64_t purpose) const {
            return keyed_uniform(stream_, sample_, p.key, purpose);
        }

        void follow(Packet p);
        // Through the empty space to the next region; false: the line has left the scene and is done.
        bool cross_empty(Packet& p, int view_index);
        // Ends at the faces of a cell that is only its bins.
        virtual void end_on_face(const Packet& p, const Line& line);
        // Through a cell to its face and what lies across it.
        void pass(Packet& p, const Line& line, const Answer& a);
        // The sharp branches that go on, pushed; the least density their slots were parted by is given back.
        Real branch(const Packet& p, const Line& line, const Answer& a, const Event& e);
        Packet slot(const Packet& p, const Line& line, const Answer& a, const Event& e, const GoesOn& g, Real& floor);
        bool survives(Packet& child);
        // The light an event itself sends to the line.
        void own_light(const Packet& p, const Answer& a, Part part);

        // Whether the light a cell gives the line is the line's to count (formulation 9.3.1): not where the event it
        // left took that source's light itself.
        bool counts_light(const Packet& p, int i) const {
            return !(p.connected && static_cast<bool>(cell(i).source.toward)) &&
                   !(p.mapped_taken && w_.lamps_.mapped(i));
        }

        // What the line keeps of a lamp it hits in cell i, where a connection took the rest at the event it left.
        Real hit_share(const Packet& p, int i) const {
            return !w_.lamps_.shared(i) ? Real(1)
                   : p.hit_density >= 0 ? w_.lamps_.kept(i, p.hit_from, p.hit_density)
                                        : p.hit_share;
        }

        void step(Step::Kind kind, std::size_t at, Part part = Part::NONE) {
            out_.steps.push_back({kind, part, static_cast<std::uint32_t>(at)});
        }
        // A light of zero changes no sum and is not noted.
        void light(Colour c, Part part = Part::NONE) {
            if (!is_zero(c)) {
                step(Step::Kind::LIGHT, out_.light.size(), part);
                out_.light.push_back(c);
            }
        }
        void unknown(Colour weight) {
            step(Step::Kind::UNKNOWN, out_.unknown.size());
            out_.unknown.push_back(weight);
        }
        // `count` weights of the row the last answer wrote, from `first` on, to be read.
        void row(int i, std::size_t first, std::size_t count, Row::Kind kind, Vec3 point) {
            if (count > 0) {
                step(Step::Kind::ROW, out_.rows.size());
                out_.rows.push_back(
                    {i, static_cast<std::uint32_t>(first), static_cast<std::int32_t>(count), kind, point});
            }
        }
        // The crossing of a face at `st` along `direction` (the cell's frame): the entry whose light the control reads.
        void crossing(const Packet& p, int i, int face, Vec2 st, Vec3 direction, bool incoming);

        const World& w_;
        Record& out_;
        ReadStats& st_;
        std::uint64_t stream_ = 0, sample_ = 0;
        std::optional<std::uint64_t> entry_hint_;
        std::vector<Packet> stack_;
        DirectionView view_;
        // Where the question of the cell in hand is kept, or none.
        CellQuestion* question_ = nullptr;
        // The cells that have answered for the area the line stands in: it passes them.
        std::vector<int> passed_;
        // The run in hand.
        int run_ = -1;
        bool random_ = false;
        // Where the path last left a cell by a face into the empty space (-1: it did not).
        int left_by_ = -1;
        Vec2 left_at_{};
    };

}  // namespace bolt::front
