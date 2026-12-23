#include "world_sky.hpp"

namespace bolt::gaze {

    namespace {

        class Discard : public Receiver {
        public:
            void add(const Unknown&, Colour) override {}
        };

    }  // namespace

    SkyFound::SkyFound(const Carrier& carrier) {
        for (int c = 0; c < carrier.count(); ++c) {
            if (carrier.cell(c).abilities.has(Ability::EMPTY)) {
                empty_ = &carrier.cell(c);
            }
        }
    }

    Colour SkyFound::operator()(Vec3 d) const {
        if (empty_ == nullptr) {
            return {};
        }
        const Vec3 own = empty_->placement.to_local_direction(d);
        if (empty_->source.sky) {
            return empty_->source.sky(own);
        }
        // A space with sources without extent answers a line with those that have a width too: they are taken by
        // their own lines and are no part of the sky.
        if (!empty_->rays.present() || !empty_->source.pencils.empty() || !empty_->source.unmapped.empty()) {
            return {};
        }
        Line line;
        line.start = Line::Start::INSIDE;
        line.carries = Line::Carries::RADIANCE;
        line.origin = Real(0.5) * (empty_->source.bounds.box_lo + empty_->source.bounds.box_hi);
        line.direction = own;
        Discard row;
        const Answer a = empty_->rays.answer(line, row);
        return a.kind == Answer::Kind::EMIT ? a.radiance : Colour{};
    }

}  // namespace bolt::gaze
