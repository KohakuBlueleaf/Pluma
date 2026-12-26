// The light of many lines on the unknowns of one cell, summed without loss.
#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

#include "bolt/backend/gaze/sources.hpp"
#include "../sources/lines/light_line.hpp"

namespace bolt::gaze {

    // The light of many lines on the unknowns of one cell, summed without loss: `kept` is what the additions
    // rounded off.
    class CellSums {
    public:
        CellSums(const Asset& asset, CellSource* at) : asset_(asset), at_(at) {}

        // Makes the places of what is laid as this is. After it `add` may run on several threads, one for each unknown.
        void open(const Laid& laid) {
            const auto count = static_cast<std::size_t>(count_of(laid));
            if (laid.unknown.set.kind == SetKind::PRIVATE) {
                std::vector<std::vector<Colour>> CellSource::* const which = sets_of(laid);
                (at_->*which).resize(asset_.broad.sets.size());
                (kept_.*which).resize(asset_.broad.sets.size());
            }
            place(at_, laid).resize(count);
            place(&kept_, laid).resize(count);
            if (onward(laid)) {
                at_->onward.resize(count);
                kept_.onward.resize(count);
            }
        }
        void add(const Laid& laid) {
            const auto k = static_cast<std::size_t>(laid.unknown.index);
            add(&place(at_, laid).at(k), &place(&kept_, laid).at(k), laid.flux);
            if (onward(laid)) {
                add(&at_->onward.at(k), &kept_.onward.at(k), laid.flux);
            }
        }

        void finish() {
            fold(&at_->in, kept_.in);
            fold(&at_->onward, kept_.onward);
            fold(&at_->out, kept_.out);
            fold(&at_->met, kept_.met);
            for (std::size_t s = 0; s < kept_.sets.size(); ++s) {
                fold(&at_->sets[s], kept_.sets[s]);
            }
            for (std::size_t s = 0; s < kept_.incident.size(); ++s) {
                fold(&at_->incident[s], kept_.incident[s]);
            }
        }

    private:
        static void add(Colour* sum, Colour* rest, const Colour& c) {
            add(&sum->x, &rest->x, c.x);
            add(&sum->y, &rest->y, c.y);
            add(&sum->z, &rest->z, c.z);
        }
        static void add(Real* sum, Real* kept, Real x) {
            const Real t = *sum + x;
            *kept += std::abs(*sum) >= std::abs(x) ? (*sum - t) + x : (x - t) + *sum;
            *sum = t;
        }
        static bool lands(const Laid& laid) { return laid.as == Laid::As::LAID; }
        static bool onward(const Laid& laid) { return lands(laid) && laid.unknown.set.kind == SetKind::IN; }
        static std::vector<std::vector<Colour>> CellSource::* sets_of(const Laid& laid) {
            return lands(laid) ? &CellSource::sets : &CellSource::incident;
        }
        static std::vector<Colour>& place(CellSource* in, const Laid& laid) {
            const SetKind kind = laid.unknown.set.kind;
            if (laid.as == Laid::As::CROSSED) {
                return in->met;
            }
            if (kind == SetKind::PRIVATE) {
                return (in->*sets_of(laid)).at(static_cast<std::size_t>(laid.unknown.set.index));
            }
            if (lands(laid) && (kind == SetKind::IN || kind == SetKind::OUT)) {
                return kind == SetKind::IN ? in->in : in->out;
            }
            throw std::logic_error("gaze: a source is laid on an entry or a private unknown");
        }
        int count_of(const Laid& laid) const {
            const SetKind kind = laid.unknown.set.kind;
            return laid.as == Laid::As::CROSSED || kind == SetKind::IN ? asset_.entries.in_count()
                   : kind == SetKind::OUT
                       ? asset_.entries.out_count()
                       : asset_.broad.sets.at(static_cast<std::size_t>(laid.unknown.set.index)).count;
        }
        static void fold(std::vector<Colour>* sums, const std::vector<Colour>& kept) {
            for (std::size_t k = 0; k < kept.size(); ++k) {
                (*sums)[k] = (*sums)[k] + kept[k];
            }
        }

        const Asset& asset_;
        CellSource* at_;
        CellSource kept_;
    };

}  // namespace bolt::gaze
