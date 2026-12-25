#include "bolt/backend/read/front/record.hpp"

#include "bolt/backend/read/front/landing.hpp"

namespace bolt::front {

    namespace {

        template <class T> std::size_t held(const std::vector<T>& v) {
            return v.size() * sizeof(T);
        }

    }  // namespace

    void Record::name_cells(std::vector<char>* named) const {
        const auto name = [named](const auto& reads) {
            for (const auto& read : reads) {
                (*named)[static_cast<std::size_t>(read.cell)] = 1;
            }
        };
        name(rows);
        name(faces);
        name(scattered);
    }

    void Record::clear() {
        lines.clear();
        runs.clear();
        steps.clear();
        light.clear();
        rows.clear();
        weights.clear();
        faces.clear();
        crossings.clear();
        unknown.clear();
        scattered.clear();
        terms.clear();
        receivers.clear();
    }

    std::size_t Record::bytes() const {
        return held(lines) + held(runs) + held(steps) + held(light) + held(rows) + held(weights) + held(faces) +
               held(crossings) + held(unknown) + held(scattered) + held(terms) + held(receivers);
    }

    void Landing::clear() {
        path.clear();
        events.clear();
        slots.clear();
        lobe_sky.clear();
        undecided.clear();
        questions.clear();
        first_event.clear();
        first_question.clear();
    }

    std::size_t Landing::bytes() const {
        return path.bytes() + held(events) + held(slots) + held(lobe_sky) + held(undecided) + held(questions) +
               held(first_event) + held(first_question);
    }

}  // namespace bolt::front
