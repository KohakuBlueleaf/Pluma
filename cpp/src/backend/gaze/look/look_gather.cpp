#include "look_gather.hpp"

#include <algorithm>
#include <cstdint>

#include "bolt/core/keyed.hpp"

namespace bolt::gaze {

    namespace {

        // An out-entry that an entry sees, with the parts found on it: `count` of the size `measure` where they are
        // `even` (the points of an entry stand for equal parts, but those a direction on a square's border divides).
        struct Term {
            Port out;
            int count = 0;
            Real measure = 0;
            bool even = true;
        };

        // The terms of one entry by out-entry: open addressing, emptied by a new stamp.
        class Terms {
        public:
            explicit Terms(std::size_t most) {
                std::size_t size = 4;
                while (size < 2 * most) {
                    size *= 2;
                }
                places_.resize(size);
            }
            void clear() {
                ++stamp_;
                terms_.clear();
            }
            void add(Port out, Real measure, int count) {
                const std::uint64_t key = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(out.cell)) << 32) |
                                          static_cast<std::uint32_t>(out.entry);
                std::size_t at = static_cast<std::size_t>(mix64(key)) & (places_.size() - 1);
                while (places_[at].stamp == stamp_ && terms_[places_[at].term].out != out) {
                    at = (at + 1) & (places_.size() - 1);
                }
                if (places_[at].stamp != stamp_) {
                    places_[at] = {stamp_, terms_.size()};
                    terms_.push_back({out, 0, measure, true});
                }
                Term& t = terms_[places_[at].term];
                t.count += count;
                t.even = t.even && t.measure == measure;
            }
            std::vector<Term>& terms() { return terms_; }

        private:
            struct Place {
                std::uint64_t stamp = 0;
                std::size_t term = 0;
            };
            std::vector<Place> places_;
            std::vector<Term> terms_;
            std::uint64_t stamp_ = 0;
        };

    }  // namespace

    void gather(const std::vector<MeasureFound>& found, std::vector<Relation>* relations) {
        // The finds of each entry together, by counting.
        std::vector<std::size_t> first(relations->size() + 1, 0);
        for (const MeasureFound& f : found) {
            ++first[static_cast<std::size_t>(f.slot) + 1];
        }
        std::size_t most = 0;
        for (std::size_t k = 1; k < first.size(); ++k) {
            most = std::max(most, first[k]);
            first[k] += first[k - 1];
        }
        std::vector<std::size_t> next(first.begin(), first.end() - 1);
        std::vector<const MeasureFound*> placed(found.size());
        for (const MeasureFound& f : found) {
            placed[next[static_cast<std::size_t>(f.slot)]++] = &f;
        }
        Terms terms(most);
        std::vector<Real> parts;
        for (std::size_t slot = 0; slot < relations->size(); ++slot) {
            terms.clear();
            for (std::size_t k = first[slot]; k < first[slot + 1]; ++k) {
                terms.add(placed[k]->out, placed[k]->measure, placed[k]->count);
            }
            std::vector<Term>& all = terms.terms();
            std::sort(all.begin(), all.end(), [](const Term& a, const Term& b) { return a.out < b.out; });
            std::vector<Seen>& seen = (*relations)[slot].seen;
            seen.reserve(all.size());
            for (const Term& t : all) {
                Real sum = 0;
                if (t.even) {
                    for (int n = 0; n < t.count; ++n) {
                        sum += t.measure;
                    }
                } else {
                    // Added from the smallest on, so that the sum is one whatever their order was.
                    parts.clear();
                    for (std::size_t k = first[slot]; k < first[slot + 1]; ++k) {
                        if (placed[k]->out == t.out) {
                            parts.insert(parts.end(), static_cast<std::size_t>(placed[k]->count), placed[k]->measure);
                        }
                    }
                    std::sort(parts.begin(), parts.end());
                    for (const Real part : parts) {
                        sum += part;
                    }
                }
                seen.push_back({t.out, sum});
            }
        }
    }

}  // namespace bolt::gaze
