// The light that no line of a read finds, from where the frame's own lines of it landed (docs/gaze.md 8).
#include <algorithm>

#include "bolt/backend/gaze/gaze.hpp"
#include "in_parallel.hpp"

namespace bolt::gaze {

    UnfoundDeposits unfound_deposits(const Carrier& carrier, const Handed& handed, const Frame& frame) {
        const Sources& sources = frame.sources;
        UnfoundDeposits all;
        if (frame.unfound_directions < 1) {
            return all;
        }
        const EntryNumbering& numbering = handed.scene.numbering;
        // Joined in the order of the lines, whatever the threads.
        constexpr std::size_t BLOCK = 16;
        std::vector<UnfoundDeposits> parts((sources.unfound.size() + BLOCK - 1) / BLOCK);
        in_parallel(parts.size(), [&](std::size_t part) {
            for (std::size_t k = part * BLOCK; k < std::min(sources.unfound.size(), (part + 1) * BLOCK); ++k) {
                const UnfoundLanding& landing = sources.unfound[k];
                if (landing.lines == 4) {
                    lay_beam(carrier, numbering, landing.at, landing.power, &parts[part]);
                } else {
                    lay_line(carrier, numbering, landing.at[0], landing.power, &parts[part]);
                }
            }
        });
        for (const auto& [port, flux] : sources.unfound_entered) {
            const std::vector<int>& in = numbering.in_global[static_cast<std::size_t>(port.cell)];
            all.entered.emplace_back(in.at(static_cast<std::size_t>(port.entry)), flux);
        }
        for (UnfoundDeposits& part : parts) {
            all.append(std::move(part));
        }
        return all;
    }

    std::unique_ptr<Unfound> unfound_light(const Carrier& carrier, const Handed& handed, const Frame& frame) {
        const UnfoundDeposits all = unfound_deposits(carrier, handed, frame);
        return all.empty() ? nullptr
                           : unfound_of(carrier, handed.scene, handed.solution, all, frame.unfound_directions);
    }

}  // namespace bolt::gaze
