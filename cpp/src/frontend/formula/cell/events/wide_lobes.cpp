#include "wide_lobes.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <utility>

#include "bolt/core/numerics.hpp"

namespace bolt::detail {

    namespace {

        std::uint64_t next_serial() {
            static std::atomic<std::uint64_t> next{1};
            return next++;
        }

    }  // namespace

    WideLobes::WideLobes(RayPart base, LobeBudgetFn lobe, LobeKernelFn lobe_kernel, WholeLineFn whole_line)
        : base_(std::move(base)), lobe_(std::move(lobe)), lobe_kernel_(std::move(lobe_kernel)),
          whole_line_(std::move(whole_line)), serial_(next_serial()) {
    }

    std::vector<int> WideLobes::lines_of(const Handle& h, int n, const std::vector<int>& density) const {
        std::vector<int> wide;
        for (const int t : density) {
            if (!narrow(h, t)) {
                wide.push_back(t);
            }
        }
        if (wide.size() > 1 && lobe_) {
            Colour budget{};
            std::vector<LineDraw> draws;
            std::vector<Colour> raw;
            const std::vector<Vec2> numbers{Vec2{0.5, 0.5}};
            if (lobe_(h, n, numbers, &budget, &draws, &raw, nullptr, 0) &&
                !(budget.x > 0.0 || budget.y > 0.0 || budget.z > 0.0)) {
                wide.erase(std::remove(wide.begin(), wide.end(), n), wide.end());
            }
        }
        return wide;
    }

    void WideLobes::set_shares(const Handle& h, int n, WideLines* wide) const {
        const std::size_t count = wide->lines.size();
        wide->shares.assign(count, count > 0 ? Real(1) / static_cast<Real>(count) : Real(0));
        wide->whole = false;
        if (count < 2 || !lobe_ || !lobe_kernel_) {
            return;
        }
        const std::vector<Vec2> numbers{Vec2{0.5, 0.5}};
        std::vector<Real> budgets;
        Real sum = 0;
        for (const int t : wide->lines) {
            Colour budget{};
            std::vector<LineDraw> draws;
            std::vector<Colour> raw;
            LobeKernel there;
            if (!lobe_(h, t, numbers, &budget, &draws, &raw, nullptr, 0) ||
                (t != n && !lobe_kernel_(h, t, draws.front().direction, &there))) {
                return;
            }
            budgets.push_back((budget.x + budget.y + budget.z) / 3);
            sum += budgets.back();
        }
        if (!(sum > 0)) {
            return;
        }
        LineDraw one;
        if (wide->lines.front() == 0 && wide->lines.back() == n && whole_line_ &&
            whole_line_(h, numbers.front(), &one)) {
            wide->whole = true;
            budgets.front() += budgets.back();
            budgets.back() = 0;
        }
        for (std::size_t k = 0; k < count; ++k) {
            wide->shares[k] = budgets[k] / sum;
        }
    }

    const WideLines& WideLobes::of(const Handle& h) const {
        struct Memo {
            std::uint64_t serial = 0;  // 0: empty
            std::array<std::uint64_t, 4> word{};
            int lines = 0;
            std::uint32_t narrow = 0;
            std::array<Real, 4> numbers{};
            WideLines wide;
        };
        static thread_local Memo memo;
        const Numerics& n = numerics();
        const std::array<Real, 4> numbers{n.shading_raise_fraction, n.shading_raise_height, n.shading_bend_cosine,
                                          n.rough_alpha_min};
        if (memo.serial != serial_ || memo.word != h.word || memo.lines != h.lines || memo.narrow != h.narrow ||
            memo.numbers != numbers) {
            memo.serial = 0;
            memo.wide.lines = lines_of(h, h.lines, split_law(base_, h, h.lines).density);
            set_shares(h, h.lines, &memo.wide);
            memo.word = h.word;
            memo.lines = h.lines;
            memo.narrow = h.narrow;
            memo.numbers = numbers;
            memo.serial = serial_;
        }
        return memo.wide;
    }

    WideResponse WideLobes::response(const Handle& h, const Toward& to) const {
        WideResponse out;
        out.k = base_.kernel(h, to);
        const int n = h.lines;
        if (h.collision || n <= 0) {
            return out;
        }
        const WideLines& drawn = of(h);
        const std::vector<int>& wide = drawn.lines;
        out.lobes = static_cast<int>(wide.size());
        if (wide.size() == 1 && wide.front() == n) {
            return out;
        }
        const Vec3 w = out.k.leaving.direction;
        // (the line n, where it is drawn, is the base's term; where it stands for nothing it is not in `wide`
        // and the lobes alone are the response)
        const bool field_line = wide.back() == n;
        Colour value = field_line ? out.k.value : Colour{};
        Real density = field_line ? drawn.shares.back() * out.k.density : Real(0.0);
        for (std::size_t j = 0; j < wide.size(); ++j) {
            const int t = wide[j];
            if (t == n) {
                continue;
            }
            LobeKernel lobe;
            if (!lobe_kernel_ || !lobe_kernel_(h, t, w, &lobe)) {
                out.complete = false;
                continue;
            }
            value = value + lobe.value;
            density += drawn.shares[j] * lobe.density;
        }
        out.k.value = value;
        out.k.density = density;
        return out;
    }

}  // namespace bolt::detail
