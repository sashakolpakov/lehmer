// Integer interval certificate for the plane bases (1/q, 1/q^2).
// Build with c++ -std=c++17 -O3; run without arguments for the full band.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using Integer = std::int64_t;
constexpr Integer scale = 100000000;
constexpr int columns = 410;
constexpr int rows = 8128;
constexpr int words_per_column = rows / 64;
constexpr int max_depth = 20;
constexpr Integer margin = 1;

Integer floor_div(Integer a, Integer b) {
    return a >= 0 ? a / b : -((-a + b - 1) / b);
}

Integer ceil_div(Integer a, Integer b) {
    return -floor_div(-a, b);
}

struct Interval {
    Integer lo;
    Integer hi;
};

Interval multiply(Interval x, Interval q) {
    const Integer lo = x.lo * (x.lo < 0 ? q.hi : q.lo);
    const Integer hi = x.hi * (x.hi < 0 ? q.lo : q.hi);
    return {floor_div(lo, scale), ceil_div(hi, scale)};
}

struct Box {
    Interval x;
    Interval y;
};

Interval cells(Interval center, Integer radius, Integer extent, int count) {
    return {std::max<Integer>(0, ceil_div((center.hi - radius + extent) * count, 2 * extent)),
            std::min<Integer>(count, floor_div((center.lo + radius + extent) * count, 2 * extent))};
}

class Grid {
    std::vector<std::uint64_t> uncovered;

public:
    Grid() : uncovered(columns * words_per_column, ~std::uint64_t(0)) {}

    void include(Box center, Integer radius_x, Integer radius_y, Integer extent_x, Integer extent_y) {
        const Interval x = cells(center.x, radius_x, extent_x, columns);
        if (x.lo >= x.hi) return;
        const Interval y = cells(center.y, radius_y, extent_y, rows);
        if (y.lo >= y.hi) return;
        const int first = y.lo / 64;
        const int last = (y.hi - 1) / 64;
        for (int k = first; k <= last; ++k) {
            auto mask = ~std::uint64_t(0);
            if (k == first) mask <<= y.lo % 64;
            if (k == last) mask &= ~std::uint64_t(0) >> (63 - (y.hi - 1) % 64);
            for (int i = x.lo; i < x.hi; ++i) {
                uncovered[i * words_per_column + k] &= ~mask;
            }
        }
    }

    bool complete() const {
        return std::all_of(uncovered.begin(), uncovered.end(), [](auto word) { return word == 0; });
    }
};

int cover(Interval q, Integer extent_x, Integer extent_y) {
    const Interval q2 = multiply(q, q);
    std::vector<Box> boxes{{{0, 0}, {0, 0}}};
    Integer x_power = scale;
    Integer y_power = scale;
    Grid grid;
    for (int m = 1; m <= max_depth; ++m) {
        x_power = x_power * q.lo / scale;
        y_power = y_power * q2.lo / scale;
        const Integer radius_x = extent_x * x_power / scale - margin;
        const Integer radius_y = extent_y * y_power / scale - margin;
        std::vector<Box> next;
        next.reserve(2 * boxes.size());
        for (Box previous : boxes) {
            const Interval x = multiply(previous.x, q);
            const Interval y = multiply(previous.y, q2);
            for (Integer digit : {-scale, scale}) {
                const Box center{{x.lo + digit, x.hi + digit}, {y.lo + digit, y.hi + digit}};
                grid.include(center, radius_x, radius_y, extent_x, extent_y);
                next.push_back(center);
            }
        }
        if (grid.complete()) return m;
        boxes = std::move(next);
    }
    return 0;
}

int main() {
    const Integer lo = 85000000;
    const Integer hi = 88400000;
    std::vector<Interval> pending{{lo, hi}};
    std::array<int, max_depth + 1> depth_counts{};
    while (!pending.empty()) {
        const Interval interval = pending.back();
        pending.pop_back();
        int depth = cover(interval, 3 * scale / 5, 9 * scale / 20);
        if (!depth && interval.hi - interval.lo <= 30000) {
            for (const auto extents : {std::array<int, 2>{50, 40}, {55, 50}, {50, 50}, {65, 45}, {25, 45}, {25, 55}, {25, 60}, {30, 45}, {35, 45}, {25, 50}}) {
                depth = cover(interval, extents[0] * (scale / 100), extents[1] * (scale / 100));
                if (depth) break;
            }
        }
        if (depth) {
            ++depth_counts[depth];
            continue;
        }
        const Integer mid = (interval.lo + interval.hi) / 2;
        if (mid == interval.lo) {
            std::cerr << "Uncertified interval " << interval.lo << " " << interval.hi << "\n";
            return 1;
        }
        pending.push_back({mid, interval.hi});
        pending.push_back({interval.lo, mid});
    }
    std::cout << "Covered [" << lo << ", " << hi << "] / " << scale << "\n";
    for (int d = 1; d <= max_depth; ++d) {
        if (depth_counts[d]) std::cout << "Depth " << d << ": " << depth_counts[d] << " intervals\n";
    }
}
