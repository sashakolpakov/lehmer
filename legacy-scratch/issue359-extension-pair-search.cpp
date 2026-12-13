// Integer interval certificate for the plane bases (1/q, 1/q^2).
// Build with c++ -std=c++17 -O3; run without arguments for the full band.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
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
    int remaining = columns * rows;

public:
    Grid() : uncovered(columns * words_per_column, ~std::uint64_t(0)) {}

    bool include(Box center, Integer radius_x, Integer radius_y, Integer extent_x, Integer extent_y) {
        const Interval x = cells(center.x, radius_x, extent_x, columns);
        if (x.lo >= x.hi) return false;
        const Interval y = cells(center.y, radius_y, extent_y, rows);
        if (y.lo >= y.hi) return false;
        const int first = y.lo / 64;
        const int last = (y.hi - 1) / 64;
        for (int k = first; k <= last; ++k) {
            auto mask = ~std::uint64_t(0);
            if (k == first) mask <<= y.lo % 64;
            if (k == last) mask &= ~std::uint64_t(0) >> (63 - (y.hi - 1) % 64);
            for (int i = x.lo; i < x.hi; ++i) {
                auto &word = uncovered[i * words_per_column + k];
                remaining -= __builtin_popcountll(word & mask);
                word &= ~mask;
            }
        }
        return remaining == 0;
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
                if (grid.include(center, radius_x, radius_y, extent_x, extent_y)) return m;
                next.push_back(center);
            }
        }
        boxes = std::move(next);
    }
    return 0;
}


int main(){
 for (Integer q0:{86872000,86880000,86883000,86884000,86900000,86950000,87000000}) {
  bool result=false;
  for (int sy : {45, 50, 40, 55, 60, 65, 35, 30, 20, 70, 75, 80, 85}) {
   for (int sx : {25,30,35,40,45,50,55,60,65,20,15,10,70,75,80,85,90}) {
    int d=cover({q0,q0+2000}, sx * (scale/100), sy * (scale/100));
    if (d) {
     std::cout << q0 << " " << sx << " " << sy << " " << d << std::endl;
     result=true;break;
    }
   }
   if (result) break;
  }
  if (!result) std::cout << q0 << " unavailable " << std::endl;
 }
}
