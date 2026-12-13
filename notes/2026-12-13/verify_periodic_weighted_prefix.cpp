// Compile with c++ -O3 -std=c++17. All arithmetic in the certificate is integral.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr int sites = 19;
constexpr int period = 48;
constexpr int bins_per_unit = 1 << 23;
constexpr int cells = 4 * bins_per_unit;
constexpr int mass_unit = 1 << 29;
constexpr std::int64_t denominator = 100000000;

struct RatioBounds {
    int lower;
    int upper;
};

// Numerators enclosing rho^2 and rho^3, respectively.
constexpr std::array<RatioBounds, 2> ratios{{
    {138363655, 138363658}, {162754514, 162754515}
}};

// For cell j, dilation by any permitted ratio can meet every cell index
// from first[j] through first[j]+offset[j]. The last index, cells, is a
// sentinel with zero mass for normalized upper endpoints at least four.
struct DilatedCells {
    std::vector<int> first;
    std::vector<std::uint8_t> offset;

    explicit DilatedCells(RatioBounds ratio) : first(cells), offset(cells) {
        for (int j = 0; j < cells; ++j) {
            const auto low = std::int64_t(ratio.lower) * j / denominator;
            const auto high = (std::int64_t(ratio.upper) * (j + 1) - 1) / denominator;
            first[j] = static_cast<int>(std::min<std::int64_t>(cells, low));
            const auto length = std::min<std::int64_t>(cells, high) - first[j];
            if (length > 255) {
                throw std::overflow_error("dilated cell exceeds the lookup range");
            }
            offset[j] = static_cast<std::uint8_t>(length);
        }
    }
};
}  // namespace

int main() {
    const std::array<DilatedCells, 2> lookups{
        DilatedCells(ratios[0]), DilatedCells(ratios[1])
    };
    std::vector<int> bound(cells + 1, mass_unit);
    bound[cells] = 0;
    std::vector<int> dilated(cells);
    std::array<int, sites> passing_depth{};
    int remaining = sites;

    for (int depth = 1; depth <= 32 * sites && remaining > 0; ++depth) {
        const int phase = (depth - 1) % sites;
        const int gap = (phase + 1) * period / sites - phase * period / sites;
        const auto& lookup = lookups.at(gap - 2);
        for (int j = 0; j < cells; ++j) {
            const int first = lookup.first[j];
            const int last = first + lookup.offset[j];
            int maximum = bound[first];
            for (int k = first + 1; k <= last; ++k) {
                maximum = std::max(maximum, bound[k]);
            }
            dilated[j] = maximum;
        }

        bool passes = true;
        for (int j = 0; j < cells; ++j) {
            int raw = dilated[j];
            if (j >= bins_per_unit) {
                raw += (dilated[j - bins_per_unit] + 1) / 2;
            }
            if (raw > mass_unit) {
                passes = false;
            }
            bound[j] = std::min(raw, mass_unit);
        }
        if (passes && passing_depth[phase] == 0) {
            passing_depth[phase] = depth;
            --remaining;
        }
    }

    std::cout << sites << " sites per " << period << " positions; passing depths";
    for (int depth : passing_depth) {
        std::cout << ' ' << depth;
    }
    std::cout << '\n';
    if (remaining != 0) {
        std::cerr << remaining << " phases lack a certificate\n";
        return 1;
    }
    return 0;
}
