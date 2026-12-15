// Pipe the output of verify_small_measure_support_candidates.cpp into this program.
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Wide = unsigned __int128;
using Polynomial = std::vector<int>;

static bool half_entropy(Count pairs, int width) {
    return Wide(pairs) * pairs <= (Wide(1) << (3 * width));
}

static int projection_modulus(const Polynomial& polynomial, int base) {
    __int128 value = 0;
    for (int coefficient : polynomial) value = value * base + coefficient;
    if (value < 0) value = -value;
    if (value < 65000 || value > 5500000) return 0;
    return static_cast<int>(value);
}

static bool certify_projection(const Polynomial& polynomial, int base) {
    const int modulus = projection_modulus(polynomial, base);
    if (modulus == 0) return false;
    const int degree = static_cast<int>(polynomial.size()) - 1;
    std::vector<std::uint32_t> counts(modulus), next(modulus);
    counts[0] = 1;
    int step = 1;
    for (int width = 1; width <= 28; ++width) {
        for (int i = 0; i < step; ++i)
            next[i] = counts[i] + counts[i + modulus - step];
        for (int i = step; i < modulus; ++i)
            next[i] = counts[i] + counts[i - step];
        counts.swap(next);
        step = static_cast<int>((std::int64_t(step) * base) % modulus);
        if (width <= 3 * degree) continue; // Covered by the three-block inequality.
        Count pairs = 0;
        for (auto count : counts) pairs += Count(count) * count;
        if (!half_entropy(pairs, width)) return false;
    }
    return true;
}

static void certify_plastic() {
    using Endpoint = std::array<int, 3>;
    std::map<Endpoint, Count> counts{{{0, 0, 0}, 1}};
    Endpoint step{1, 0, 0};
    for (int width = 1; width <= 28; ++width) {
        auto next = counts;
        for (const auto& entry : counts) {
            auto shifted = entry.first;
            for (int i = 0; i < 3; ++i) shifted[i] += step[i];
            next[shifted] += entry.second;
        }
        counts.swap(next);
        step = {step[2], step[0] + step[2], step[1]}; // T^3 = T+1.
        Count pairs = 0;
        for (const auto& entry : counts) pairs += entry.second * entry.second;
        if (half_entropy(pairs, width) != (width < 28))
            throw std::runtime_error("unexpected plastic half-entropy test");
        if ((width == 27 && pairs != 1535795098224ULL) ||
            (width == 28 && pairs != 4637087995344ULL))
            throw std::runtime_error("unexpected plastic pair count");
        if (width >= 27) std::cout << "width " << width << ": " << pairs << " pairs\n";
    }
}

int main() {
    const Polynomial plastic_representative{1, -1, 0, 1}; // Signed inverse of T^3-T-1.
    std::set<Polynomial> seen;
    for (std::string line; std::getline(std::cin, line);) {
        std::istringstream input(line);
        Polynomial polynomial;
        for (int c; input >> c;) polynomial.push_back(c);
        if (polynomial.size() < 3 || polynomial.size() > 10 ||
            !seen.insert(polynomial).second)
            throw std::runtime_error("invalid census row");
        if (polynomial == plastic_representative) continue;
        bool certified = false;
        for (int base = 2; base <= 190 && !certified; ++base)
            certified = certify_projection(polynomial, base);
        if (!certified) throw std::runtime_error("projection failed for " + line);
    }
    if (seen.size() != 216 || seen.count(plastic_representative) != 1)
        throw std::runtime_error("incomplete degree-nine census");
    certify_plastic();
    std::cout << "Checked all 216 census representatives.\n";
}
