// Read certified cosine and logarithm tables, then reciprocal half-coefficients.
// Emit only candidates still requiring factorization or a root-squaring check.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>

constexpr int max_degree = 102;
using Coefficients = std::array<int, max_degree + 1>;

constexpr int order = 1024;
constexpr int sample_count = order / 4;
constexpr int scale_bits = 40;
using Samples = std::array<std::int64_t, sample_count>;
using Basis = std::array<Samples, max_degree/2 + 1>;

struct Census {
    std::array<std::int64_t, order> cosine{};
    std::array<int, 256> log_fraction{};
    Basis basis{};
    Samples source{};
    int log_target = 0;
    std::int64_t resultant = 0;

    bool large_resultant(int d, int i, int u, int j, int v) const {
        // On the paired roots of X^512 + 1, each true absolute value is
        // at least w/2^40. Each rounded cosine contributes error <= 1 unit.
        int total = 0;
        for (int k = 0; k < sample_count; ++k) {
            const auto sample = source[k] + u*basis[i][k] + v*basis[j][k];
            const auto w = std::abs(sample) - 9*(d/2);
            if (w <= 0) return false;
            const int exponent = 63 - __builtin_clzll(static_cast<unsigned long long>(w));
            const int mantissa = exponent >= 7 ? w >> (exponent-7) : w << (7-exponent);
            total += 2*(16*(exponent-scale_bits) + log_fraction[mantissa]);
        }
        return total + 16*d > log_target;
    }

    std::int64_t visits = 0, linear = 0, pending = 0;

    void test(const Coefficients& half, int d, int i, int u, int j, int v) {
        ++visits;
        const auto& a = half;
        int plus = 0, minus = 0;
        for (int i = 0; i <= d/2; ++i) {
            const int coefficient = i == d/2 ? a[i] : 2*a[i];
            plus += coefficient;
            minus += (i % 2 ? -coefficient : coefficient);
        }
        if (plus == 0 || minus == 0) {
            ++linear;
            return;
        }
        if (large_resultant(d, i, u, j, v)) {
            ++resultant;
            return;
        }
        ++pending;
        for (int i = 0; i <= d / 2; ++i) std::cout << a[i] << ' ';
        std::cout << '\n';
    }

    void visit(Coefficients a, int d) {
        source.fill(0);
        for (int i = 0; i <= d/2; ++i) {
            for (int k = 0; k < sample_count; ++k) {
                const int index = ((d/2-i)*(2*k+1)) % order;
                basis[i][k] = i == d/2 ? std::int64_t{1} << scale_bits : cosine[index];
                source[k] += a[i]*basis[i][k];
            }
        }
        test(a, d, 0, 0, 0, 0);
        for (int i = 1; i <= d / 2; ++i) {
            for (int delta : {-2, -1, 1, 2}) {
                a[i] += delta;
                test(a, d, i, delta, 0, 0);
                a[i] -= delta;
            }
            for (int j = i+1; j <= d/2; ++j) {
                for (int u : {-1, 1}) for (int v : {-1, 1}) {
                    a[i] += u;
                    a[j] += v;
                    test(a, d, i, u, j, v);
                    a[i] -= u;
                    a[j] -= v;
                }
            }
        }
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Census census;
    for (auto& value : census.cosine) {
        if (!(std::cin >> value) || std::abs(value) > (std::int64_t{2} << scale_bits)) return 1;
    }
    for (int i = 128; i <= 255; ++i) {
        if (!(std::cin >> census.log_fraction[i]) || census.log_fraction[i] < 0
            || census.log_fraction[i] > 15) return 1;
    }
    if (!(std::cin >> census.log_target)) return 1;
    int d;
    while (std::cin >> d) {
        if (d < 2 || d > max_degree || d % 2) return 1;
        Coefficients a{};
        for (int i = 0; i <= d/2; ++i) {
            if (!(std::cin >> a[i]) || std::abs(a[i]) > 7) return 1;
        }
        if (a[0] != 1) return 1;
        census.visit(a, d);
    }
    std::cerr << census.visits << ' ' << census.linear << ' '
              << census.resultant << ' ' << census.pending << '\n';
    return !std::cin.eof() || !std::cout;
}
