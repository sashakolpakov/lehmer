// Enumerate all nontorsion monic irreducible units of degree at most nine
// with Mahler measure below 8/5. Each line gives coefficients
// from the leading term to the constant. Supply --all to retain all sign and
// inverse symmetries. The default keeps the lexicographically first polynomial
// in each orbit. Example build on macOS with Homebrew Boost:
// clang++ -std=c++17 -O3 -I/opt/homebrew/include verify_small_measure_support_candidates.cpp -o candidates
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>

namespace {
using boost::multiprecision::cpp_int;
constexpr int max_degree = 9;
constexpr int trace_depth = 16;
using Small = std::int64_t;
using Polynomial = std::vector<Small>;
using Traces = std::array<Small, trace_depth + 1>;

// Before the central coefficients meet, k <= 4 and each retained trace
// has magnitude <= 16. Newton bounds each assigned coefficient by 21^4.
// Later traces are checked at each step, and their limits are below 2000.
// In trial division the possible divisor has degree <= 4 and coefficients
// <= 9 by the Mahler coefficient bound. At most 9 elimination steps can
// increase the maximum magnitude by a factor of 10 per step. Thus all
// signed machine-integer calculations are within 64 bits.

Small floor_ratio(const cpp_int& numerator, const cpp_int& denominator) {
    return (numerator / denominator).convert_to<Small>();
}

Small binomial(int n, int k) {
    Small v = 1;
    for (int i = 1; i <= k; ++i) v = v * (n - i + 1) / i;
    return v;
}

bool divides(const Polynomial& divisor, Polynomial pending) {
    const int end = static_cast<int>(pending.size() - divisor.size());
    for (int i = 0; i <= end; ++i) {
        const auto lead = pending[i];
        if (lead == 0) continue;
        for (std::size_t j = 0; j < divisor.size(); ++j)
            pending[i + j] -= divisor[j] * lead;
    }
    return std::all_of(pending.begin(), pending.end(), [](Small a) { return a == 0; });
}

Polynomial reciprocal(Polynomial poly) {
    const Small unit = poly.back();
    std::reverse(poly.begin(), poly.end());
    for (auto& c : poly) c *= unit;
    return poly;
}

Polynomial negate_roots(Polynomial poly) {
    for (std::size_t i = 1; i < poly.size(); i += 2) poly[i] *= -1;
    return poly;
}

bool orbit_first(const Polynomial& poly) {
    const auto rev = reciprocal(poly);
    return poly <= rev && poly <= negate_roots(poly) && poly <= negate_roots(rev);
}

// All roots of a cyclotomic polynomial of degree d have order <= 2 d^2:
// phi(v)^2/v is a product of l^(e-2)(l-1)^2 over prime powers l^e || v.
// Only the factor for 2^1 is less than one. Division of X^v-1 by a monic
// trial polynomial uses arbitrary precision; it therefore remains exact even
// for noncyclotomic trials with large powers.
bool is_cyclotomic(const Polynomial& poly) {
    const int d = static_cast<int>(poly.size()) - 1;
    std::vector<cpp_int> remainder(d);
    remainder[0] = 1;
    for (int n = 1; n <= 2 * d * d; ++n) {
        const cpp_int lead = remainder.back();
        for (int i = d - 1; i > 0; --i)
            remainder[i] = remainder[i - 1] - lead * poly[d - i];
        remainder[0] = -lead * poly[d];
        if (remainder[0] == 1 && std::all_of(remainder.begin() + 1, remainder.end(),
                                             [](const cpp_int& c) { return c == 0; }))
            return true;
    }
    return false;
}

struct Search {
    const int d;
    const bool output_all;
    std::vector<Polynomial>& possible_factors;
    std::vector<Polynomial> this_degree;
    Polynomial poly;
    Traces bound{}, difference{}, positive{}, negative{};
    static constexpr std::size_t stages = 10; // exponents 1 through 512
    std::array<std::vector<cpp_int>, stages> graeffe_limits;
    std::array<cpp_int, stages> cap_numerator{}, cap_denominator{};
    int emitted = 0;

    Search(int degree, bool all, std::vector<Polynomial>& factors)
        : d(degree), output_all(all), possible_factors(factors), poly(d + 1) {
        cpp_int eight = 1, five = 1;
        for (int k = 1; k <= trace_depth; ++k) {
            eight *= 8;
            five *= 5;
            bound[k] = d - 2 + floor_ratio(eight*eight + five*five, eight*five);
            difference[k] = floor_ratio(2*(eight*eight - five*five), eight*five);
        }
        eight = 8;
        five = 5;
        for (std::size_t r = 0; r < stages; ++r) {
            cap_numerator[r] = eight;
            cap_denominator[r] = five;
            for (int i = 0; i <= d; ++i)
                graeffe_limits[r].push_back(binomial(d,i) * eight / five);
            eight *= eight;
            five *= five;
        }
        poly[0] = 1;
    }

    // If the roots have absolute values exp(t_i), then sum t_i=0 and
    // sum t_i^+ <= log(8/5). Convexity bounds sum exp(+-k t_i) by
    // d-2+C^k+C^-k. Subtract the inverse power sum using conjugate pairing:
    // |s_k-s_-k| <= sum_i 2 sinh(k |t_i|) <= 2(C^k-C^-k).
    Small prior(int k, const Traces& traces, bool inverse) const {
        Small known = 0;
        for (int j = 1; j < k && j <= d; ++j) {
            const auto c = inverse ? poly[d-j]*poly[d] : poly[j];
            known += c * traces[k-j];
        }
        return known;
    }

    bool remaining_traces(int k) {
        for (; k <= trace_depth; ++k) {
            positive[k] = -prior(k, positive, false) - (k <= d ? k*poly[k] : 0);
            negative[k] = -prior(k, negative, true) - (k <= d ? k*poly[d-k]*poly[d] : 0);
            if (std::abs(positive[k]) > bound[k] || std::abs(negative[k]) > bound[k]
                    || std::abs(positive[k]-negative[k]) > difference[k])
                return false;
        }
        return true;
    }

    // The coefficient magnitudes of the polynomial on the 2^r-th powers
    // are at most binomial(d,i) M^(2^r). The L2 coefficient norm bounds
    // M from above by Jensen and Parseval. A dominant coefficient minus
    // the sum of all the other magnitudes bounds |F(z)| from below on the
    // unit circle, hence also M(F). All comparisons are made with integers.
    bool graeffe_passes() const {
        std::vector<cpp_int> current(poly.rbegin(), poly.rend());
        for (std::size_t r = 0; r < graeffe_limits.size(); ++r) {
            cpp_int largest = 0, total = 0, squares = 0;
            for (int i = 0; i <= d; ++i) {
                cpp_int magnitude = abs(current[i]);
                if (magnitude > graeffe_limits[r][i]) return false;
                if (magnitude > largest) largest = magnitude;
                total += magnitude;
                squares += magnitude * magnitude;
            }
            const auto& num = cap_numerator[r];
            const auto& den = cap_denominator[r];
            if ((2*largest-total)*den > num) return false;
            if (squares*den*den < num*num) return true;
            if (r+1 == graeffe_limits.size()) break;
            std::vector<cpp_int> squared(d+1);
            for (int i = 0; i <= d; ++i) {
                for (int j = i; j <= d; j += 2) {
                    cpp_int term = current[i] * current[j];
                    if (i != j) term *= 2;
                    if ((i+d)%2) term = -term;
                    squared[(i+j)/2] += term;
                }
            }
            current.swap(squared);
        }
        throw std::runtime_error("unresolved Mahler comparison at exponent 512");
    }

    // If an admitted polynomial factors, a monic irreducible unit factor
    // has degree <= d/2. Its measure is <= the parent's, so the induction
    // on d has already stored it, including all sign/inversion images and
    // all cyclotomic factors of that degree.
    void test(int k) {
        if (!remaining_traces(k)) return;
        if (!orbit_first(poly)) return;
        for (const auto& f : possible_factors) {
            if (2*(f.size()-1) > static_cast<std::size_t>(d)) break;
            if (divides(f, poly)) return;
        }
        if (!graeffe_passes()) return;
        auto rev = reciprocal(poly);
        std::vector<Polynomial> orbit{poly, negate_roots(poly), rev, negate_roots(rev)};
        std::sort(orbit.begin(), orbit.end());
        orbit.erase(std::unique(orbit.begin(), orbit.end()), orbit.end());
        if (2*d <= max_degree)
            this_degree.insert(this_degree.end(), orbit.begin(), orbit.end());
        if (is_cyclotomic(poly)) return;
        for (const auto& f : orbit) {
            if (!output_all && f != poly) continue;
            for (std::size_t j = 0; j < f.size(); ++j)
                std::cout << (j ? " " : "") << f[j];
            std::cout << '\n';
            ++emitted;
        }
    }

    void extend(int k) {
        if (k > d-k) { test(k); return; }
        const Small left = prior(k, positive, false);
        const Small right = prior(k, negative, true);
        // The two slack endpoints in each interval avoid signed-division
        // conventions; exact power-sum inequalities are checked inside.
        for (Small a = (-bound[k]-left)/k-1; a <= (bound[k]-left)/k+1; ++a) {
            positive[k] = -left-k*a;
            if (std::abs(positive[k]) > bound[k]) continue;
            const auto lo = std::max(-bound[k], positive[k]-difference[k]);
            const auto hi = std::min(bound[k], positive[k]+difference[k]);
            for (Small c = (-hi-right)/k-1; c <= (-lo-right)/k+1; ++c) {
                negative[k] = -right-k*c;
                if (negative[k] < lo || negative[k] > hi) continue;
                if (k == d-k && a != c*poly[d]) continue;
                poly[k] = a;
                poly[d-k] = c*poly[d];
                extend(k+1);
            }
        }
    }

    void run() {
        for (const int unit : {-1,1}) { poly[d] = unit; extend(1); }
        possible_factors.insert(possible_factors.end(), this_degree.begin(), this_degree.end());
        std::cerr << "degree " << d << ": " << emitted << " candidates\n";
    }
};
} // namespace

int main(int argc, char** argv) {
    const bool all = argc == 2 && std::string(argv[1]) == "--all";
    if (argc > 1 && !all) { std::cerr << "usage: candidates [--all]\n"; return 2; }
    std::vector<Polynomial> factors;
    for (int d = 1; d <= max_degree; ++d) Search(d, all, factors).run();
}
