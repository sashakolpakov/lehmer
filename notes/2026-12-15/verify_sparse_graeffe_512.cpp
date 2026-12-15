// Enumerate reciprocal sparse polynomials at the width-512 benchmark.
// Usage: ./verify_sparse_graeffe_512 [first last [six|seven|nine|eleven]]
// Build with C++17, FLINT and GMP; the default band is even degrees 56--102.
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

constexpr int max_degree = 102;
constexpr int max_trace = 256;
using Counter = std::int64_t;

struct Search {
    const int degree;
    const std::string family;
    std::array<int, max_degree + 1> coefficients{};
    std::array<Counter, max_trace + 1> max_power_sum{};
    std::vector<int> support;
    Counter total = 0, imprimitive = 0, linear = 0, trace = 0;
    Counter over = 0, reducible = 0, cyclotomic = 0, exceptions = 0;

    fmpz_poly_t original, poly, even, odd, odd_square;
    fmpz_t benchmark, norm, temp, limit[9];

    Search(int d, const std::string& name) : degree(d), family(name) {
        for (auto p : {original, poly, even, odd, odd_square})
            fmpz_poly_init(p);
        for (auto z : {benchmark, norm, temp})
            fmpz_init(z);
        fmpz_set_str(benchmark, "25153118460299486779910222583251224179712", 10);
        for (int i = 0; i < 9; ++i) {
            fmpz_init(limit[i]);
            int exponent = 1 << (8-i);
            fmpz_mul_2exp(temp, benchmark, d*(exponent-1));
            fmpz_root(limit[i], temp, exponent);
        }
        for (int k = 1; k <= max_trace; ++k) {
            fmpz_pow_ui(temp, benchmark, k);
            fmpz_fdiv_q_2exp(temp, temp, d*k);
            fmpz_root(temp, temp, 512);
            // The stored sums have absolute value below 10^12 + 102.
            // At most eleven coefficients of magnitude at most 12 are used.
            if (fmpz_cmp_ui(temp, UINT64_C(1000000000000)) >= 0)
                std::abort();
            max_power_sum[k] = fmpz_get_si(temp) + d - 1;
        }
        coefficients[0] = coefficients[d] = 1;
    }

    ~Search() {
        for (auto p : {original, poly, even, odd, odd_square})
            fmpz_poly_clear(p);
        for (auto z : {benchmark, norm, temp})
            fmpz_clear(z);
        for (auto& z : limit)
            fmpz_clear(z);
    }

    bool trace_too_large() const {
        std::array<Counter, max_trace + 1> sums{};
        // s_k = -k c_k - sum_{0<j<k} c_j s_{k-j}, with c_k=0 past d.
        // The polynomial is reciprocal, so the stored c_j work in either order.
        for (int k = 1; k <= max_trace; ++k) {
            Counter sum = k <= degree ? -k*coefficients[k] : 0;
            for (int j : support) {
                if (j >= k) break;
                sum -= coefficients[j] * sums[k-j];
            }
            if (std::abs(sum) > max_power_sum[k]) return true;
            sums[k] = sum;
        }
        return false;
    }

    bool graeffe_too_large() {
        fmpz_poly_set(poly, original);
        for (int step = 0; step < 9; ++step) {
            fmpz_poly_zero(even);
            fmpz_poly_zero(odd);
            for (int j = 0; j <= degree; ++j)
                fmpz_poly_set_coeff_fmpz(j%2 ? odd : even, j/2, poly->coeffs+j);
            fmpz_poly_sqr(poly, even);
            fmpz_poly_sqr(odd_square, odd);
            fmpz_poly_shift_left(odd_square, odd_square, 1);
            fmpz_poly_sub(poly, poly, odd_square);
            if (step < 3) continue;
            fmpz_zero(norm);
            for (int j = 0; j <= degree; ++j) {
                fmpz_abs(temp, poly->coeffs+j);
                fmpz_add(norm, norm, temp);
            }
            if (step < 8 && fmpz_cmp(norm, limit[step]) > 0) return true;
        }
        fmpz_mul_2exp(norm, norm, degree);
        return fmpz_cmp(norm, benchmark) > 0;
    }

    void test() {
        ++total;
        int gcd = 0, plus = 0, minus = 0;
        support.clear();
        for (int j = 0; j <= degree; ++j) {
            int c = coefficients[j];
            if (!c) continue;
            plus += c;
            minus += j%2 ? -c : c;
            if (j) {
                gcd = std::gcd(gcd, j);
                support.push_back(j);
            }
        }
        if (gcd != 1) { ++imprimitive; return; }
        if (!plus || !minus) { ++linear; return; }
        if (trace_too_large()) { ++trace; return; }

        fmpz_poly_one(original);
        for (int j : support)
            fmpz_poly_set_coeff_si(original, j, coefficients[j]);
        if (graeffe_too_large()) { ++over; return; }
        if (fmpz_poly_is_cyclotomic(original)) { ++cyclotomic; return; }
        fmpz_poly_factor_t factors;
        fmpz_poly_factor_init(factors);
        fmpz_poly_factor(factors, original);
        bool irreducible = factors->num == 1 && factors->exp[0] == 1;
        fmpz_poly_factor_clear(factors);
        if (!irreducible) { ++reducible; return; }
        ++exceptions;
        std::cout << "EXCEPTION ";
        fmpz_poly_print(original);
        std::cout << " score ";
        fmpz_print(norm);
        std::cout << '\n';
    }

    void enumerate(int pairs, int remaining, int start) {
        if (!remaining) {
            int middle_bound = 1;
            if (family == "seven") middle_bound = 2;
            if (family == "six") middle_bound = pairs == 2 ? 0 : 6;
            for (int mid = -middle_bound; mid <= middle_bound; ++mid) {
                coefficients[degree/2] = mid;
                test();
            }
            return;
        }
        int bound = 1;
        if (family == "seven") bound = 2;
        if (family == "six") bound = pairs == remaining ? 6 : 12;
        for (int j = start; j <= degree/2-remaining; ++j) {
            for (int c = -bound; c <= bound; ++c) {
                if (!c) continue;
                coefficients[j] = coefficients[degree-j] = c;
                enumerate(pairs, remaining-1, j+1);
            }
            coefficients[j] = coefficients[degree-j] = 0;
        }
    }

    bool run() {
        int max_pairs = family == "nine" ? 3 : family == "eleven" ? 4 : 2;
        Counter expected = 0, choices = 1;
        const int m = degree/2-1;
        for (int pairs = 0; pairs <= max_pairs; ++pairs) {
            if (pairs) choices = choices*(m-pairs+1)/pairs;
            if (family == "six")
                expected += choices*(pairs == 2 ? 12*24 : pairs == 1 ? 13*12 : 13);
            else if (family == "seven")
                expected += choices*5*(1 << (2*pairs));
            else
                expected += choices*3*(1 << pairs);
            enumerate(pairs, pairs, 1);
        }
        assert(total == expected);
        assert(total == imprimitive+linear+trace+over+reducible+cyclotomic+exceptions);
        std::cout << degree << ' ' << total << ' ' << imprimitive << ' ' << linear
                  << ' ' << trace << ' ' << over << ' ' << reducible
                  << ' ' << cyclotomic << ' ' << exceptions << std::endl;
        return exceptions == 0;
    }
};

int main(int argc, char** argv) {
    if (argc != 1 && argc != 3 && argc != 4) return 2;
    int first = argc == 1 ? 56 : std::atoi(argv[1]);
    int last = argc == 1 ? max_degree : std::atoi(argv[2]);
    if (first < 56 || last > max_degree || first > last || first%2 || last%2) return 2;
    std::string family = argc == 4 ? argv[3] : "six";
    if (family != "six" && family != "seven" && family != "nine" && family != "eleven") return 2;
    std::cout << "degree total imprimitive linear trace norm reducible cyclotomic exceptions\n";
    bool passed = true;
    for (int d = first; d <= last; d += 2)
        passed &= Search(d, family).run();
    return passed ? 0 : 1;
}
