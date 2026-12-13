// Compile with c++ -O3 -std=c++17. With no argument, check every listed period.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Polynomial = std::array<int, 10>;
using Mask = std::uint64_t;
constexpr Polynomial lower_coefficients{1, 1, 0, -1, -1, -1, -1, -1, 0, 1};
constexpr double beta = 1.1762808182599175;
constexpr int visit_limit = 35000;

int checked(long long coefficient) {
    if (std::abs(coefficient) > 100000000) {
        throw std::overflow_error("quotient-ring coefficient outside checked range");
    }
    return static_cast<int>(coefficient);
}

Polynomial multiply_by_root(const Polynomial& a) {
    Polynomial b{};
    for (int i = 0; i < 10; ++i) {
        const int previous = (i == 0 ? 0 : a[i - 1]);
        b[i] = checked(previous - 1LL * a[9] * lower_coefficients[i]);
    }
    return b;
}

Polynomial multiply_by_inverse_root(const Polynomial& a) {
    Polynomial b{};
    for (int i = 0; i < 9; ++i) {
        b[i] = checked(a[i + 1] - 1LL * a[0] * lower_coefficients[i + 1]);
    }
    b[9] = checked(-1LL * a[0]);
    return b;
}

Polynomial invert_root_in(const Polynomial& a) {
    Polynomial b{};
    for (int i = 9; i >= 0; --i) {
        b = multiply_by_inverse_root(b);
        b[0] = checked(1LL * b[0] + a[i]);
    }
    return b;
}

struct Hash {
    std::size_t operator()(const Polynomial& a) const {
        Mask h = 14695981039346656037ULL;
        for (int coefficient : a) {
            h ^= static_cast<Mask>(coefficient);
            h *= 1099511628211ULL;
        }
        return h;
    }
};

struct Node {
    Polynomial value;
    int phase;
    int span;
};

struct HalfWords {
    int direction;
    std::vector<int> gap;
    std::vector<double> cutoff;
    std::vector<std::unordered_map<Polynomial, int, Hash>> seen;
    std::vector<Node> queue;
    std::size_t first = 0;

    HalfWords(int direction, const std::vector<int>& sites, int period)
        : direction(direction), gap(sites.size()), cutoff(sites.size()), seen(sites.size()) {
        const int k = static_cast<int>(sites.size());
        for (int j = 0; j < k; ++j) {
            const int next = (j + direction + k) % k;
            gap[j] = (direction * (sites[next] - sites[j]) + period) % period;
            double sum = 0;
            for (int site : sites) {
                int distance = (direction * (site - sites[j]) + period) % period;
                if (distance == 0) distance = period;
                sum += std::pow(beta, -distance);
            }
            cutoff[j] = sum / (1 - std::pow(beta, -period)) + 1e-8;
            if (cutoff[j] >= 1) insert({Polynomial{1}, j, 0});
        }
    }

    void insert(const Node& node) {
        if (seen[node.phase].emplace(node.value, node.span).second) {
            queue.push_back(node);
        }
    }
};

// Each queued state has a genuine finite word: its leading sign is one, and
// each transition multiplies by T^gap before adding a sign at a fresh site.
int witness_degree(const std::vector<int>& sites, int period) {
    const int k = static_cast<int>(sites.size());
    HalfWords descending(-1, sites, period), ascending(1, sites, period);
    for (int visit = 0; visit < visit_limit; ++visit) {
        HalfWords& side = (visit % 2 == 0 ? descending : ascending);
        const HalfWords& other = (visit % 2 == 0 ? ascending : descending);
        if (side.first == side.queue.size()) break;
        const Node node = side.queue[side.first++];
        const int gap = side.gap[node.phase];
        const int next = (node.phase + side.direction + k) % k;
        Polynomial shifted = node.value;
        for (int j = 0; j < gap; ++j) shifted = multiply_by_root(shifted);

        // Sites of the two half words are disjoint. Negating a whole word
        // allows either sign in the meeting test.
        Polynomial reflected = invert_root_in(shifted);
        for (int sign = 0; sign < 2; ++sign) {
            auto match = other.seen[next].find(reflected);
            if (match != other.seen[next].end()) {
                return node.span + gap + match->second;
            }
            for (int& x : reflected) x = -x;
        }

        double real = 0;
        for (int i = 9; i >= 0; --i) real = beta * real + shifted[i];
        for (int digit : {-1, 0, 1}) {
            // This floating test only discards search branches. Every
            // successful meeting and every single-word zero uses integers.
            if (std::abs(real + digit) > side.cutoff[next]) continue;
            Polynomial value = shifted;
            value[0] = checked(1LL * value[0] + digit);
            if (value == Polynomial{}) return node.span + gap;
            side.insert({value, next, node.span + gap});
        }
    }
    throw std::runtime_error("missing signed witness");
}

bool is_representative(const std::vector<int>& sites, int period) {
    Mask original = 0, reflected = 0;
    for (int site : sites) {
        original |= Mask{1} << site;
        reflected |= Mask{1} << (period - 1 - site);
    }
    const Mask all = (Mask{1} << period) - 1;
    for (Mask current : {original, reflected}) {
        for (int j = 0; j < period; ++j) {
            if (current < original) return false;
            current = ((current << 1) & all) | (current >> (period - 1));
        }
    }
    return true;
}

struct Result { long long count = 0; int largest_degree = 0; };

void visit_masks(std::vector<int>& sites, int target, int period, Result& result) {
    const int missing = target - static_cast<int>(sites.size());
    if (missing == 0) {
        if (is_representative(sites, period)) {
            const int degree = witness_degree(sites, period);
            ++result.count;
            result.largest_degree = std::max(result.largest_degree, degree);
        }
        return;
    }
    for (int site = sites.back() + 1; site <= period - missing; ++site) {
        sites.push_back(site);
        visit_masks(sites, target, period, result);
        sites.pop_back();
    }
}
}

int main(int argc, char** argv) {
    const int requested = (argc == 2 ? std::stoi(argv[1]) : 0);
    bool ran = false;
    for (int period : {13, 22, 26, 30, 31, 35}) {
        if (requested != 0 && requested != period) continue;
        const int target = 2 * period / 9 + 1;
        Result result;
        std::vector<int> sites{0};
        visit_masks(sites, target, period, result);
        std::cout << period << ' ' << target << ' ' << result.count << ' '
                  << result.largest_degree << std::endl;
        ran = true;
    }
    return ran ? EXIT_SUCCESS : EXIT_FAILURE;
}
