#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using U128 = unsigned __int128;
constexpr int power7 = 117649;

U128 cube(U64 x) { return U128(x) * x * x; }

template <int modulus> std::array<bool, modulus> cube_residues() {
    std::array<bool, modulus> residues{};
    for (int x = 0; x < modulus; ++x) residues[cube(x) % modulus] = true;
    return residues;
}

U64 integer_cube_root(U128 n) {
    U64 u = static_cast<U64>(std::cbrt(static_cast<double>(n)));
    while (cube(u + 1) <= n) ++u;
    while (cube(u) > n) --u;
    return u;
}

struct Seed {
    int f;
    std::array<int, 4> known;
    U64 u;
};

struct Search {
    explicit Search(int bound) : powers(bound + 1) {
        for (int i = 1; i <= bound; ++i) powers[i] = cube(U64(i) * i);
    }

    void check(int f, const std::array<int, 4>& terms, U128 n) {
        ++root_checks;
        const U64 u = integer_cube_root(n);
        if (cube(u) != n) return;
        int divisor = f;
        for (int a : terms) divisor = std::gcd(divisor, a);
        if (divisor == 1) seeds.push_back({f, terms, u});
    }

    // Bucket the last coordinate by four simultaneous cube residue tests.
    void unrestricted(int first, int last) {
        constexpr int modulus = 7 * 9 * 13 * 19;
        std::vector<U64> w(powers.begin(), powers.end());
        std::vector<int> residues(w.size());
        std::vector<std::vector<int>> buckets(modulus);
        for (int d = 1; d <= last; ++d) {
            residues[d] = w[d] % modulus;
            for (int r = 0; r < modulus; ++r) {
                if (joint[(r + modulus - residues[d]) % modulus]) buckets[r].push_back(d);
            }
        }
        for (int f = first; f <= last; ++f) {
            ++rhs_tested;
            for (int a = 1; w[a] <= (w[f] - 1) / 4; ++a) {
                for (int b = a; w[b] <= (w[f] - w[a] - 1) / 3; ++b) {
                    for (int c = b; w[c] <= (w[f] - w[a] - w[b] - 1) / 2; ++c) {
                        const U64 remaining = w[f] - w[a] - w[b] - w[c];
                        const int r = (3 * modulus + residues[f] - residues[a] - residues[b] - residues[c]) % modulus;
                        const auto& choices = buckets[r];
                        for (auto it = std::lower_bound(choices.begin(), choices.end(), c);
                             it != choices.end() && w[*it] < remaining; ++it) {
                            const U64 n = remaining - w[*it];
                            ++leaves;
                            if (extra[n % extra.size()]) {
                                check(f, {a, b, c, *it}, n);
                            }
                        }
                    }
                }
            }
        }
    }

    // Bits describe which of 2,3,7 this coordinate owns among the known terms.
    void local_first(int first, int last) {
        for (int f = first; f <= last; ++f) {
            if (std::gcd(f, 42) != 1) continue;
            ++rhs_tested;
            for (auto& group : unit_masks) group.clear();
            for (int a = 1; a < f; ++a) {
                const bool at2 = a % 2, at3 = a % 3, at7 = a % 7;
                if (at2 && (f - a) % 32 && (f + a) % 32) continue;
                if (at3 && (f - a) % 243 && (f + a) % 243) continue;
                if (at7 && (powers[f] - powers[a]) % power7) continue;
                unit_masks[at2 + 2 * at3 + 4 * at7].push_back(a);
            }
            std::array<int, 4> terms{};
            choose_terms(f, terms, 0, 1, 0, powers[f]);
        }
    }

    void choose_terms(int f, std::array<int, 4>& terms, int depth, int minimum, int used, U128 remaining) {
        for (int mask = 0; mask < 8; ++mask) {
            if (used & mask) continue;
            const auto& choices = unit_masks[mask];
            for (auto it = std::lower_bound(choices.begin(), choices.end(), minimum);
                 it != choices.end() && (4 - depth) * powers[*it] < remaining; ++it) {
                const U128 n = remaining - powers[*it];
                terms[depth] = *it;
                if (depth < 3) {
                    choose_terms(f, terms, depth + 1, *it, used | mask, n);
                } else {
                    ++leaves;
                    if (joint[n % joint.size()] && extra[n % extra.size()]) check(f, terms, n);
                }
            }
        }
    }

    std::vector<U128> powers;
    std::array<std::vector<int>, 8> unit_masks;
    const std::array<bool, 7 * 9 * 13 * 19> joint = cube_residues<7 * 9 * 13 * 19>();
    const std::array<bool, 31 * 37 * 43> extra = cube_residues<31 * 37 * 43>();
    U64 rhs_tested = 0, leaves = 0, root_checks = 0;
    std::vector<Seed> seeds;
};

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("usage: search_single_cube_seeds MODE FIRST_F LAST_F");
        const std::string mode(argv[1]);
        if (mode != "unrestricted" && mode != "local-first") throw std::invalid_argument("unknown search mode");
        const int first = std::stoi(argv[2]), last = std::stoi(argv[3]);
        // 1625^6 fits in a uint64_t. The sorted-loop bounds avoid multiplying it.
        if (first < 2 || last < first || last > (mode == "unrestricted" ? 1625 : 20000)) {
            throw std::invalid_argument("invalid bounds");
        }
        Search search(last);
        if (mode == "unrestricted") search.unrestricted(first, last);
        else search.local_first(first, last);
        std::cout << "{\"mode\":\"" << mode << "\",\"first_f\":" << first << ",\"last_f\":" << last
                  << ",\"rhs_tested\":" << search.rhs_tested << ",\"leaves\":" << search.leaves
                  << ",\"root_checks\":" << search.root_checks << ",\"seeds\":[";
        bool first_seed = true;
        for (const auto& [f, terms, u] : search.seeds) {
            if (!first_seed) std::cout << ',';
            first_seed = false;
            std::cout << '[' << f;
            for (int a : terms) std::cout << ',' << a;
            std::cout << ',' << u << ']';
        }
        std::cout << "]}\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
