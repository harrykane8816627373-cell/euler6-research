// Exhaustive search for a positive five-term sixth-power identity.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using U128 = unsigned __int128;
constexpr int max_bound = 250000;
constexpr int mod7 = 117649;
constexpr U64 scale = 5489031744ULL; // 42^6
constexpr int mask = (1 << 14) - 1;

U128 sixth(U128 n) {
    const U128 cube = n * n * n;
    return cube * cube;
}

struct Progression { int residue, modulus; };

Progression combine(Progression first, Progression second) {
    int x = first.residue;
    while (x % second.modulus != second.residue) x += first.modulus;
    return {x, first.modulus * second.modulus};
}

// Bits 1 and 2 indicate that this coordinate owns the unit at 2 or 3.
std::vector<Progression> other_units(int f, int bits) {
    std::vector<Progression> result;
    for (int sign2 : {1, -1}) {
        if (!(bits & 1) && sign2 < 0) break;
        const Progression a = (bits & 1) ? Progression{(32 + sign2 * (f % 32)) % 32, 32}
                                         : Progression{0, 2};
        for (int sign3 : {1, -1}) {
            if (!(bits & 2) && sign3 < 0) break;
            const Progression b = (bits & 2) ? Progression{(243 + sign3 * (f % 243)) % 243, 243}
                                             : Progression{0, 3};
            result.push_back(combine(combine({0, 7}, a), b));
        }
    }
    return result;
}

std::vector<int> sixth_roots_mod_7_6() {
    std::vector<int> roots;
    for (int r = 1; r < mod7; ++r) {
        if (sixth(r) % mod7 == 1) roots.push_back(r);
    }
    if (roots.size() != 6) throw std::logic_error("expected six roots modulo 7^6");
    return roots;
}

int branch(int f, int a) {
    const bool owns2 = a % 2 != 0;
    const bool owns3 = a % 3 != 0;
    if (owns2 && (f - a) % 32 != 0 && (f + a) % 32 != 0) return -1;
    if (owns3 && (f - a) % 243 != 0 && (f + a) % 243 != 0) return -1;
    if (owns2 && owns3) return 0;
    if (owns2) return 2;
    if (owns3) return 3;
    return 1; // Also test branch 5 when the 2- and 3-units are distinct.
}

struct Pair {
    U64 low;
    std::uint32_t high;
    std::uint16_t i, j;

    U128 total() const { return (U128(high) << 64) + low; }
};

constexpr U64 inverse_odd(U64 odd) {
    U64 inverse = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2 - odd * inverse;
    return inverse;
}

constexpr U64 inverse_scale_odd = inverse_odd(scale / 64);

class OrdinarySums {
public:
    explicit OrdinarySums(int limit) : powers(limit + 1) {
        if (limit > UINT16_MAX || sixth(limit) * 2 >> 96) throw std::logic_error("pair fields overflow");
        for (int i = 1; i <= limit; ++i) powers[i] = sixth(i);
        const auto pair_count = static_cast<std::size_t>(limit) * (limit + 1) / 2;
        pairs.reserve(pair_count);
        std::size_t words = 1;
        while (words * 64 < 16 * pair_count) words *= 2;
        fingerprints.resize(words);
        for (int i = 1; i <= limit; ++i) {
            for (int j = i; j <= limit; ++j) {
                const U128 total = powers[i] + powers[j];
                const U64 low = static_cast<U64>(total);
                pairs.push_back({low, static_cast<std::uint32_t>(total >> 64),
                                 static_cast<std::uint16_t>(i), static_cast<std::uint16_t>(j)});
                residues[low & mask] = true;
                const U64 bit = fingerprint(total);
                fingerprints[(bit >> 6) & (words - 1)] |= U64(1) << (bit & 63);
            }
        }
        std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) { return a.total() < b.total(); });
    }

    U128 largest_pair() const { return pairs.empty() ? 0 : pairs.back().total(); }
    bool pair_residue(U64 total) const { return residues[total & mask]; }

    std::vector<int> find(U128 total, int terms) const {
        if (pairs.empty() || total < static_cast<unsigned>(terms)) return {};
        if (terms == 2) {
            if (total > largest_pair() || !pair_residue(static_cast<U64>(total))) return {};
            const U64 bit = fingerprint(total);
            if (!(fingerprints[(bit >> 6) & (fingerprints.size() - 1)] & (U64(1) << (bit & 63)))) return {};
            const auto it = std::lower_bound(pairs.begin(), pairs.end(), total,
                                             [](const Pair& p, U128 key) { return p.total() < key; });
            if (it != pairs.end() && it->total() == total) return {it->i, it->j};
        } else if (terms == 3 || terms == 4) {
            if (!possible_at_small_prime(total, terms, 64, 8) || !possible_at_small_prime(total, terms, 729, 9) ||
                !possible_at_small_prime(total, terms, mod7, 7)) return {};
        } else throw std::logic_error("unsupported sum length");
        if (terms == 3) {
            for (std::size_t i = 1; i < powers.size() && powers[i] + U128(2) <= total; ++i) {
                auto pair = find(total - powers[i], 2);
                if (!pair.empty()) { pair.push_back(static_cast<int>(i)); return pair; }
            }
        } else if (terms == 4) {
            const auto end = std::upper_bound(pairs.begin(), pairs.end(), total - 2,
                                              [](U128 key, const Pair& p) { return key < p.total(); });
            if (end == pairs.begin()) return {};
            std::size_t low = 0, high = static_cast<std::size_t>(end - pairs.begin() - 1);
            while (low <= high) {
                const U128 sum = pairs[low].total() + pairs[high].total();
                if (sum == total) return {pairs[low].i, pairs[low].j, pairs[high].i, pairs[high].j};
                if (sum < total) ++low;
                else if (high == 0) break;
                else --high;
            }
        }
        return {};
    }

private:
    static U64 fingerprint(U128 total) {
        U64 key = static_cast<U64>(total) ^ (static_cast<U64>(total >> 64) * 0x9e3779b97f4a7c15ULL);
        key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
        key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
        return key ^ (key >> 31);
    }

    static bool possible_at_small_prime(U128 total, int terms, int sixth_power, int modulus) {
        while (total % sixth_power == 0) total /= sixth_power;
        const U128 residue = total % modulus;
        return residue >= 1 && residue <= static_cast<unsigned>(terms);
    }

    std::vector<U128> powers;
    std::vector<Pair> pairs;
    std::vector<U64> fingerprints;
    std::array<bool, mask + 1> residues{};
};

int first_positive(Progression p) { return p.residue == 0 ? p.modulus : p.residue; }

struct Search {
    explicit Search(int bound) : powers(bound + 1), ordinary((bound - 1) / 42) {
        for (int i = 1; i <= bound; ++i) powers[i] = sixth(i);
    }

    bool check(int index, U128 residual, int f, int a, int b = 0, int c = 0) {
        ++probes[index];
        const U128 quotient = residual / scale;
        if (quotient * scale != residual) throw std::logic_error("CRT residual is not divisible by 42^6");
        const auto values = ordinary.find(quotient, 4 - (b != 0) - (c != 0));
        if (values.empty()) return false;
        if (b && c) candidate = {a, b, c, 42 * values[0], 42 * values[1], f};
        else if (b) candidate = {a, b, 42 * values[0], 42 * values[1], 42 * values[2], f};
        else candidate = {a, 42 * values[0], 42 * values[1], 42 * values[2], 42 * values[3], f};
        U128 total = 0;
        for (std::size_t i = 0; i < 5; ++i) total += powers[candidate[i]];
        if (total != powers[f]) throw std::logic_error("invalid search hit");
        return true;
    }

    bool run(int first, int last) {
        const auto roots = sixth_roots_mod_7_6();
        const U128 pair_cap = U128(ordinary.largest_pair()) * scale;
        const U128 pair_min = 2 * U128(scale);
        for (int f = first; f <= last; ++f) {
            if (std::gcd(f, 42) != 1) continue;
            ++rhs;
            std::array<std::vector<Progression>, 4> classes;
            for (int r : roots) {
                const int residue = static_cast<int>(U64(r) * f % mod7);
                for (int a = residue; a < f; a += mod7) {
                    ++unit_pairs;
                    const int index = branch(f, a);
                    if (index < 0) continue;
                    ++branch_pairs[index];
                    if (index == 1) ++branch_pairs[4];
                    const U128 rem = powers[f] - powers[a];
                    if (index == 0) {
                        if (check(index, rem, f, a)) return true;
                        continue;
                    }
                    const int bits = index == 1 ? 3 : index == 2 ? 2 : 1;
                    if (classes[bits].empty()) classes[bits] = other_units(f, bits);
                    for (const auto p : classes[bits]) {
                        for (int b = first_positive(p); b < f && powers[b] < rem; b += p.modulus) {
                            if (check(index, rem - powers[b], f, a, b)) return true;
                        }
                    }
                    if (index != 1 || pair_cap == 0) continue;
                    if (classes[1].empty()) classes[1] = other_units(f, 1);
                    if (classes[2].empty()) classes[2] = other_units(f, 2);
                    for (const auto p : classes[2]) {
                        for (int b = first_positive(p); b < f && powers[b] < rem; b += p.modulus) {
                            const U128 after_b = rem - powers[b];
                            if (after_b <= pair_min) break;
                            for (const auto q : classes[1]) {
                                for (int c = first_positive(q); c < f && powers[c] <= after_b - pair_min; c += q.modulus) {
                                    const U128 target = after_b - powers[c];
                                    if (target > pair_cap) continue;
                                    ++before_pair_residue;
                                    // CRT guarantees target is a multiple of scale. Recover the low
                                    // bits after division in Z/2^64 before doing a full division.
                                    const U64 low = static_cast<U64>(target >> 6) * inverse_scale_odd;
                                    if (ordinary.pair_residue(low) && check(4, target, f, a, b, c)) return true;
                                }
                            }
                        }
                    }
                }
            }
        }
        return false;
    }

    std::vector<U128> powers;
    OrdinarySums ordinary;
    std::array<U64, 5> branch_pairs{}, probes{};
    U64 rhs = 0, unit_pairs = 0, before_pair_residue = 0;
    std::array<int, 6> candidate{};
};

void selftest() {
    const OrdinarySums sums(12);
    for (int terms = 2; terms <= 4; ++terms) {
        const U128 target = (terms - 1) * sixth(3) + sixth(12);
        const auto values = sums.find(target, terms);
        U128 actual = 0;
        for (int i : values) actual += sixth(i);
        if (values.size() != static_cast<unsigned>(terms) || actual != target || !sums.find(1, terms).empty()) {
            throw std::logic_error("ordinary sum control failed");
        }
    }
    const OrdinarySums wide(1600);
    const U128 target = 2 * sixth(1600);
    if (target <= UINT64_MAX || wide.find(target, 2) != std::vector<int>{1600, 1600} ||
        (static_cast<U64>((target * scale) >> 6) * inverse_scale_odd & mask) != (target & mask)) {
        throw std::logic_error("wide pair and power-of-two filter control failed");
    }
    const auto roots = sixth_roots_mod_7_6();
    for (int f : {43, 5323, 59999}) {
        std::vector<bool> roots_for_f(f);
        for (int r : roots) {
            for (int a = static_cast<int>(U64(r) * f % mod7); a < f; a += mod7) roots_for_f[a] = true;
        }
        for (int a = 1; a < f; ++a) {
            if (roots_for_f[a] != ((sixth(f) - sixth(a)) % mod7 == 0)) {
                throw std::logic_error("7-adic lift and exhaustive scan disagree");
            }
        }
        for (int bits = 1; bits <= 3; ++bits) {
            std::vector<bool> generated(f);
            for (const auto p : other_units(f, bits)) {
                for (int a = first_positive(p); a < f; a += p.modulus) generated[a] = true;
            }
            for (int a = 1; a < f; ++a) {
                const bool at2 = (bits & 1) ? a % 2 && (sixth(f) - sixth(a)) % 64 == 0 : a % 2 == 0;
                const bool at3 = (bits & 2) ? a % 3 && (sixth(f) - sixth(a)) % 729 == 0 : a % 3 == 0;
                if (generated[a] != (a % 7 == 0 && at2 && at3)) {
                    throw std::logic_error("CRT and exhaustive scan disagree");
                }
            }
        }
    }
}

template <class T> void print_array(const T& values) {
    std::cout << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << values[i];
    }
    std::cout << ']';
}

int main(int argc, char** argv) {
    static_assert(scale == 42ULL * 42 * 42 * 42 * 42 * 42);
    try {
        if (argc == 2 && std::string(argv[1]) == "--selftest") {
            selftest();
            std::cout << "All exact search controls passed.\n";
            return 0;
        }
        if (argc != 3) throw std::invalid_argument("usage: search_crt_five FIRST_F LAST_F");
        const int first = std::stoi(argv[1]), last = std::stoi(argv[2]);
        if (first < 1 || last < first || last > max_bound) throw std::invalid_argument("require 1 <= FIRST_F <= LAST_F <= 250000");
        Search search(last);
        const bool hit = search.run(first, last);
        std::cout << "{\"first_f\":" << first << ",\"last_f\":" << last << ",\"rhs_tested\":" << search.rhs
                  << ",\"unit_pairs_mod_7_6\":" << search.unit_pairs << ",\"branch_pairs\":";
        print_array(search.branch_pairs);
        std::cout << ",\"ordinary_sum_probes\":";
        print_array(search.probes);
        std::cout << ",\"branch5_before_pair_residue\":" << search.before_pair_residue << ",\"candidate\":";
        if (hit) print_array(search.candidate); else std::cout << "null";
        std::cout << "}\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
