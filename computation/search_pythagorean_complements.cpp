#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Int = std::uint64_t;
using Wide = __uint128_t;

static Wide sixth(Int x) {
    auto cube = Wide(x)*x*x;
    return cube*cube;
}

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::invalid_argument("usage: search_pythagorean_complements MAX");
        const int high = std::stoi(argv[1]);
        if (high < 1 || high > 60000) throw std::invalid_argument("require 1 <= MAX <= 60000");
        constexpr std::array<int, 15> primes{13,19,31,37,43,61,5,11,17,23,29,41,47,53,59};
        using Residues = std::array<int, primes.size()>;
        std::array<std::array<bool, 61>, primes.size()> allowed{};
        for (std::size_t j = 0; j < primes.size(); ++j)
            for (int a = 0; a < primes[j]; ++a)
                allowed[j][(3*a*a) % primes[j]] = true;
        std::vector<int> values;
        std::vector<Wide> powers;
        std::vector<Residues> residues;
        for (int n = 1; n <= high; ++n) {
            if (std::gcd(n,42) != 1) continue;
            values.push_back(n);
            powers.push_back(sixth(n));
            Residues row{};
            for (std::size_t j = 0; j < primes.size(); ++j) row[j] = powers.back() % primes[j];
            residues.push_back(row);
        }
        constexpr std::size_t indexed = 6;
        const std::size_t words = (values.size() + 63) / 64;
        std::array<std::vector<std::vector<Int>>, indexed> masks;
        for (std::size_t k = 0; k < indexed; ++k) {
            masks[k].assign(primes[k], std::vector<Int>(words));
            for (int r = 0; r < primes[k]; ++r)
                for (std::size_t l = 0; l < values.size(); ++l)
                    if (allowed[k][(r + residues[l][k]) % primes[k]])
                        masks[k][r][l / 64] |= Int(1) << (l % 64);
        }
        const Int n = values.size();
        const Int tested = n*(n + 1)*(n + 2)/6;
        Int passed = 0, hits = 0;
        auto square = [](Int x) { return Wide(x)*x; };
        for (std::size_t i = 0; i < values.size(); ++i) {
            for (std::size_t j = i; j < values.size(); ++j) {
                Residues pair{};
                for (std::size_t k = 0; k < primes.size(); ++k)
                    pair[k] = (residues[i][k] + residues[j][k]) % primes[k];
                auto common = std::gcd(values[i],values[j]);
                std::array<const std::vector<Int>*, indexed> matching{};
                for (std::size_t k = 0; k < indexed; ++k)
                    matching[k] = &masks[k][pair[k]];
                for (std::size_t word = j / 64; word < words; ++word) {
                    Int bits = ~Int(0);
                    if (word == j / 64) bits <<= j % 64;
                    for (const auto* mask : matching) bits &= (*mask)[word];
                    while (bits) {
                        const auto bit = static_cast<std::size_t>(__builtin_ctzll(bits));
                        const std::size_t l = word * 64 + bit;
                        bits &= bits - 1;
                        bool keep = true;
                        for (std::size_t k = indexed; k < primes.size(); ++k) {
                            if (!allowed[k][(pair[k] + residues[l][k]) % primes[k]]) {
                                keep = false;
                                break;
                            }
                        }
                        if (!keep || std::gcd(common,values[l]) != 1) continue;
                        ++passed;
                        const auto quotient = (powers[i] + powers[j] + powers[l])/3;
                        Int root = std::sqrt(static_cast<long double>(quotient));
                        while (square(root) < quotient) ++root;
                        while (root && square(root - 1) >= quotient) --root;
                        if (square(root) != quotient) continue;
                        std::cout << values[i] << ',' << values[j] << ',' << values[l] << ',' << root << '\n';
                        ++hits;
                    }
                }
            }
        }
        std::cerr << "{\"bound\":" << high << ",\"tested\":" << tested << ",\"modular_passed\":"
                  << passed << ",\"hits\":" << hits << "}\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
