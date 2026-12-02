#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::uint64_t;
using Wide = __uint128_t;

constexpr std::array<int, 23> primes{
    2, 3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71,
    79, 83, 103, 127, 139, 151, 163, 167, 179, 191, 199,
};

int unit_mask(int n) {
    return (n % 2 != 0) | ((n % 3 != 0) << 1) | ((n % 7 != 0) << 2);
}

Wide sixth(Integer n) {
    const Wide cubed = Wide(n)*n*n;
    return cubed*cubed;
}

std::string decimal(Wide n) {
    std::string digits;
    do {
        digits += char('0' + n % 10);
        n /= 10;
    } while (n);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

class LocalTest {
public:
    LocalTest() {
        for (int p : primes) {
            if (p <= 3) continue;
            sums[p].resize(p);
            for (int x = 0; x < p; ++x)
                for (int y = 0; y < p; ++y)
                    sums[p][(sixth(x) % p + sixth(y) % p) % p] = true;
        }
    }

    template<class Value>
    bool passes(Value n, int p) const {
        int valuation = 0;
        for (; n % p == 0; n /= p) ++valuation;
        if (p == 2) {
            return (valuation % 6 == 0 && n % 8 == 1) ||
                   (valuation % 6 == 1 && n % 4 == 1);
        }
        if (valuation % 6 != 0) return false;
        if (p == 3) return n % 9 == 1 || n % 9 == 2;
        return sums[p][n % p];
    }

private:
    std::array<std::vector<bool>, 200> sums;
};

template<class Value>
void enumerate(int low, int high) {
    std::vector<Value> powers(high+1);
    std::vector<int> masks(high+1);
    for (int n = 1; n <= high; ++n) {
        powers[n] = sixth(n);
        masks[n] = unit_mask(n);
    }
    const LocalTest local;
    Integer tested = 0, pass2 = 0, pass3 = 0, pass7 = 0, emitted = 0;
    for (int f = low; f <= high; ++f) {
        if (masks[f] != 7) continue;
        for (int c = 1; c < f; ++c) {
            const auto after_c = powers[f]-powers[c];
            for (int b = 1; b <= c && powers[b] < after_c; ++b) {
                if (masks[b] & masks[c]) continue;
                const auto after_b = after_c-powers[b];
                const int used = masks[b] | masks[c];
                for (int a = 1; a <= b && powers[a] < after_b; ++a) {
                    if (masks[a] & used) continue;
                    ++tested;
                    const auto n = after_b-powers[a];
                    if (!local.passes(n, 2)) continue;
                    ++pass2;
                    if (!local.passes(n, 3)) continue;
                    ++pass3;
                    if (!local.passes(n, 7)) continue;
                    ++pass7;
                    bool passed = true;
                    for (int p : primes) {
                        if (p > 7 && !local.passes(n, p)) {
                            passed = false;
                            break;
                        }
                    }
                    if (!passed) continue;
                    ++emitted;
                    std::cout << f << ',' << a << ',' << b << ',' << c << ',' << decimal(n) << '\n';
                }
            }
        }
    }
    std::cerr << "{\"min_f\":" << low << ",\"max_f\":" << high << ",\"tested\":" << tested
              << ",\"pass2\":" << pass2 << ",\"pass3\":" << pass3 << ",\"pass7\":" << pass7
              << ",\"emitted\":" << emitted << "}\n";
}

void enumerate_ratio(int f, int a, int denominator_bound) {
    if (f <= a || a <= 0 || a % 42 || std::gcd(f, a) != 1 ||
        denominator_bound < 1 || std::int64_t(f) * denominator_bound > 20000)
        throw std::invalid_argument("require coprime F > A > 0, 42 dividing A, and 1 <= Q with F*Q <= 20000");
    auto high = f * denominator_bound;
    std::vector<Wide> powers(high + 1);
    for (int n = 1; n <= high; ++n) powers[n] = sixth(n);
    const LocalTest local;
    Integer tested = 0, emitted = 0;
    for (int q = 1; q <= denominator_bound; ++q) {
        if (std::gcd(q, 42*31) != 1) continue;
        int F = q*f, A = q*a;
        auto difference = powers[F] - powers[A];
        for (int b = 42; b < F && powers[b] < difference; b += 42) {
            auto after_b = difference - powers[b];
            for (int c = 1; c < F && powers[c] < after_b; ++c) {
                if ((c % 42 == 0 && c < b) || std::gcd(std::gcd(b, c), q) != 1) continue;
                ++tested;
                auto R = after_b - powers[c];
                bool passes = true;
                for (int p : primes) {
                    if (!local.passes(R, p)) {
                        passes = false;
                        break;
                    }
                }
                if (!passes) continue;
                ++emitted;
                std::cout << q << ',' << b << ',' << c << ',' << decimal(R) << '\n';
            }
        }
    }
    std::cerr << "{\"F\":" << f << ",\"A\":" << a << ",\"denominator_bound\":" << denominator_bound
              << ",\"tested\":" << tested << ",\"emitted\":" << emitted << "}\n";
}

void enumerate_cube_anchors(int high) {
    if (high < 2 || high > 20000)
        throw std::invalid_argument("require 2 <= MAX <= 20000");
    constexpr std::array<int, 10> cube_primes{13,19,31,37,43,61,67,73,79,97};
    std::array<std::array<bool, 100>, cube_primes.size()> allowed{};
    for (std::size_t j = 0; j < cube_primes.size(); ++j) {
        int p = cube_primes[j];
        for (int u = 0; u < p; ++u) allowed[j][(u*u*u) % p] = true;
    }
    std::vector<Wide> powers(high + 1);
    std::vector<int> masks(high + 1);
    for (int n = 1; n <= high; ++n) {
        powers[n] = sixth(n);
        masks[n] = unit_mask(n);
    }
    auto cube = [](Integer n) { return Wide(n)*n*n; };
    Integer tested = 0, after_moduli = 0, emitted = 0;
    for (int F = 2; F <= high; ++F) {
        if (masks[F] != 7) continue;
        std::vector<int> values;
        for (int n = 1; n < F; ++n) {
            if ((masks[n] & 1) && powers[n] % 64 != powers[F] % 64) continue;
            if ((masks[n] & 2) && powers[n] % 729 != powers[F] % 729) continue;
            if ((masks[n] & 4) && powers[n] % 117649 != powers[F] % 117649) continue;
            values.push_back(n);
        }
        for (std::size_t i = 0; i < values.size(); ++i) {
            int A = values[i];
            auto difference = powers[F] - powers[A];
            for (std::size_t k = i; k < values.size(); ++k) {
                int B = values[k];
                if (powers[B] >= difference) break;
                if ((masks[A] & masks[B]) || std::gcd(std::gcd(F,A),B) != 1) continue;
                ++tested;
                auto R = difference - powers[B];
                bool passes = true;
                for (std::size_t j = 0; j < cube_primes.size(); ++j) {
                    if (!allowed[j][R % cube_primes[j]]) {
                        passes = false;
                        break;
                    }
                }
                if (!passes) continue;
                ++after_moduli;
                Integer root = std::cbrt(static_cast<long double>(R));
                while (cube(root) < R) ++root;
                while (root && cube(root - 1) >= R) --root;
                if (cube(root) != R) continue;
                ++emitted;
                std::cout << F << ',' << A << ',' << B << ',' << root << '\n';
            }
        }
    }
    std::cerr << "{\"max_F\":" << high << ",\"tested\":" << tested
              << ",\"after_cube_moduli\":" << after_moduli << ",\"emitted\":" << emitted << "}\n";
}

void enumerate_positive_cube_pairs(int high) {
    if (high < 2 || high > 50000)
        throw std::invalid_argument("require 2 <= MAX <= 50000");
    const LocalTest local;
    std::vector<Integer> cubes(high + 1);
    std::vector<bool> squares(high + 1);
    for (int n = 1; n <= high; ++n) cubes[n] = Integer(n)*n*n;
    for (int n = 1; n*n <= high; ++n) squares[n*n] = true;
    Integer emitted = 0;
    for (int a = 2; a <= high; ++a) {
        for (int b = 1; b < a; ++b) {
            if (squares[a] && squares[b]) continue;
            const auto R = cubes[a] + cubes[b];
            bool passes = true;
            for (int p : primes) {
                if (!local.passes(R, p)) {
                    passes = false;
                    break;
                }
            }
            if (!passes || std::gcd(a,b) != 1) continue;
            ++emitted;
            std::cout << a << ',' << b << ',' << R << '\n';
        }
    }
    std::cerr << "{\"bound\":" << high << ",\"pairs\":" << Integer(high)*(high-1)/2
              << ",\"emitted\":" << emitted << "}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc == 5 && std::string(argv[1]) == "--ratio") {
            enumerate_ratio(std::stoi(argv[2]), std::stoi(argv[3]), std::stoi(argv[4]));
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--cube-anchor") {
            enumerate_cube_anchors(std::stoi(argv[2]));
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--positive-cubes") {
            enumerate_positive_cube_pairs(std::stoi(argv[2]));
            return 0;
        }
        if (argc < 2 || argc > 3)
            throw std::invalid_argument("usage: search_joint_residuals MAX [MIN] | --ratio F A Q | --cube-anchor MAX | --positive-cubes MAX");
        const int high = std::stoi(argv[1]);
        const int low = argc == 3 ? std::stoi(argv[2]) : 2;
        if (low < 2 || high < low || high > 4000)
            throw std::invalid_argument("require 2 <= MIN <= MAX <= 4000");
        if (high <= 1600) enumerate<Integer>(low, high);
        else enumerate<Wide>(low, high);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
