#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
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

int main(int argc, char** argv) {
    try {
        if (argc < 2 || argc > 3) throw std::invalid_argument("usage: search_joint_residuals MAX [MIN]");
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
