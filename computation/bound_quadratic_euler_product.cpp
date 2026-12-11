// Upper-bound a finite quadratic Euler product at s = 33/32 using only integers.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using Wide = __uint128_t;

static std::string decimal(Wide n) {
    std::string result;
    do {
        result.insert(result.begin(), char('0' + n % 10));
        n /= 10;
    } while (n);
    return result;
}

static u64 root_ceiling(unsigned n) {
    mpz_class input(n), root;
    input <<= 32 * 20;
    int exact = mpz_root(root.get_mpz_t(), input.get_mpz_t(), 32);
    return root.get_ui() + !exact;
}

int main(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("use: quadratic_euler_upper DISC PRIME_BOUND");
    const mpz_class disc(argv[1]);
    const auto requested = std::stoul(argv[2]);
    if (requested < 2 || requested > 1000000000)
        throw std::invalid_argument("prime bound must be in [2, 1000000000]");
    const auto limit = static_cast<unsigned>(requested);
    std::vector<bool> composite(limit / 2 + 1);
    for (u64 p = 3; p * p <= limit; p += 2)
        if (!composite[p / 2])
            for (u64 n = p * p; n <= limit; n += 2 * p)
                composite[n / 2] = true;
    constexpr Wide scale = Wide(1) << 64;
    constexpr u64 root_scale = u64(1) << 20;
    Wide upper = scale;
    u64 counts[3]{};
    unsigned last = 0;
    u64 root = 0;
    auto process = [&](unsigned p) {
        const int chi = mpz_kronecker_ui(disc.get_mpz_t(), p);
        if (chi < -1 || chi > 1) throw std::logic_error("invalid Kronecker symbol");
        ++counts[chi + 1];
        if (chi == 1) return;
        const int shift = std::max(0, int(std::bit_width(p)) - 8);
        const unsigned right = ((p >> shift) + 1) << shift;
        if (last != right) {
            root = root_ceiling(right);
            last = right;
        }
        const u64 unit = p * root;
        const u64 denominator = unit + (chi == -1 ? root_scale : 0);
        upper = (upper * (unit - root_scale) + denominator - 1) / denominator;
    };
    process(2);
    for (unsigned p = 3; p <= limit; p += 2)
        if (!composite[p / 2]) process(p);
    std::cout << "{\"discriminant\":\"" << disc << "\",\"prime_bound\":" << limit
              << ",\"upper_numerator\":\"" << decimal(upper)
              << "\",\"upper_denominator\":\"" << decimal(scale)
              << "\",\"kronecker_counts\":[" << counts[0] << ',' << counts[1] << ',' << counts[2]
              << "]}\n";
}
