// Count the reduced positive definite forms of fundamental discriminant -4m,
// for even squarefree m, by sieving the values m + b^2.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using u64 = std::uint64_t;
using u32 = std::uint32_t;

static u64 isqrt(u64 n) {
    u64 s = static_cast<u64>(std::sqrt(static_cast<long double>(n)));
    while ((s + 1) * (s + 1) <= n) ++s;
    while (s * s > n) --s;
    return s;
}

static u64 power_mod(u64 a, u64 e, u64 p) {
    u64 x = 1;
    while (e) {
        if (e & 1) x = x * a % p;
        a = a * a % p;
        e >>= 1;
    }
    return x;
}

static u64 tonelli(u64 a, u64 p) {
    if (p % 4 == 3) return power_mod(a, (p + 1) / 4, p);
    u64 odd = p - 1;
    unsigned s = 0;
    while (!(odd & 1)) { odd >>= 1; ++s; }
    u64 z = 2;
    while (power_mod(z, (p - 1) / 2, p) != p - 1) ++z;
    u64 c = power_mod(z, odd, p);
    u64 x = power_mod(a, (odd + 1) / 2, p);
    u64 t = power_mod(a, odd, p);
    while (t != 1) {
        u64 w = t;
        unsigned j = 0;
        do { w = w * w % p; ++j; } while (w != 1);
        if (j >= s) throw std::logic_error("invalid square residue");
        const u64 b = power_mod(c, u64{1} << (s - j - 1), p);
        x = x * b % p;
        c = b * b % p;
        t = t * c % p;
        s = j;
    }
    return x;
}

struct Root {
    u32 prime;
    u32 residue;
};

static std::vector<Root> roots(u64 m, u32 limit) {
    std::vector<bool> composite(limit / 2 + 1, false);
    for (u64 p = 3; p * p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        for (u64 j = p * p; j <= limit; j += 2 * p) composite[j / 2] = true;
    }
    std::vector<Root> r;
    r.push_back({2, 0});
    for (u32 p = 3; p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        const u64 a = (p - m % p) % p;
        if (!a) {
            if (m % (static_cast<u64>(p) * p) == 0)
                throw std::invalid_argument("m must be squarefree");
            r.push_back({p, 0});
        } else if (power_mod(a, (p - 1) / 2, p) == 1) {
            const auto s = static_cast<u32>(tonelli(a, p));
            if (static_cast<u64>(s) * s % p != a)
                throw std::logic_error("square root check failed");
            r.push_back({p, s});
            r.push_back({p, p - s});
        }
    }
    return r;
}

struct Line {
    u64 remainder = 0;
    std::array<u32, 15> primes{};
    std::array<std::uint8_t, 15> exponents{};
    std::uint8_t count = 0;
};

static u64 count_divisors(const Line& f, unsigned j, u64 a, u64 lower, u64 upper, u64 n) {
    if (j == f.count) {
        if (a < lower) return 0;
        return lower == 1 || a == lower || a * a == n ? 1 : 2;
    }
    u64 total = 0;
    for (unsigned i = 0; i <= f.exponents[j] && a <= upper; ++i) {
        total += count_divisors(f, j + 1, a, lower, upper, n);
        if (a > upper / f.primes[j]) break;
        a *= f.primes[j];
    }
    return total;
}

static u64 count_block(u64 m, u64 start, u64 stop, const std::vector<Root>& rs, u32 limit) {
    std::vector<Line> f(stop - start);
    for (u64 b = start; b < stop; ++b) f[b - start].remainder = m + b * b;
    for (auto [p,r] : rs) {
        const u64 first = start + (r + p - start % p) % p;
        for (u64 b = first; b < stop; b += p) {
            auto& x = f[b - start];
            if (x.remainder % p) throw std::logic_error("sieve yielded an invalid factor");
            std::uint8_t e = 0;
            do { x.remainder /= p; ++e; } while (x.remainder % p == 0);
            if (x.count == x.primes.size()) throw std::logic_error("too many factors");
            x.primes[x.count] = p;
            x.exponents[x.count] = e;
            ++x.count;
        }
    }
    u64 sum = 0;
    for (u64 b = start; b < stop; ++b) {
        const auto& v = f[b - start];
        if (v.remainder != 1 && v.remainder <= limit)
            throw std::logic_error("unaccounted small factor");
        const u64 n = m + b * b;
        const u64 upper = isqrt(n);
        sum += count_divisors(v, 0, 1, std::max(u64{1}, 2 * b), upper, n);
    }
    return sum;
}

static u64 class_number(u64 m, int threads) {
    const u64 max_b = isqrt(m / 3);
    const auto bound = static_cast<u32>(isqrt(m + max_b * max_b));
    const auto rs = roots(m, bound);
    constexpr u64 block = 1 << 19;
    u64 count = 0;
    #pragma omp parallel for reduction(+:count) schedule(dynamic) num_threads(threads)
    for (std::int64_t a = 0; a <= static_cast<std::int64_t>(max_b); a += block) {
        const u64 b = static_cast<u64>(a);
        count += count_block(m, b, std::min(b + block, max_b + 1), rs, bound);
    }
    return count;
}

static u64 naive(u64 m) {
    u64 total = 0;
    for (u64 b = 0; 3*b*b <= m; ++b) {
        const u64 n = m + b*b;
        for (u64 a = std::max(u64{1}, 2*b); a*a <= n; ++a) {
            if (n % a == 0)
                total += (!b || a == 2*b || a*a == n) ? 1 : 2;
        }
    }
    return total;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--selftest") {
        for (u64 m = 6; m < 1800; m += 4) {
            bool squarefree = true;
            for (u64 p = 3; p * p <= m; p += 2)
                if (m % (p * p) == 0) squarefree = false;
            if (!squarefree) continue;
            if (class_number(m, 1) != naive(m))
                throw std::logic_error("brute reduced-form count disagreed");
        }
        std::cout << "verified small reduced-form counts\n";
        return 0;
    }
    if (argc < 2 || argc > 3) throw std::invalid_argument("m and optional thread count");
    const u64 m = std::stoull(argv[1]);
    const int threads = argc == 3 ? std::stoi(argv[2]) : 4;
    if (m < 6 || m >= 100000000000000000ULL || m % 4 != 2 || threads < 1)
        throw std::invalid_argument("use squarefree even m in range, and positive thread count");
    const u64 h = class_number(m, threads);
    std::cout << "{\"M\":" << m << ",\"b_max\":" << isqrt(m / 3)
              << ",\"class_number\":" << h << "}\n";
}
