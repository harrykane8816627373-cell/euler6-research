// Generate smooth norms x^2-D in the real quadratic field of D.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Wide = __int128_t;
using UnsignedWide = __uint128_t;

struct Prime {
    int p;
    int root;
    int weight;
};

static Wide from_big(const mpz_class& value) {
    UnsignedWide result = 0;
    if (mpz_sizeinbase(value.get_mpz_t(), 2) > 126)
        throw std::runtime_error("polynomial coefficients exceed the integer width");
    mpz_export(&result, nullptr, 1, sizeof(result), 0, 0, value.get_mpz_t());
    return value < 0 ? -static_cast<Wide>(result) : static_cast<Wide>(result);
}

static mpz_class to_big(Wide value) {
    UnsignedWide absolute = value < 0 ? -value : value;
    mpz_class result;
    mpz_import(result.get_mpz_t(), 1, 1, sizeof(absolute), 0, 0, &absolute);
    return value < 0 ? -result : result;
}

static int modulo(Wide n, int p) {
    int remainder = static_cast<int>(n % p);
    return remainder < 0 ? remainder + p : remainder;
}

static int inverse(int n, int p) {
    int old_r = p, r = n, old_s = 0, s = 1;
    while (r) {
        int q = old_r / r;
        int remainder = old_r - q * r;
        int coeff = old_s - q * s;
        old_r = r;
        r = remainder;
        old_s = s;
        s = coeff;
    }
    if (old_r != 1) throw std::runtime_error("inverse of nonunit");
    return old_s < 0 ? old_s + p : old_s;
}

static std::uint64_t random_word(std::uint64_t& state) {
    std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void strike(std::vector<int>& scores, int radius, int root, int p, int weight) {
    for (int i = (root + radius) % p; i < static_cast<int>(scores.size()); i += p)
        scores[i] -= weight;
}

static void strike_powers(std::vector<int>& scores, int radius, int root, const Prime& prime,
                          Wide a, Wide b, Wide c) {
    const int p = prime.p;
    strike(scores, radius, root, p, prime.weight);
    if (p <= 3 || p > 43) return;
    int modulus = p;
    int derivative = inverse(modulo(2 * (a * root + b), p), p);
    while (modulus <= 8192 / p) {
        Wide value = (a * root + 2 * b) * root + c;
        root += modulo(-derivative * (value / modulus), p) * modulus;
        modulus *= p;
        strike(scores, radius, root, modulus, prime.weight);
    }
}

static std::string relations(const mpz_class& d, Wide center, const std::vector<Prime>& primes,
                             const std::vector<int>& pool, int radius, int terms,
                             const Prime* forced, std::uint64_t seed) {
    Wide a = 1, b = 0;
    std::vector<int> a_support;
    if (forced) {
        a = forced->p;
        b = random_word(seed) & 1 ? forced->root : forced->p - forced->root;
        a_support.push_back(forced->p);
    }
    for (int i = 0; i < terms; ++i) {
        const Prime& prime = primes[pool[random_word(seed) % pool.size()]];
        if (modulo(a, prime.p) == 0) {
            --i;
            continue;
        }
        const int root = random_word(seed) & 1 ? prime.root : prime.p - prime.root;
        int digit = modulo(static_cast<Wide>(root - modulo(b, prime.p)) *
                           inverse(modulo(a, prime.p), prime.p), prime.p);
        b += a * digit;
        a *= prime.p;
        a_support.push_back(prime.p);
    }
    if (center) {
        b += a * ((center - b + a / 2) / a);
    } else if (b > a / 2) {
        b -= a;
    }
    const mpz_class big_b = to_big(b);
    const Wide c = from_big((big_b * big_b - d) / to_big(a));
    std::vector<int> scores(2 * radius + 1);
    for (int t = -radius; t <= radius; ++t) {
        Wide value = (a * t + 2 * b) * t + c;
        scores[t + radius] = static_cast<int>(16 * std::log2(std::fabs(static_cast<long double>(value))));
    }
    for (const auto& prime : primes) {
        const int p = prime.p;
        int A = modulo(a, p), B = modulo(b, p);
        if (!A) {
            int root = modulo(-static_cast<Wide>(modulo(c,p)) * inverse(modulo(2*b,p),p),p);
            strike_powers(scores, radius, root, prime, a, b, c);
        } else {
            int inv = inverse(A, p);
            int root = modulo(static_cast<Wide>(prime.root - B) * inv, p);
            strike_powers(scores, radius, root, prime, a, b, c);
            if (prime.root) {
                root = modulo(-static_cast<Wide>(prime.root + B) * inv, p);
                strike_powers(scores, radius, root, prime, a, b, c);
            }
        }
    }
    std::string out;
    for (int t = -radius; t <= radius; ++t) {
        // The sieve can omit candidates. Every emitted factorization is checked exactly.
        if (scores[t + radius] > 16 * 11) continue;
        Wide value = (a * t + 2 * b) * t + c;
        if (value < 0) value = -value;
        std::vector<std::pair<int,int>> factors;
        for (const auto& prime : primes) {
            int p = prime.p;
            if (value % p) continue;
            int exponent = 0;
            do { value /= p; ++exponent; } while (value % p == 0);
            factors.emplace_back(p, exponent);
            if (value == 1) break;
        }
        if (value != 1) continue;
        out += to_big(b + a * t).get_str();
        for (int p : a_support) out += " " + std::to_string(p) + ":1";
        for (auto [p, e] : factors) out += " " + std::to_string(p) + ":" + std::to_string(e);
        out += '\n';
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc < 8 || argc > 9)
        throw std::runtime_error("start count radius [prime pool lo hi] terms threads [forced prime]");
    const int start = std::stoi(argv[1]), count = std::stoi(argv[2]), radius = std::stoi(argv[3]);
    const int lo = std::stoi(argv[4]), hi = std::stoi(argv[5]), terms = std::stoi(argv[6]), threads = std::stoi(argv[7]);
    mpz_class d, root;
    std::cin >> d;
    if (d == 0) throw std::runtime_error("nonzero quadratic radicand required");
    const mpz_class absolute_d = abs(d);
    mpz_sqrt(root.get_mpz_t(), absolute_d.get_mpz_t());
    const Wide center = d > 0 ? from_big(root) : 0;
    std::vector<Prime> primes;
    int p, r;
    while (std::cin >> p >> r) primes.push_back({p, r, static_cast<int>(std::lround(16 * std::log2(p)))});
    const Prime* forced = nullptr;
    if (argc == 9) {
        const int mandatory = std::stoi(argv[8]);
        const auto found = std::find_if(primes.begin(), primes.end(), [mandatory](const Prime& prime) {
            return prime.p == mandatory;
        });
        if (found == primes.end() || !found->root) throw std::runtime_error("missing forced split prime");
        forced = &*found;
    }
    std::vector<int> pool;
    for (int i = 0; i < static_cast<int>(primes.size()); ++i)
        if (primes[i].p >= lo && primes[i].p <= hi) pool.push_back(i);
    if (start < 0 || count < 1 || radius < 1 || terms < 1 || static_cast<int>(pool.size()) < terms ||
        threads < 1 || hi < 5)
        throw std::runtime_error("invalid sieve parameters");
    const double log_radius = std::log2(static_cast<double>(radius) + 1);
    const double log_a = terms * std::log2(hi) + (forced ? std::log2(forced->p) : 0);
    if (log_a + 2 * log_radius > 124 || std::log2(static_cast<long double>(from_big(root))) + log_radius > 124)
        throw std::runtime_error("norm polynomial would exceed the integer width");
    #pragma omp parallel for schedule(dynamic, 16) num_threads(threads)
    for (int i = start; i < start + count; ++i) {
        const std::string output = relations(d, center, primes, pool, radius, terms, forced, i);
        if (!output.empty()) {
            #pragma omp critical
            std::cout << output;
        }
    }
}
