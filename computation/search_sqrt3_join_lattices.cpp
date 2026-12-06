// Parallel reduced-lattice search for simultaneous cubic parts of gamma * (u + v*sqrt(3))^6.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using I128 = __int128_t;
using I64 = std::int64_t;

static I128 parse_i128(const std::string& s) {
    bool neg = !s.empty() && s[0] == '-';
    I128 val = 0;
    for (std::size_t i = neg ? 1 : 0; i < s.size(); ++i) {
        val = val * 10 + (s[i] - '0');
    }
    return neg ? -val : val;
}

static std::string to_str(I128 x) {
    if (x == 0) return "0";
    bool neg = x < 0;
    if (neg) x = -x;
    std::string out;
    while (x > 0) {
        out.push_back(static_cast<char>('0' + static_cast<int>(x % 10)));
        x /= 10;
    }
    if (neg) out.push_back('-');
    std::reverse(out.begin(), out.end());
    return out;
}

static I128 iabs128(I128 x) { return x < 0 ? -x : x; }

// Exact floor(a / b) and ceil(a / b) for b > 0
static I128 floor_div(I128 a, I128 b) {
    I128 q = a / b;
    I128 r = a % b;
    if (r < 0) --q;
    return q;
}

static I128 ceil_div(I128 a, I128 b) {
    I128 q = a / b;
    I128 r = a % b;
    if (r > 0) ++q;
    return q;
}

static int mod_pos(I128 x, int p) {
    int r = static_cast<int>(x % p);
    return r < 0 ? r + p : r;
}

static I128 gcd128(I128 a, I128 b) {
    a = iabs128(a);
    b = iabs128(b);
    while (b != 0) {
        I128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

struct PrimeTable {
    int p;
    std::vector<std::uint8_t> ok; // size p * p
};

static PrimeTable build_prime_table(int p, int g0m, int g1m, int km) {
    PrimeTable pt;
    pt.p = p;
    pt.ok.assign(static_cast<std::size_t>(p * p), 0);
    std::vector<std::uint8_t> is_cube(p, 0);
    std::vector<std::uint8_t> is_k_cube(p, 0);
    for (int x = 0; x < p; ++x) {
        int c3 = static_cast<int>((1LL * x * x % p) * x % p);
        is_cube[c3] = 1;
        is_k_cube[static_cast<int>(1LL * km * c3 % p)] = 1;
    }
    auto mul3 = [p](std::pair<int, int> a, std::pair<int, int> b) -> std::pair<int, int> {
        int r = static_cast<int>((1LL * a.first * b.first + 3LL * a.second * b.second) % p);
        int i = static_cast<int>((1LL * a.first * b.second + 1LL * a.second * b.first) % p);
        return {r, i};
    };
    for (int u = 0; u < p; ++u) {
        for (int v = 0; v < p; ++v) {
            if (u == 0 && v == 0) continue;
            auto z2 = mul3({u, v}, {u, v});
            auto z4 = mul3(z2, z2);
            auto z6 = mul3(z4, z2);
            auto res = mul3({g0m, g1m}, z6);
            if (is_cube[res.first] && is_k_cube[res.second]) {
                pt.ok[static_cast<std::size_t>(u * p + v)] = 1;
            }
        }
    }
    return pt;
}

struct LatticeJob {
    int id;
    I128 b1x, b1y, b2x, b2y;
};

static int run_selftest() {
    // Self-test completeness of Cramer/linear-interval box enumeration on an oblique lattice
    // against brute-force scan over [-80, 80] x [0, 80].
    I128 b1x = 5, b1y = 3, b2x = -7, b2y = 11; // det = 55 - (-21) = 76
    I128 B = 80;
    I128 det = iabs128(b1x * b2y - b1y * b2x);
    I128 beta_max = ((iabs128(b1x) + iabs128(b1y)) * B) / det;
    std::vector<std::pair<int, int>> enum_pts, brute_pts;

    for (I128 beta = -beta_max; beta <= beta_max; ++beta) {
        I128 lo = -1000000, hi = 1000000;
        auto constrain = [&](I128 coeff, I128 min_v, I128 max_v) {
            if (coeff > 0) {
                lo = std::max(lo, ceil_div(min_v, coeff));
                hi = std::min(hi, floor_div(max_v, coeff));
            } else if (coeff < 0) {
                lo = std::max(lo, ceil_div(-max_v, -coeff));
                hi = std::min(hi, floor_div(-min_v, -coeff));
            } else {
                if (0 < min_v || 0 > max_v) hi = lo - 1;
            }
        };
        constrain(b1x, -B - beta * b2x, B - beta * b2x);
        constrain(b1y, 0 - beta * b2y, B - beta * b2y);
        for (I128 alpha = lo; alpha <= hi; ++alpha) {
            I128 u = alpha * b1x + beta * b2x;
            I128 v = alpha * b1y + beta * b2y;
            if (v > 0 || (v == 0 && u > 0)) {
                enum_pts.emplace_back(static_cast<int>(u), static_cast<int>(v));
            }
        }
    }
    for (int alpha = -200; alpha <= 200; ++alpha) {
        for (int beta = -200; beta <= 200; ++beta) {
            int u = alpha * 5 + beta * (-7);
            int v = alpha * 3 + beta * 11;
            if (std::abs(u) <= 80 && v >= 0 && v <= 80 && (v > 0 || (v == 0 && u > 0))) {
                brute_pts.emplace_back(u, v);
            }
        }
    }
    std::sort(enum_pts.begin(), enum_pts.end());
    std::sort(brute_pts.begin(), brute_pts.end());
    if (enum_pts != brute_pts || enum_pts.empty()) {
        std::cerr << "Selftest lattice mismatch!\n";
        return 1;
    }
    std::cout << "SELFTEST_OK points=" << enum_pts.size() << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        return run_selftest();
    }
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    // Input format:
    // B_str num_primes
    // For each prime: p g0_mod_p g1_mod_p K_mod_p
    // num_lattices
    // For each lattice: id b1x b1y b2x b2y
    std::string b_str;
    int num_primes = 0;
    if (!(std::cin >> b_str >> num_primes)) return 2;
    const I128 B = parse_i128(b_str);

    std::vector<PrimeTable> tables;
    tables.reserve(num_primes);
    for (int i = 0; i < num_primes; ++i) {
        int p, g0m, g1m, km;
        std::cin >> p >> g0m >> g1m >> km;
        tables.push_back(build_prime_table(p, g0m, g1m, km));
    }

    int num_lattices = 0;
    std::cin >> num_lattices;
    std::vector<LatticeJob> jobs(num_lattices);
    for (int i = 0; i < num_lattices; ++i) {
        std::string s1x, s1y, s2x, s2y;
        std::cin >> jobs[i].id >> s1x >> s1y >> s2x >> s2y;
        jobs[i].b1x = parse_i128(s1x);
        jobs[i].b1y = parse_i128(s1y);
        jobs[i].b2x = parse_i128(s2x);
        jobs[i].b2y = parse_i128(s2y);
    }

    std::uint64_t total_visited = 0;
    std::uint64_t total_parity_mod3 = 0;
    std::mutex out_mtx;
    std::vector<std::tuple<int, I128, I128>> survivors;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_visited, total_parity_mod3)
    for (int idx = 0; idx < num_lattices; ++idx) {
        const auto& job = jobs[idx];
        const I128 b1x = job.b1x, b1y = job.b1y, b2x = job.b2x, b2y = job.b2y;
        const I128 det = iabs128(b1x * b2y - b1y * b2x);
        if (det == 0) continue;
        const I128 beta_max = ((iabs128(b1x) + iabs128(b1y)) * B) / det;
        const I128 inf_bound = (B + 1) * 4 + beta_max * 4 + 16;

        for (I128 beta = -beta_max; beta <= beta_max; ++beta) {
            I128 lo = -inf_bound, hi = inf_bound;
            auto constrain = [&](I128 coeff, I128 min_v, I128 max_v) {
                if (coeff > 0) {
                    lo = std::max(lo, ceil_div(min_v, coeff));
                    hi = std::min(hi, floor_div(max_v, coeff));
                } else if (coeff < 0) {
                    lo = std::max(lo, ceil_div(-max_v, -coeff));
                    hi = std::min(hi, floor_div(-min_v, -coeff));
                } else {
                    if (0 < min_v || 0 > max_v) hi = lo - 1;
                }
            };
            constrain(b1x, -B - beta * b2x, B - beta * b2x);
            constrain(b1y, 0 - beta * b2y, B - beta * b2y);
            if (lo > hi) continue;

            for (I128 alpha = lo; alpha <= hi; ++alpha) {
                I128 u = alpha * b1x + beta * b2x;
                I128 v = alpha * b1y + beta * b2y;
                if (v == 0 && u <= 0) continue;
                ++total_visited;

                // Parity (u + v odd) and 3 not dividing u:
                if (((u ^ v) & 1) == 0) continue;
                if (u % 3 == 0) continue;
                ++total_parity_mod3;

                bool ok = true;
                for (const auto& pt : tables) {
                    int um = mod_pos(u, pt.p);
                    int vm = mod_pos(v, pt.p);
                    if (!pt.ok[static_cast<std::size_t>(um * pt.p + vm)]) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) continue;
                if (gcd128(u, v) != 1) continue;

                std::lock_guard<std::mutex> lk(out_mtx);
                survivors.emplace_back(job.id, u, v);
            }
        }
    }

    std::cout << "STATS " << total_visited << " " << total_parity_mod3 << " " << survivors.size() << "\n";
    for (const auto& [id, u, v] : survivors) {
        std::cout << "CAND " << id << " " << to_str(u) << " " << to_str(v) << "\n";
    }
    return 0;
}
