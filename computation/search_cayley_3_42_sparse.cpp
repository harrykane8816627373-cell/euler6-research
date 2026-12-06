// High-speed OpenMP sparse-index sieve for the (3, 42) Cayley sixth-power orbit on 965:504.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using I64 = std::int64_t;
using U64 = std::uint64_t;

struct PrimeFilter {
    int L1;
    int L2;
    int num_vals1;
    int num_vals2;
    std::vector<std::uint16_t> seq1; // length L1
    std::vector<std::uint16_t> seq2; // length L2
    // compat[b_val * num_vals1 + a_val] == 1 iff compatible
    std::vector<std::uint8_t> compat;
};

struct RightIndex {
    I64 j;
    int ej;
    int ju; // (j / 13^ej) % 13
};

static I64 modinv(I64 a, I64 m) {
    I64 t = 0, newt = 1;
    I64 r = m, newr = a % m;
    if (newr < 0) newr += m;
    while (newr != 0) {
        I64 q = r / newr;
        I64 tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (t < 0) t += m;
    return t;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    // Input format:
    // B L_base num_base_res
    // base_res[0 .. num_base_res-1]
    // num_allowed_ratio13
    // allowed_ratio13[0 .. num_allowed_ratio13-1]   (allowed i_u * j_u^{-1} mod 13)
    // num_rights
    // For each right: j ej ju
    // num_filters
    // For each filter: L1 L2 num_vals1 num_vals2
    //   seq1[0..L1-1]
    //   seq2[0..L2-1]
    //   compat[0..num_vals2*num_vals1 - 1]
    I64 B = 0, L_base = 0;
    int num_base = 0;
    if (!(std::cin >> B >> L_base >> num_base)) return 2;
    std::vector<I64> base_res(num_base);
    for (int i = 0; i < num_base; ++i) std::cin >> base_res[i];

    int num_r13 = 0;
    std::cin >> num_r13;
    std::vector<int> allowed_r13(num_r13);
    for (int i = 0; i < num_r13; ++i) std::cin >> allowed_r13[i];

    int num_rights = 0;
    std::cin >> num_rights;
    std::vector<RightIndex> rights(num_rights);
    for (int i = 0; i < num_rights; ++i) {
        std::cin >> rights[i].j >> rights[i].ej >> rights[i].ju;
    }

    int num_filters = 0;
    std::cin >> num_filters;
    std::vector<PrimeFilter> filters(num_filters);
    for (int f = 0; f < num_filters; ++f) {
        auto& pf = filters[f];
        std::cin >> pf.L1 >> pf.L2 >> pf.num_vals1 >> pf.num_vals2;
        pf.seq1.resize(pf.L1);
        pf.seq2.resize(pf.L2);
        pf.compat.resize(static_cast<std::size_t>(pf.num_vals2) * pf.num_vals1);
        for (int i = 0; i < pf.L1; ++i) std::cin >> pf.seq1[i];
        for (int i = 0; i < pf.L2; ++i) std::cin >> pf.seq2[i];
        for (std::size_t i = 0; i < pf.compat.size(); ++i) {
            int v;
            std::cin >> v;
            pf.compat[i] = static_cast<std::uint8_t>(v);
        }
    }

    // Precompute power-of-13 inverse mod L_base and shifted base residues
    // Note gcd(13, L_base) == 1 must hold!
    std::vector<I64> pow13;
    std::vector<std::vector<I64>> shifted_base;
    I64 p13 = 1;
    while (p13 <= B) {
        pow13.push_back(p13);
        I64 inv = modinv(p13, L_base);
        std::vector<I64> sb(num_base);
        for (int idx = 0; idx < num_base; ++idx) {
            sb[idx] = (static_cast<__int128_t>(base_res[idx]) * inv) % L_base;
        }
        std::sort(sb.begin(), sb.end());
        shifted_base.push_back(std::move(sb));
        if (p13 > B / 13) break;
        p13 *= 13;
    }

    U64 total_after_base_13 = 0;
    std::mutex mtx;
    std::vector<std::pair<I64, I64>> survivors;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_after_base_13)
    for (int r_idx = 0; r_idx < num_rights; ++r_idx) {
        const auto& R = rights[r_idx];
        // Build 1D allowed-i lookup tables for this fixed j
        std::vector<std::vector<std::uint8_t>> ok_i(num_filters);
        for (int f = 0; f < num_filters; ++f) {
            const auto& pf = filters[f];
            int b_val = pf.seq2[static_cast<std::size_t>(R.j % pf.L2)];
            const std::uint8_t* crow = &pf.compat[static_cast<std::size_t>(b_val) * pf.num_vals1];
            auto& table = ok_i[f];
            table.resize(pf.L1);
            for (int r = 0; r < pf.L1; ++r) {
                table[r] = crow[pf.seq1[r]];
            }
        }

        // Allowed k % 13 for this j
        std::uint8_t ok_k13[13] = {0};
        for (int r : allowed_r13) {
            ok_k13[(r * R.ju) % 13] = 1;
        }

        int e_start = (R.ej + 1) % 3;
        for (std::size_t e_i = static_cast<std::size_t>(e_start); e_i < pow13.size(); e_i += 3) {
            const I64 d13 = pow13[e_i];
            const I64 k_max = B / d13;
            const auto& sb = shifted_base[e_i];
            for (I64 block = 0; block <= k_max; block += L_base) {
                for (I64 rem : sb) {
                    I64 k = block + rem;
                    if (k > k_max) break;
                    if (!ok_k13[k % 13]) continue;
                    ++total_after_base_13;
                    I64 i_val = k * d13;
                    bool pass = true;
                    for (int f = 0; f < num_filters; ++f) {
                        if (!ok_i[f][static_cast<std::size_t>(i_val % filters[f].L1)]) {
                            pass = false;
                            break;
                        }
                    }
                    if (pass) {
                        std::lock_guard<std::mutex> lk(mtx);
                        survivors.emplace_back(i_val, R.j);
                    }
                }
            }
        }
    }

    std::sort(survivors.begin(), survivors.end());
    std::cout << "STATS " << num_rights << " " << total_after_base_13 << " " << survivors.size() << "\n";
    for (const auto& [iv, jv] : survivors) {
        std::cout << "PAIR " << iv << " " << jv << "\n";
    }
    return 0;
}
