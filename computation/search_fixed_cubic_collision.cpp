#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Int = std::uint64_t;
using Wide = __uint128_t;

static Wide sixth(Int n) {
    auto cube = Wide(n)*n*n;
    return cube*cube;
}

int main(int argc, char** argv) {
    try {
        const int bound = argc==2 ? std::stoi(argv[1]) : 0;
        if (bound<1 || bound>2000000)
            throw std::invalid_argument("usage: search_fixed_cubic_collision FMAX, 1 <= FMAX <= 2000000");
        constexpr int r = 57, s = 88, power7 = 117649, step = 32*243;
        constexpr int inverse6_mod_7to6 = (5*power7+1)/6, inverse243_mod_32 = 27;
        const Wide scale = sixth(42), D = sixth(r)+sixth(s), maximum = sixth(bound);
        constexpr std::array<int,23> moduli{64,81,49,13,19,31,5,11,17,23,37,41,
                                           43,47,61,67,73,79,97,103,125,169,361};
        std::array<std::array<bool,361>,moduli.size()> allowed{};
        for (std::size_t j=0;j<moduli.size();++j) {
            const int m = moduli[j];
            for (int b=0;b<m;++b)
                for (int c=0;c<m;++c)
                    allowed[j][(sixth(b)+sixth(c))%m] = true;
        }
        std::vector<int> roots;
        for (int a=1;a<power7;++a)
            if (sixth(a)%power7==1) roots.push_back(a);
        if (roots.size()!=6) throw std::logic_error("unexpected number of 7-adic roots");
        std::vector<Wide> powers(bound/42+1);
        for (std::size_t n=1;n<powers.size();++n) powers[n] = sixth(n);

        Int scales=0, f_choices=0, positive=0, modular=0, hits=0;
        for (int q=7;s*q<bound;q+=7) {
            if (std::gcd(q,6)!=1) continue;
            const auto target = D*sixth(q);
            if (target>=maximum) break;
            ++scales;
            for (int sign2 : {-1,1}) {
                for (int sign3 : {-1,1}) {
                    const int r2 = ((sign2*r*q)%32+32)%32;
                    const int r3 = ((sign3*s*q)%243+243)%243;
                    const int f_residue = r3+243*((inverse243_mod_32*(32+r2-r3%32))%32);
                    int first_f = f_residue;
                    if (first_f<=s*q) first_f += ((s*q-first_f)/step+1)*step;
                    for (int F=first_f;F<=bound;F+=step) {
                        if (F%7==0 || sixth(F)<=target) continue;
                        ++f_choices;
                        const auto gap = sixth(F)-target;
                        for (int root : roots) {
                            int a0 = (Int(F)*root%power7)*inverse6_mod_7to6%power7;
                            for (int A=6*a0;A<F;A+=6*power7) {
                                const auto A6 = sixth(A);
                                if (A6>=gap) break;
                                ++positive;
                                if ((gap-A6)%scale!=0) throw std::logic_error("42-adic congruence failed");
                                const auto N = (gap-A6)/scale;
                                bool passes = true;
                                for (std::size_t j=0;j<moduli.size();++j) {
                                    if (!allowed[j][N%moduli[j]]) {
                                        passes = false;
                                        break;
                                    }
                                }
                                if (!passes) continue;
                                ++modular;
                                std::size_t b = 1;
                                auto c = std::size_t(std::upper_bound(powers.begin(),powers.end(),N)-powers.begin()-1);
                                while (b<=c) {
                                    const auto sum = powers[b]+powers[c];
                                    if (sum==N) {
                                        std::cout << A << ',' << 42*b << ',' << 42*c << ','
                                                  << r*q << ',' << s*q << ',' << F << '\n';
                                        ++hits;
                                    }
                                    if (sum<=N) ++b;
                                    if (sum>=N) --c;
                                }
                            }
                        }
                    }
                }
            }
        }
        std::cerr << "{\"F_bound\":" << bound << ",\"right_ratio\":[57,88],\"coprime_scale_mod\":6"
                  << ",\"positive_scales\":" << scales << ",\"F_choices\":" << f_choices
                  << ",\"positive_residuals\":" << positive << ",\"after_modular_sieve\":" << modular
                  << ",\"hits\":" << hits << "}\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
