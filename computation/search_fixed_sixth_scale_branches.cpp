// Search all 2- and 3-adic scale branches with 7 dividing the right scale.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using Wide = __uint128_t;
constexpr int m7 = 117649;
constexpr std::array<int, 15> moduli{13, 19, 31, 49, 5, 11, 17, 37, 43, 61, 73, 79, 97, 125, 169};

static Wide sixth(int n) {
    const auto cube = Wide(n)*n*n;
    return cube*cube;
}

struct Progression {
    int residue;
    int step;
};

static Progression join(Progression a, Progression b) {
    while (a.residue%b.step != b.residue) a.residue += a.step;
    return {a.residue, a.step*b.step};
}

// Each sixth root of a unit at 2 or 3 is one of the two indicated classes.
// Bits 1 and 2 mark a unit slot. Use sign=0 once for a nonunit slot.
static Progression unit_progression(int owner, int value2, int value3, int i, int j) {
    const auto at2 = (owner&1) ? Progression{i ? (32-value2)%32 : value2, 32} : Progression{0, 2};
    const auto at3 = (owner&2) ? Progression{j ? (243-value3)%243 : value3, 243} : Progression{0, 3};
    return join(at3, at2);
}

static bool same_sixth(int a, int f, int modulus) {
    return (f-a)%modulus==0 || (f+a)%modulus==0;
}

static bool possible_unit_count(Wide n, int power, int modulus, int terms) {
    if (!n) return false;
    while (n%power==0) n /= power;
    const auto r = n%modulus;
    return r>=1 && r<=static_cast<unsigned>(terms);
}

struct Counts {
    U64 f_choices = 0;
    U64 positive = 0;
    U64 after_moduli = 0;
    U64 last_targets = 0;
    U64 hits = 0;
};

struct TripleCounts {
    U64 scales = 0;
    U64 F_choices = 0;
    std::array<U64,4> cyclotomic_factors{};
    U64 after_seventh = 0;
    U64 seventh_all_nonunits = 0;
    U64 after_triple_moduli = 0;
    U64 pair_targets = 0;
    Counts pair_counts;
};

class PairSearch {
public:
    explicit PairSearch(int bound) : powers(bound/7+1) {
        for (int n=1; n<int(powers.size()); ++n) powers[n] = sixth(n);
        for (std::size_t i=0; i<moduli.size(); ++i) {
            const int m = moduli[i];
            for (int a=0; a<m; ++a) single[i][std::size_t(sixth(a)%m)] = true;
            for (int a=0; a<m; ++a) if (single[i][a]) {
                for (int b=0; b<m; ++b) if (single[i][b]) pair[i][(a+b)%m] = true;
            }
            for (int a=0; a<m; ++a) if (single[i][a]) {
                for (int b=0; b<m; ++b) if (pair[i][b]) triple[i][(a+b)%m] = true;
            }
        }
    }

    bool may_be_pair(Wide n) const {
        for (std::size_t i=0; i<moduli.size(); ++i) {
            if (!pair[i][std::size_t(n%moduli[i])]) return false;
        }
        return true;
    }

    bool may_be_triple(Wide n) const {
        if (!possible_unit_count(n,64,8,3) || !possible_unit_count(n,729,9,3)) return false;
        for (std::size_t i=0; i<moduli.size(); ++i) {
            if (!triple[i][std::size_t(n%moduli[i])]) return false;
        }
        return true;
    }

    // b and c here are measured in units of 7.
    template<class Emit>
    void find(Wide n, int pending, int F, Counts& counts, Emit emit, int ordinary_min=6) const {
        if (!pending) {
            int b = ordinary_min;
            int c = int(std::upper_bound(powers.begin(), powers.end(), n)-powers.begin()-1);
            c -= c%6;
            while (b<=c) {
                const auto total = powers[b]+powers[c];
                if (total==n) emit(b,c);
                if (total<=n) b += 6;
                if (total>=n) c -= 6;
            }
            return;
        }
        one_unit(n, pending, 0, F, counts, emit);
        if (pending==3) one_unit(n, 2, 1, F, counts, emit);
    }

    template<class Emit>
    void find_triple(Wide n, int pending, int F, TripleCounts& counts, Emit emit) const {
        const auto test_pair = [&](int a, int remaining, int least) {
            const auto gap = n-powers[a];
            if (!possible_unit_count(gap,64,8,2) || !possible_unit_count(gap,729,9,2)
                || !possible_unit_count(gap,m7,7,2) || !may_be_pair(gap)) return;
            ++counts.pair_targets;
            find(gap,remaining,F,counts.pair_counts,[&](int b,int c) { emit(a,b,c); },least);
        };
        if (!pending) {
            for (int a=6; a<int(powers.size()) && 3*powers[a]<=n; a+=6) test_pair(a,0,a);
            return;
        }
        constexpr int inv7_32 = 23, inv7_243 = 139;
        const int f2 = F*inv7_32%32, f3 = F*inv7_243%243;
        for (int owner : {pending, pending==3 ? 2 : 0}) {
            if (!owner) continue;
            for (int i=0; i<1+bool(owner&1); ++i) {
                for (int j=0; j<1+bool(owner&2); ++j) {
                    const auto [a0, step] = unit_progression(owner,f2,f3,i,j);
                    for (int a=a0; a<int(powers.size()) && powers[a]<n; a+=step)
                        test_pair(a,pending^owner,6);
                }
            }
        }
    }

private:
    template<class Emit>
    void one_unit(Wide n, int owner, int last, int F, Counts& counts, Emit emit) const {
        constexpr int inv7_32 = 23, inv7_243 = 139;
        const int f2 = F*inv7_32%32, f3 = F*inv7_243%243;
        for (int i=0; i<1+bool(owner&1); ++i) {
            for (int j=0; j<1+bool(owner&2); ++j) {
                const auto [b0, step] = unit_progression(owner, f2, f3, i, j);
                for (int b=b0 ? b0 : step; b<int(powers.size()) && powers[b]<n; b+=step) {
                    const auto c6 = n-powers[b];
                    bool passes = true;
                    for (std::size_t k=0; k<moduli.size(); ++k) {
                        if (!single[k][std::size_t(c6%moduli[k])]) { passes = false; break; }
                    }
                    if (!passes) continue;
                    ++counts.last_targets;
                    const auto it = std::lower_bound(powers.begin()+1, powers.end(), c6);
                    if (it==powers.end() || *it!=c6) continue;
                    const int c = int(it-powers.begin());
                    if (c%3!=0) continue;
                    if (last ? (c%2!=0 && same_sixth(c, f2, 32)) : c%2==0) emit(b,c);
                }
            }
        }
    }

    std::vector<Wide> powers;
    std::array<std::array<bool, 169>, moduli.size()> single{}, pair{}, triple{};
};

static void selftest() {
    PairSearch search(3000);
    constexpr std::array<std::array<int,3>,5> cases{{{0,6,12}, {1,111,12}, {2,352,12}, {3,101,12}, {3,352,111}}};
    for (const auto& [pending,b,c] : cases) {
        // The small positive controls use a common F modulo the active prime powers.
        int f = 1;
        while (f%2==0 || f%3==0
               || ((pending&1) && !same_sixth(f, 7*(b%2 ? b : c), 32))
               || ((pending&2) && !same_sixth(f, 7*(b%3 ? b : c), 243))) ++f;
        Counts counts;
        bool hit = false;
        const auto n = sixth(b)+sixth(c);
        if (!search.may_be_pair(n)) throw std::logic_error("pair residue positive control failed");
        search.find(n, pending, f, counts, [&](int x,int y) { if (x==b && y==c) hit = true; });
        if (!hit) throw std::logic_error("exact positive control failed");
        TripleCounts triple_counts;
        const auto sum = n+sixth(24);
        hit = false;
        if (!search.may_be_triple(sum)) throw std::logic_error("triple residue control failed");
        std::array<int,3> expected{b,c,24};
        std::sort(expected.begin(),expected.end());
        search.find_triple(sum,pending,f,triple_counts,[&](int a,int x,int y) {
            std::array<int,3> actual{a,x,y};
            std::sort(actual.begin(),actual.end());
            if (actual==expected) hit = true;
        });
        if (!hit) throw std::logic_error("exact triple positive control failed");
    }
}

static int inverse(int value, int modulus) {
    if (modulus==1) return 0;
    for (int i=1; i<modulus; ++i) if (value*i%modulus==1) return i;
    throw std::logic_error("CRT inverse does not exist");
}

static void pinned_seventh(int lo, int hi, int x, int y, int mask) {
    if ((x%7==0)==(y%7==0)) throw std::invalid_argument("right-unit mode needs exactly one right 7-unit");
    const int fixed7 = x%7 ? x : y;
    const Wide D = sixth(x)+sixth(y);
    std::vector<Wide> powers(hi+1);
    for (int i=1; i<=hi; ++i) powers[i] = sixth(i);
    const PairSearch search(hi);
    std::array<int,7777> inverses{};
    for (int step : {2,32,486,7776}) inverses[step] = inverse(m7,step);
    std::vector<int> roots;
    for (int z=1; z<m7; ++z) if (sixth(z)%m7==1) roots.push_back(z);
    if (roots.size()!=6) throw std::logic_error("wrong number of seventh-place roots");
    std::array<TripleCounts,4> results{};
    for (int q=1; q*y<hi; ++q) {
        const Wide target = D*powers[q];
        if (target>=powers[hi]) break;
        const int branch = (q%2==0)+2*(q%3==0);
        if (q%7==0 || !(mask&(1<<branch))) continue;
        if (!(branch&1) && x%2 && y%2) continue;
        if (!(branch&2) && x%3 && y%3) continue;
        auto& counts = results[branch];
        ++counts.scales;
        const int value2 = (x%2 ? x : y)*q%32;
        const int value3 = (x%3 ? x : y)*q%243;
        const int f_lo = std::max(lo,int(std::upper_bound(powers.begin(),powers.end(),target)-powers.begin()));
        for (int i=0; i<1+!(branch&1); ++i) {
            for (int j=0; j<1+!(branch&2); ++j) {
                const auto at2 = (branch&1) ? Progression{1,2} : Progression{i ? 32-value2 : value2,32};
                const Progression at3{(branch&2) ? 0 : (j ? 243-value3 : value3), (branch&2) ? 1 : 243};
                const auto base = join(at3,at2);
                const int step = base.step*m7;
                for (int root : roots) {
                    const int r7 = int(U64(fixed7)*q*root%m7);
                    const int r = r7+m7*((base.residue+base.step-r7%base.step)*inverses[base.step]%base.step);
                    const int start = f_lo+(r+step-f_lo%step)%step;
                    const int z = root%7;
                    const int factor = z==1 ? 0 : z==6 ? 1 : (z*z+z+1)%7==0 ? 2 : 3;
                    for (int F=start; F<=hi; F+=step) {
                        if (F%3==0) continue;
                        ++counts.F_choices;
                        ++counts.cyclotomic_factors[factor];
                        const auto N = (powers[F]-target)/m7;
                        if (!possible_unit_count(N,m7,7,3)) continue;
                        ++counts.after_seventh;
                        if (N%7==0) ++counts.seventh_all_nonunits;
                        if (!search.may_be_triple(N)) continue;
                        ++counts.after_triple_moduli;
                        search.find_triple(N,branch,F,counts,[&](int a,int b,int c) {
                            std::cout << 7*a << ',' << 7*b << ',' << 7*c << ',' << x*q << ',' << y*q << ',' << F << '\n';
                            ++counts.pair_counts.hits;
                        });
                    }
                }
            }
        }
    }
    std::cerr << "{\"F_min\":" << lo << ",\"F_max\":" << hi << ",\"ratio\":[" << x << ',' << y
              << "],\"right_unit_at_7\":true,\"branches\":[";
    for (std::size_t k=0; k<results.size(); ++k) {
        const auto& c = results[k];
        if (k) std::cerr << ',';
        std::cerr << "{\"mask\":" << k << ",\"enabled\":" << ((mask>>k)&1) << ",\"scales\":" << c.scales
                  << ",\"F_choices\":" << c.F_choices << ",\"cyclotomic_factors\":[";
        for (std::size_t j=0; j<c.cyclotomic_factors.size(); ++j)
            std::cerr << (j ? "," : "") << c.cyclotomic_factors[j];
        std::cerr << "],\"after_seventh\":" << c.after_seventh << ",\"seventh_all_nonunits\":" << c.seventh_all_nonunits
                  << ",\"after_triple_moduli\":" << c.after_triple_moduli << ",\"pair_targets\":" << c.pair_targets
                  << ",\"exact_last_targets\":" << c.pair_counts.last_targets << ",\"hits\":" << c.pair_counts.hits << '}';
    }
    std::cerr << "]}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--selftest") { selftest(); return 0; }
        if (argc!=6 && (argc!=7 || std::string(argv[6])!="--right-unit-7"))
            throw std::invalid_argument("usage: FMIN FMAX X Y SCALE_MASK [--right-unit-7]");
        const int lo = std::stoi(argv[1]), hi = std::stoi(argv[2]);
        const int x = std::stoi(argv[3]), y = std::stoi(argv[4]), mask = std::stoi(argv[5]);
        if (lo<1 || lo>hi || hi>2000000 || x<1 || y<=x || y>=hi || std::gcd(x,y)!=1 || mask<1 || mask>15)
            throw std::invalid_argument("require 1<=FMIN<=FMAX<=2000000, 0<X<Y<FMAX, gcd(X,Y)=1, mask in 1..15");
        if (argc==7) { pinned_seventh(lo,hi,x,y,mask); return 0; }

        const Wide D = sixth(x)+sixth(y), maximum = sixth(hi), scale7 = sixth(7);
        const PairSearch search(hi);
        std::vector<int> roots;
        for (int t=1; t<m7; ++t) if (sixth(t)%m7==1) roots.push_back(t);
        if (roots.size()!=6) throw std::logic_error("wrong number of 7-adic roots");
        std::vector<Wide> powers(hi+1);
        for (int i=1; i<=hi; ++i) powers[i] = sixth(i);
        // These anchored coordinates and the possible unit slots depend on F only.
        std::vector<std::size_t> offsets(hi-lo+2);
        std::vector<int> anchored;
        for (int F=lo; F<=hi; ++F) {
            offsets[F-lo] = anchored.size();
            if (std::gcd(F,42)!=1) continue;
            for (int root : roots) {
                const int a0 = int(U64(F)*root%m7);
                for (int A=a0; A<F; A+=m7) {
                    const int owns = (A%2!=0)+2*(A%3!=0);
                    if ((owns&1) && !same_sixth(A,F,32)) continue;
                    if ((owns&2) && !same_sixth(A,F,243)) continue;
                    anchored.push_back(4*A+owns);
                }
            }
            std::sort(anchored.begin()+static_cast<std::ptrdiff_t>(offsets[F-lo]), anchored.end());
        }
        offsets.back() = anchored.size();
        std::array<Counts,4> results{};
        std::array<U64,4> scales{};

        for (int q=7; y*q<hi; q+=7) {
            const auto target = D*powers[q];
            if (target>=maximum) break;
            const int branch = (q%2==0) + 2*(q%3==0);
            if (!(mask & (1<<branch))) continue;
            if (!(branch&1) && x%2 && y%2) continue;
            if (!(branch&2) && x%3 && y%3) continue;
            ++scales[branch];
            auto& counts = results[branch];
            const int value2 = (x%2 ? x : y)*q%32;
            const int value3 = (x%3 ? x : y)*q%243;
            const int f_lo = std::max(lo, int(std::upper_bound(powers.begin(), powers.end(), target)-powers.begin()));
            for (int i=0; i<1+!(branch&1); ++i) {
                for (int j=0; j<1+!(branch&2); ++j) {
                    const auto at2 = (branch&1) ? Progression{1,2} : Progression{i ? 32-value2 : value2,32};
                    const Progression at3{(branch&2) ? 0 : (j ? 243-value3 : value3), (branch&2) ? 1 : 243};
                    const auto [residue, step] = join(at3, at2);
                    const int start = f_lo+(residue+step-f_lo%step)%step;
                    for (int F=start; F<=hi; F+=step) {
                        if (F%3==0 || F%7==0) continue;
                        ++counts.f_choices;
                        const auto gap = powers[F]-target;
                        for (auto index=offsets[F-lo]; index<offsets[F-lo+1]; ++index) {
                            const int A = anchored[index]/4, owns = anchored[index]%4;
                            if (powers[A]>=gap) break;
                            if (owns&~branch) continue;
                            ++counts.positive;
                            const auto N = (gap-powers[A])/scale7;
                            if (!search.may_be_pair(N)) continue;
                            ++counts.after_moduli;
                            search.find(N, branch^owns, F, counts, [&](int b,int c) {
                                std::cout << A << ',' << 7*b << ',' << 7*c << ',' << x*q << ',' << y*q << ',' << F << '\n';
                                ++counts.hits;
                            });
                        }
                    }
                }
            }
        }
        std::cerr << "{\"F_min\":" << lo << ",\"F_max\":" << hi << ",\"ratio\":[" << x << ',' << y
                  << "],\"scale_multiple\":7,\"branches\":[";
        for (std::size_t k=0; k<results.size(); ++k) {
            const auto& c = results[k];
            if (k) std::cerr << ',';
            std::cerr << "{\"mask\":" << k << ",\"enabled\":" << ((mask >> k)&1)
                      << ",\"scales\":" << scales[k] << ",\"F_choices\":" << c.f_choices
                      << ",\"positive\":" << c.positive << ",\"after_pair_moduli\":" << c.after_moduli
                      << ",\"exact_last_targets\":" << c.last_targets << ",\"hits\":" << c.hits << '}';
        }
        std::cerr << "]}\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
