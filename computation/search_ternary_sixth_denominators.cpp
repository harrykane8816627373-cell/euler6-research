// Exact common-denominator search with the unique 2- and 7-unit charts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using Wide = mpz_class;
constexpr int seventh=117649;
constexpr std::array<int,9> screen{19,13,31,43,67,37,61,73,79};
constexpr std::array<int,8> no_denominator{2,3,7,31,67,79,139,223};

static Wide sixth(int value) {
    const Wide cube=Wide(value)*value*value;
    return cube*cube;
}

static Wide parse(std::string digits) {
    if (digits.empty() || !std::all_of(digits.begin(),digits.end(),[](char c){ return c>='0' && c<='9'; }))
        throw std::invalid_argument("invalid residue");
    return Wide(digits,10);
}

static int modulo(const Wide& n,int m) {
    return int(mpz_fdiv_ui(n.get_mpz_t(),static_cast<unsigned long>(m)));
}

static int floor_sixth_root(const Wide& n) {
    auto root=int(std::cbrt(std::sqrt(n.get_d())));
    while (root>0 && sixth(root)>n) --root;
    while (sixth(root+1)<=n) ++root;
    return root;
}

struct Progression {
    int period;
    std::vector<int> residues;
};

static std::vector<int> unit_roots(Wide n,int modulus,int period,int p) {
    std::vector<int> roots;
    const int target=modulo(n,modulus);
    for (int i=1;i<modulus;++i)
        if (i%p && modulo(sixth(i),modulus)==target) roots.push_back(i%period);
    std::sort(roots.begin(),roots.end());
    roots.erase(std::unique(roots.begin(),roots.end()),roots.end());
    return roots;
}

static std::vector<int> multiply_roots(const std::vector<int>& roots,int q,int m) {
    std::vector<int> answer;
    for (const int r:roots) answer.push_back(int(U64(r)*q%m));
    return answer;
}

static Progression box(int mask,int at3,const std::vector<int>& two,const std::vector<int>& three) {
    const int m2=mask&1 ? 32 : 2;
    const int m3=(mask&2) && at3==1 ? 243 : 3;
    const std::vector<int> r2=mask&1 ? two : std::vector<int>{0};
    const std::vector<int> r3=mask&2 ? (at3==1 ? three : std::vector<int>{1,2}) : std::vector<int>{0};
    Progression result{7*m2*m3,{}};
    for (const int a:r2) {
        int term=a;
        while (term%7) term+=m2;
        for (const int b:r3) {
            int r=term;
            while (r%m3!=b) r+=7*m2;
            result.residues.push_back(r ? r : result.period);
        }
    }
    return result;
}

static bool allows(int a,const Progression& p) {
    const int r=(a-1)%p.period+1;
    return std::find(p.residues.begin(),p.residues.end(),r)!=p.residues.end();
}

static bool local_pair(Wide n,int p,int modulus) {
    const Wide power=sixth(p);
    while (n%power==0) n/=power;
    const int unit=modulo(n,modulus);
    return unit==1 || unit==2;
}

static bool valid_denominator(int q) {
    return std::none_of(no_denominator.begin(),no_denominator.end(),[q](int p){ return q%p==0; });
}

static void search(Wide n,int low,int high,int scale,int f) {
    if (!n || n>=sixth(f) || n%8!=1 || n%7!=1 || n%9<1 || n%9>3)
        throw std::invalid_argument("expected unique 2- and 7-units and one to three 3-units");
    const int at3=modulo(n,9);
    const auto roots2=unit_roots(n,64,32,2);
    const auto roots3=at3==1 ? unit_roots(n,729,243,3) : std::vector<int>{};
    const auto roots7=unit_roots(n,seventh,seventh,7);
    if (roots2.size()!=2 || roots7.size()!=6 || (at3==1 && roots3.size()!=2))
        throw std::invalid_argument("missing local unit roots");

    std::array<std::array<bool,79>,screen.size()> single{},pair{};
    std::array<std::array<int,79>,screen.size()> residue{};
    for (std::size_t j=0;j<screen.size();++j) {
        const int p=screen[j];
        for (int r=0;r<p;++r) {
            residue[j][r]=modulo(sixth(r),p);
            single[j][residue[j][r]]=true;
        }
        for (int a=0;a<p;++a) if (single[j][a])
            for (int b=0;b<p;++b) if (single[j][b]) pair[j][(a+b)%p]=true;
    }

    U64 denominators=0, anchors=0, passing=0, targets=0, exact=0, hits=0;
    for (int q=low;q<=high;++q) {
        if (!valid_denominator(q)) continue;
        ++denominators;
        const Wide rhs=n*sixth(q);
        const int u_limit=std::min((f*q-1)/scale,floor_sixth_root(rhs-1));
        const auto r2=multiply_roots(roots2,q,32);
        const auto r3=multiply_roots(roots3,q,243);
        const auto r7=multiply_roots(roots7,q,seventh);
        const std::array<Progression,4> boxes{box(0,at3,r2,r3),box(1,at3,r2,r3),
                                              box(2,at3,r2,r3),box(3,at3,r2,r3)};
        for (const int a:r7) {
            for (int u=a;u<=u_limit;u+=seventh) {
                ++anchors;
                const Wide u6=sixth(u);
                const bool unit2=u%2!=0, unit3=u%3!=0;
                if ((unit2 && modulo(u6,64)!=modulo(rhs,64))
                    || (unit3 && at3==1 && modulo(u6,729)!=modulo(rhs,729))) continue;
                const Wide gap=rhs-u6;
                if (!local_pair(gap,2,8) || !local_pair(gap,3,9) || !local_pair(gap,7,7)) continue;
                std::array<int,screen.size()> mod{};
                bool allowed=true;
                for (std::size_t j=0;j<screen.size();++j) {
                    mod[j]=modulo(gap,screen[j]);
                    if (!pair[j][mod[j]]) { allowed=false; break; }
                }
                if (!allowed) continue;
                ++passing;
                const int min_limit=floor_sixth_root(gap/2);
                const int max_limit=floor_sixth_root(gap-1);
                for (int i=0;i<4;++i) {
                    for (int j=i;j<4;++j) {
                        if (unit2+(i&1)+(j&1)!=1 || unit3+bool(i&2)+bool(j&2)!=at3) continue;
                        const auto *small=&boxes[i], *other=&boxes[j];
                        if (small->residues.size()*other->period>other->residues.size()*small->period)
                            std::swap(small,other);
                        for (const int b:small->residues) {
                            for (int v=b;v<=(i==j ? min_limit : max_limit);v+=small->period) {
                                ++targets;
                                bool possible=true;
                                for (std::size_t k=0;k<screen.size();++k) {
                                    const int p=screen[k];
                                    int r=mod[k]-residue[k][v%p];
                                    if (r<0) r+=p;
                                    if (!single[k][r]) { possible=false; break; }
                                }
                                if (!possible) continue;
                                ++exact;
                                const Wide remaining=gap-sixth(v);
                                const int w=floor_sixth_root(remaining);
                                if (!w || sixth(w)!=remaining || !allows(w,*other)
                                    || std::gcd(std::gcd(q,u),std::gcd(v,w))!=1) continue;
                                ++hits;
                                std::cout<<q<<' '<<u<<' '<<std::min(v,w)<<' '<<std::max(v,w)<<'\n';
                            }
                        }
                    }
                }
            }
        }
    }
    std::cout<<"counts "<<denominators<<' '<<anchors<<' '<<passing<<' '<<targets<<' '<<exact<<' '<<hits<<'\n';
}

int main(int argc,char** argv) {
    try {
        if (argc!=6) throw std::invalid_argument("usage: ternary_sixths RESIDUE F SCALE LOW HIGH");
        const auto n=parse(argv[1]);
        const int f=std::stoi(argv[2]),scale=std::stoi(argv[3]),low=std::stoi(argv[4]),high=std::stoi(argv[5]);
        if (f<2 || (scale!=1 && scale!=3) || low<1 || low>high || U64(f)*high>200000000)
            throw std::invalid_argument("range exceeds search width");
        if (n>(sixth(f)-1)/sixth(scale))
            throw std::invalid_argument("need SCALE^6 * RESIDUE < F^6");
        search(n,low,high,scale,f);
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
