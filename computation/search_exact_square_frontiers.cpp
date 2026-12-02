// Search positive four-term square residuals, with an auxiliary square or a local chart.
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using Wide = __uint128_t;

constexpr std::array<int,3> chart_primes{2,3,7};
constexpr std::array<int,3> chart_moduli{64,729,117649};
constexpr std::array<int,5> square_moduli{64,63,65,17,19};

struct Report {
    U64 tested=0, through_local=0, root_tests=0, hits=0;

    void emit(int f,int a,int b,int c,int d,U64 y,int label) {
        ++hits;
        std::cout<<f<<' '<<a<<' '<<b<<' '<<c<<' '<<d<<' '<<y<<' '<<label<<'\n';
    }

    void finish() const {
        std::cout<<"counts "<<tested<<' '<<through_local<<' '<<root_tests<<' '<<hits<<'\n';
    }
};

static U64 positive_square_root(Wide n) {
    auto root = U64(std::sqrt(static_cast<long double>(n)));
    while (Wide(root)*root>n) --root;
    while (Wide(root+1)*(root+1)<=n) ++root;
    return Wide(root)*root==n ? root : 0;
}

static bool local_sixth(Wide n,int p) {
    int valuation=0;
    while (n%p==0) { n/=p; ++valuation; }
    if (valuation%6) return false;
    return n%(p==2 ? 8 : p==3 ? 9 : p)==1;
}

static std::vector<Wide> powers_at(int height) {
    std::vector<Wide> powers(height+1);
    for (int i=1;i<=height;++i) {
        const Wide cube=Wide(i)*i*i;
        powers[i]=cube*cube;
    }
    return powers;
}

struct SquarePair {
    int a,b;
    U64 powers;
};

static void auxiliary_search(int low,int high) {
    const auto wide_powers=powers_at(high);
    std::vector<U64> powers(wide_powers.begin(),wide_powers.end());
    std::vector<std::vector<SquarePair>> pairs(high*high+1);
    for (int a=1;2*a*a<high*high;++a) {
        for (int b=a;a*a+b*b<high*high;++b) {
            pairs[a*a+b*b].push_back({a,b,powers[a]+powers[b]});
        }
    }
    std::vector<int> norms;
    for (int n=2;n<=high*high;++n) if (!pairs[n].empty()) norms.push_back(n);
    std::array<bool,256> dyadic{};
    std::array<bool,63> odd{};
    for (int i=0;i<256;++i) dyadic[i*i%256]=true;
    for (int i=0;i<63;++i) odd[i*i%63]=true;
    Report report;
    for (int f=low;f<=high;++f) {
        for (int h=0;h*h+4<=f*f;++h) {
            const int total=f*f-h*h;
            for (const int norm:norms) {
                if (2*norm>total) break;
                const auto &second=pairs[total-norm];
                if (second.empty()) continue;
                for (const auto &ab:pairs[norm]) {
                    for (const auto &cd:second) {
                        if (ab.b>cd.a) continue;
                        ++report.tested;
                        const U64 K=powers[f]-ab.powers-cd.powers;
                        if (!dyadic[K%256] || !odd[K%63]) continue;
                        ++report.root_tests;
                        const U64 y=positive_square_root(K);
                        if (!y || std::gcd(std::gcd(f,h),std::gcd(std::gcd(ab.a,ab.b),std::gcd(cd.a,cd.b)))!=1)
                            continue;
                        report.emit(f,ab.a,ab.b,cd.a,cd.b,y,h);
                    }
                }
            }
        }
    }
    report.finish();
}

struct Leg {
    int value,mask;
    Wide power;
};

static void local_search(int low,int high) {
    const auto powers=powers_at(high);
    std::vector<std::array<int,3>> residues(high+1);
    for (int i=1;i<=high;++i) {
        for (std::size_t j=0;j<chart_primes.size();++j) residues[i][j]=int(powers[i]%chart_moduli[j]);
    }
    std::array<std::array<bool,65>,square_moduli.size()> square{};
    for (std::size_t j=0;j<square_moduli.size();++j) {
        const int m=square_moduli[j];
        for (int r=0;r<m;++r) square[j][r*r%m]=true;
    }

    Report report;
    std::vector<Leg> legs;
    for (int f=low;f<=high;++f) {
        if (std::gcd(f,42)!=1) continue;
        legs.clear();
        for (int a=1;a<f;++a) {
            int mask=0;
            bool allowed=true;
            for (std::size_t j=0;j<chart_primes.size();++j) {
                if (a%chart_primes[j]==0) continue;
                if (residues[a][j]!=residues[f][j]) { allowed=false; break; }
                mask|=1<<j;
            }
            if (allowed) legs.push_back({a,mask,powers[a]});
        }
        for (std::size_t i=0;i<legs.size();++i) {
            const auto &a=legs[i];
            for (std::size_t j=i;j<legs.size();++j) {
                const auto &b=legs[j];
                if (a.power+3*b.power>=powers[f]) break;
                if (a.mask&b.mask) continue;
                const int ab=a.mask|b.mask;
                for (std::size_t k=j;k<legs.size();++k) {
                    const auto &c=legs[k];
                    if (a.power+b.power+2*c.power>=powers[f]) break;
                    if (ab&c.mask) continue;
                    const int abc=ab|c.mask;
                    for (std::size_t l=k;l<legs.size();++l) {
                        const auto &d=legs[l];
                        const Wide sum=a.power+b.power+c.power+d.power;
                        if (sum>=powers[f]) break;
                        if (abc&d.mask) continue;
                        ++report.tested;
                        const Wide K=powers[f]-sum;
                        const int mask=abc|d.mask;
                        bool allowed=true;
                        for (std::size_t q=0;q<chart_primes.size();++q) {
                            if ((mask&(1<<q)) && !local_sixth(K,chart_primes[q])) { allowed=false; break; }
                        }
                        if (!allowed) continue;
                        ++report.through_local;
                        for (std::size_t q=0;q<square_moduli.size();++q) {
                            if (!square[q][std::size_t(K%square_moduli[q])]) { allowed=false; break; }
                        }
                        if (!allowed) continue;
                        ++report.root_tests;
                        const U64 y=positive_square_root(K);
                        if (!y || std::gcd(f,std::gcd(std::gcd(a.value,b.value),std::gcd(c.value,d.value)))!=1)
                            continue;
                        report.emit(f,a.value,b.value,c.value,d.value,y,mask);
                    }
                }
            }
        }
    }
    report.finish();
}

int main(int argc,char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--selftest") {
            const Wide y=U64(1)<<42;
            if (positive_square_root(y*y)!=y || positive_square_root(y*y+1)
                || !local_sixth(Wide(717311771)*717311771,7)
                || local_sixth(58*58,2))
                throw std::logic_error("square or local power control failed");
            return 0;
        }
        if (argc<3 || argc>4) throw std::invalid_argument("usage: square_frontiers {auxiliary|local} HIGH [LOW]");
        const std::string mode=argv[1];
        const int high=std::stoi(argv[2]);
        const int low=argc==4 ? std::stoi(argv[3]) : 2;
        if (low<2 || low>high || (mode=="auxiliary" ? high>1500 : high>20000))
            throw std::invalid_argument("unsupported height range");
        if (mode=="auxiliary") auxiliary_search(low,high);
        else if (mode=="local") local_search(low,high);
        else throw std::invalid_argument("choose auxiliary or local");
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 2;
    }
}
