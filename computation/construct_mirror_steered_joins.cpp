#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using Wide = __uint128_t;
using Mask = std::uint64_t;

struct Place {
    unsigned p;
    std::vector<Mask> units;
    Mask support;
};

struct Seed {
    std::array<Mask,27> three{};
    std::vector<Place> places;
};

static unsigned strip(Wide& value, unsigned p) {
    unsigned exponent = 0;
    while (value % p == 0) {
        value /= p;
        ++exponent;
    }
    return exponent;
}

static Mask readout(const Seed& seed, Wide P, Wide unit3) {
    Mask mask = seed.three[unit3%27];
    if (!mask) return 0;
    for (const auto& place: seed.places) {
        const unsigned p = place.p, r = P%p;
        if (r) {
            mask &= place.units[r];
        } else {
            Wide unit=P;
            const auto exponent=strip(unit,p);
            mask &= exponent%3 ? place.support : place.units[unit%p];
        }
        if (!mask) break;
    }
    return mask;
}

static bool cube_valuation(unsigned n, unsigned p) {
    Wide x=n;
    return strip(x,p)%3==0;
}

static std::pair<unsigned,std::vector<unsigned>> slopes(unsigned n) {
    const unsigned a=n%3 ? 27 : 1, b=n%7 ? 343 : 1;
    if ((a==1 && !cube_valuation(n,3)) || (b==1 && !cube_valuation(n,7)))
        return {1,{}};
    const unsigned aa=n%a, bb=n%b;
    const std::vector<unsigned> A=a==1 ? std::vector<unsigned>{0} : std::vector<unsigned>{0,aa,a-aa};
    const std::vector<unsigned> B=b==1 ? std::vector<unsigned>{0} : std::vector<unsigned>{0,bb,b-bb};
    std::vector<unsigned> out;
    for (auto i:A) {
        for (auto j:B) {
            // 27*216 = 1 (mod 343).
            const unsigned correction=b==1?0:((j+b-i%b)*(a==1?1:216))%b;
            out.push_back(i+a*correction);
        }
    }
    return {a*b,out};
}

int main() {
    unsigned lower,upper,count;
    if (!(std::cin>>lower>>upper>>count) || lower<2 || upper<lower || upper>2000000 || !count)
        throw std::invalid_argument("invalid parameter interval");
    std::vector<Seed> seeds(count);
    for (auto& seed:seeds) {
        for (auto& m:seed.three) std::cin>>m;
        unsigned places;
        std::cin>>places;
        for (unsigned i=0;i<places;++i) {
            unsigned p;
            Mask support;
            std::cin>>p>>support;
            if (p<5 || p>421) throw std::invalid_argument("invalid place");
            std::vector<Mask> units(p);
            for (unsigned t=1;t<p;++t) std::cin>>units[t];
            seed.places.push_back({p,std::move(units),support});
        }
    }
    if (!std::cin) throw std::invalid_argument("invalid sieve table");
    std::uint64_t crt=0, mirrored=0, rows=0;
    for (unsigned n=lower;n<=upper;++n) {
        if (n%2==0 && !cube_valuation(2*n,2)) continue;
        auto [modulus,directions]=slopes(n);
        for (auto first:directions) {
            if ((first+n)%2==0) first+=modulus;
            if (!first) first=2*modulus;
            for (unsigned m=first;m<n;m+=2*modulus) {
                if (std::gcd(m,n)!=1 || (m%2==0 && !cube_valuation(2*m,2))) continue;
                Wide ns=Wide(n)*n, ms=Wide(m)*m;
                const Wide P=Wide(2)*m*n*(ns-ms)*(ns+ms);
                Wide P3=P,P7=P;
                if (strip(P3,3)%3 || strip(P7,7)%3 || (P7%7!=1 && P7%7!=6)) continue;
                ++crt;
                bool any=false;
                for (unsigned i=0;i<seeds.size();++i) {
                    const auto mask=readout(seeds[i],P,P3);
                    if (mask) { std::cout<<m<<' '<<n<<' '<<i<<' '<<mask<<'\n'; any=true; ++rows; }
                }
                mirrored+=any;
            }
        }
    }
    std::cerr << "{\"crt_pairs_7_class\":"<<crt<<",\"early_matches\":"<<mirrored<<",\"matched_rows\":"<<rows<<"}\n";
}
