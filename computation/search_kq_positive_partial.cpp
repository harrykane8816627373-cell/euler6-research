// Modular lattice kernel for positive partial lifts of diagonal sextics.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;

Wide floor_div(Wide n, Wide d) {
    return n/d-(n%d<0);
}

Wide ceil_div(Wide n, Wide d) {
    return -floor_div(-n,d);
}

void restrict_interval(Wide base, Wide step, Wide lo, Wide hi, Wide& lower, Wide& upper) {
    if (step < 0) {
        step=-step;
        base=-base;
        Wide old=lo;
        lo=-hi;
        hi=-old;
    }
    if (step == 0) {
        if (base<lo || base>hi) {
            lower=1;
            upper=0;
        }
        return;
    }
    lower=std::max(lower,ceil_div(lo-base,step));
    upper=std::min(upper,floor_div(hi-base,step));
}

int power_mod(int n, int exponent, int p) {
    int product=1;
    for (;exponent;exponent/=2) {
        if (exponent%2) product=product*n%p;
        n=n*n%p;
    }
    return product;
}

struct Table {
    Table(int p, Int a, Int b, Int w) : prime(p),allowed(p*p) {
        std::vector<bool> cubes(p);
        std::vector<int> sixths(p);
        for (int r=0;r<p;++r) {
            cubes[b%p*power_mod(r,3,p)%p]=true;
            sixths[r]=power_mod(r,6,p);
        }
        for (int x=0;x<p;++x) for (int z=0;z<p;++z) {
            int value=(w%p*sixths[z]-a%p*sixths[x])%p;
            if (value<0) value+=p;
            allowed[x*p+z]=cubes[value];
        }
    }

    bool allows(Int x, Int z) const {
        return allowed[(x%prime)*prime+z%prime];
    }

    int prime;
    std::vector<std::uint8_t> allowed;
};

int main() {
    const std::array<int,30> primes={7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,
        151,157,163,181,193,199,211,223,229,241,271,277,283,307,331};
    Int id,A,B,W,H,R;
    while (std::cin>>id>>A>>B>>W>>H>>R) {
        std::vector<Table> tables;
        for (int p:primes) if (B%p) tables.emplace_back(p,A,B,W);
        std::uint64_t visited=0, primitive=0, output=0;
        for (Int k=0;k<R;++k) {
            Int a,b,c,d;
            if (!(std::cin>>a>>b>>c>>d)) return 2;
            // Enumerate the long basis coordinate first.
            std::swap(a,c);
            std::swap(b,d);
            c=-c;
            d=-d;
            Wide det=Wide(a)*d-Wide(b)*c;
            if (det!=B) return 3;
            std::array<Wide,3> corners={Wide(d)-Wide(2)*c,Wide(d)-Wide(c)*H,
                Wide(H-1)*d-Wide(c)*H};
            auto extrema=std::minmax_element(corners.begin(),corners.end());
            Wide first=ceil_div(*extrema.first,det), last=floor_div(*extrema.second,det);
            for (Wide i=first;i<=last;++i) {
                Wide lower=-(Wide(1)<<100),upper=(Wide(1)<<100);
                restrict_interval(i*a,c,1,H-1,lower,upper);
                restrict_interval(i*b,d,2,H,lower,upper);
                restrict_interval(i*(b-a),d-c,1,H-1,lower,upper);
                for (Wide j=lower;j<=upper;++j) {
                    Int x=Int(i*a+j*c),z=Int(i*b+j*d);
                    ++visited;
                    if (std::gcd(x,z)!=1 || std::gcd(z,B)!=1) continue;
                    ++primitive;
                    if (!std::all_of(tables.begin(),tables.end(),
                        [&](const Table& table){return table.allows(x,z);})) continue;
                    ++output;
                    std::cout<<"C "<<id<<' '<<x<<' '<<z<<'\n';
                }
            }
        }
        std::cout<<"S "<<id<<' '<<visited<<' '<<primitive<<' '<<output<<'\n';
    }
    return 0;
}
