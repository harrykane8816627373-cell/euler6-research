// Build a multiplicative table of mirror-kernel masks before choosing a triangle.
#include <array>
#include <algorithm>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Mask = std::uint16_t;
struct Element { U x, y; };
struct Basis { mpz_class a, b; };
struct Ring {
    U p, d;
    Element mul(Element a, Element b) const {
        return {(a.x*b.x+(a.y*b.y%p)*d)%p, (a.x*b.y+a.y*b.x)%p};
    }
    Element power(Element z, U n) const {
        Element a{1,0};
        while (n) {
            if (n&1) a=mul(a,z);
            z=mul(z,z);
            n>>=1;
        }
        return a;
    }
    U scalar(U z, U n) const {
        U a=1;
        while (n) {
            if (n&1) a=a*z%p;
            z=z*z%p;
            n>>=1;
        }
        return a;
    }
    Element character(const Basis& f) const {
        Element z{mpz_fdiv_ui(f.a.get_mpz_t(),p),mpz_fdiv_ui(f.b.get_mpz_t(),p)};
        // A split zero component is replaced by the inverse of the other one.
        // The nonzero component is unchanged by adding conjugate(z)/trace(z)^2.
        if (z.x*z.x%p == z.y*z.y%p*d%p) {
            if (!z.x || p%3!=1) throw std::logic_error("nonprimitive basis representative");
            U scale=scalar(2*z.x%p,p-3);
            z={(1+scale)*z.x%p,(p+1-scale)*z.y%p};
        }
        return power(z, (p%3==1 ? p-1 : p*p-1)/3);
    }
};

struct Field {
    U M;
    std::vector<Basis> basis;
    std::vector<std::vector<unsigned>> exps;
    Mask mask(unsigned p) const {
        if (p==2 || p==3 || p==7 || M%p==0) return 0;
        Ring r{p,3*(M%p)%p};
        // -M must be a sixth power. Then 3M has the square class of -3.
        if (r.scalar(p-M%p,(p-1)/std::gcd(6U,p-1))!=1) return 0;
        std::array<std::array<Element,3>,3> images;
        for (unsigned j=0;j<basis.size();++j) {
            auto z=r.character(basis[j]);
            images[j]={Element{1,0}, z,r.mul(z,z)};
        }
        Mask result=0;
        for (unsigned i=0;i<exps.size();++i) {
            Element z{1,0};
            for (unsigned j=0;j<basis.size();++j)
                if (exps[i][j]) z=r.mul(z,images[j][exps[i][j]]);
            if (z.x==1 && z.y==0) result|=1U<<i;
        }
        return result;
    }
};

static U unit7(U x) {
    while (x%7==0) x/=7;
    return x%7;
}

int main() {
    unsigned low, high, dim, count, checks;
    Field field;
    if (!(std::cin>>low>>high>>field.M>>dim>>count>>checks) || !dim || dim>3 ||
        !count || count>16 || low<2 || high<low || high>100000000)
        throw std::invalid_argument("invalid kernel interval or field");
    field.basis.resize(dim);
    for (auto& b:field.basis) std::cin>>b.a>>b.b;
    field.exps.resize(count,std::vector<unsigned>(dim));
    for (auto& e:field.exps) for (auto& v:e)
        if (!(std::cin>>v) || v>2) throw std::invalid_argument("invalid exponent");
    for (unsigned i=0;i<checks;++i) {
        unsigned p, expected;
        if (!(std::cin>>p>>expected) || p<2 || p>200000000 || field.mask(p)!=expected)
            throw std::logic_error("independent prime-mask mismatch");
    }
    const unsigned N=2*high;
    const Mask full=(1U<<count)-1;
    std::vector<Mask> allowed(N+1,full);
    std::vector<bool> composite(N+1);
    U primes=0, admitted=0;
    for (unsigned p=2;p<=N;++p) {
        if (composite[p]) continue;
        if (p<=N/p) for (unsigned t=p*p;t<=N;t+=p) composite[t]=true;
        ++primes;
        const Mask mask=field.mask(p);
        admitted+=mask!=0;
        if (mask==full) continue;
        if (p>N/p/p) {
            for (unsigned t=p;t<=N;t+=p) allowed[t]&=mask;
        } else {
            for (unsigned t=p;t<=N;t+=p) {
                unsigned u=t/p, e=1;
                while (u%p==0) {u/=p; ++e;}
                if (e%3) allowed[t]&=mask;
            }
        }
    }
    // 2v is a block in its own right. Use v in the additive relations.
    constexpr std::array<unsigned,4> mods={1,27,343,9261};
    std::array<std::vector<std::vector<unsigned>>,4> buckets;
    for (unsigned i=0;i<4;++i) buckets[i].resize(mods[i]);
    U vcount=0, ocount=0, pairs=0, triples=0, quads=0, rows=0;
    for (unsigned v=2;v<=high;v+=2) if (allowed[2*v]) {
        ++vcount;
        for (unsigned i=0;i<4;++i) buckets[i][v%mods[i]].push_back(v);
    }
    for (unsigned o=1;o<=high;o+=2) if (allowed[o]) {
        ++ocount;
        const unsigned j=(o%3!=0)+2*(o%7!=0);
        const unsigned a=j&1 ? 27:1, b=j&2 ? 343:1;
        std::array<unsigned,3> x={0,o%a,a-o%a}, y={0,o%b,b-o%b};
        for (unsigned h=0;h<(a==1?1U:3U);++h) for (unsigned k=0;k<(b==1?1U:3U);++k) {
            unsigned t=b==1?0:((y[k]+b-x[h]%b)*(a==1?1:216))%b;
            const auto& list=buckets[j][x[h]+a*t];
            auto it=o<low?std::lower_bound(list.begin(),list.end(),low):list.begin();
            for (;it!=list.end();++it) {
                const unsigned v=*it;
                Mask m=allowed[o]&allowed[2*v];
                if (!m) continue;
                ++pairs;
                m&=allowed[o+v];
                if (!m) continue;
                ++triples;
                unsigned diff=std::max(o,v)-std::min(o,v);
                m&=allowed[diff];
                if (!m || std::gcd(o,v)!=1) continue;
                ++quads;
                const U F=U(o)*o+U(v)*v;
                U seven=unit7(o)*unit7(2*v)*unit7(o+v)*unit7(diff)*unit7(F)%7;
                if (seven!=1 && seven!=6) continue;
                ++rows;
                std::cout<<o<<' '<<v<<' '<<m<<'\n';
            }
        }
    }
    std::cerr<<"{\"primes\":"<<primes<<",\"kernel_primes\":"<<admitted
             <<",\"odd_blocks\":"<<ocount<<",\"even_blocks\":"<<vcount
             <<",\"paired\":"<<pairs<<",\"with_sum\":"<<triples
             <<",\"four_coprime\":"<<quads<<",\"four_and_seven\":"<<rows<<"}\n";
}
