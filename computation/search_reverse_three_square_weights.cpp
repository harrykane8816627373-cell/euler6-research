// Match signed triples to positive triples up to rational scaling. Also record the compatible 3W^2 targets.
#include <utility>
#include <string>
#include <unordered_map>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using U64 = std::uint64_t;
using Wide = __uint128_t;

static Wide sixth(unsigned n) {
    auto cube = Wide(n)*n*n;
    return cube*cube;
}

// Both halves of the join are primitive independently. The ratio of their
// sixth-power sums must be a rational sixth power, even with unrelated scales.
struct Triple {
    U64 weight;
    unsigned c,d,e;
};

static bool unit_part(Wide& t, unsigned p, unsigned modulus) {
    while (t%p==0) {
        const auto step=sixth(p);
        if (t%step) return false;
        t/=step;
    }
    return t%modulus==1;
}

static U64 signature(Wide z) {
    constexpr unsigned primes[]={13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157};
    U64 key=0;
    for (unsigned p:primes) {
        Wide unit=z;
        unsigned e=0;
        while (unit%p==0) { unit/=p; ++e; }
        unsigned a=unit%p, x=1;
        for (unsigned n=(p-1)/6;n;n>>=1) {
            if (n&1) x=x*a%p;
            a=a*a%p;
        }
        // Unsigned overflow only merges buckets. Every match is checked exactly.
        key=key*1009+x+160*(e%6);
    }
    return key;
}

static unsigned sixth_root(Wide n) {
    unsigned lo=1,hi=2000001;
    while (lo+1<hi) {
        unsigned mid=(lo+hi)/2;
        if (sixth(mid)<=n) lo=mid;
        else hi=mid;
    }
    return sixth(lo)==n ? lo : 0;
}

static std::pair<unsigned,unsigned> ratio(Wide a, U64 b) {
    const U64 g=std::gcd(U64(a%b),b);
    return {sixth_root(a/g),sixth_root(b/g)};
}

int main(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("usage: search_reverse_three_square_weights MAX_F MAX_TRIPLE");
    const auto max_triple=std::stoul(argv[2]);
    if (!max_triple || max_triple>1000) throw std::invalid_argument("require 1 <= MAX_TRIPLE <= 1000");
    std::unordered_multimap<U64,Triple> index;
    std::vector<unsigned> values;
    for (unsigned c=1;c<=max_triple;++c) if (std::gcd(c,42U)==1) values.push_back(c);
    for (unsigned c:values) for (unsigned d:values) if (d>=c) for (unsigned e:values) {
        if (e<d || std::gcd(c,std::gcd(d,e))!=1) continue;
        const U64 T=(sixth(c)+sixth(d)+sixth(e))/3;
        index.emplace(signature(T),Triple{T,c,d,e});
    }
    // Positive control with a nonintegral scale and a prime in the signature.
    const U64 u=45991ULL*45991;
    if (signature(Wide(u)*sixth(13))!=signature(Wide(u)*sixth(19)) ||
        ratio(Wide(u)*sixth(13),u*U64(sixth(19)))!=std::pair<unsigned,unsigned>{13,19})
        throw std::logic_error("rational sixth-power control failed");
    const auto requested = std::stoul(argv[1]);
    if (requested < 2 || requested > 2000000) throw std::invalid_argument("use 2 <= MAX <= 2000000");
    const auto height = static_cast<unsigned>(requested);
    constexpr unsigned seven_mod = 117649;  // 7^6
    constexpr unsigned even_three_mod = 64*2187;  // 2^6*3^7
    std::vector<std::vector<unsigned>> first(seven_mod), second(even_three_mod);
    std::vector<Wide> powers(height+1);
    for (unsigned x=1; x<=height; ++x) {
        powers[x]=sixth(x);
        if (x%7) first[powers[x]%seven_mod].push_back(x);
        else second[powers[x]%even_three_mod].push_back(x);
    }
    U64 checked=0, positive=0, exact=0, pythagorean=0, other=0;
    U64 eligible=0, collisions=0, solutions=0;
    auto square=[](U64 x) { return Wide(x)*x; };
    for (unsigned F=2; F<=height; ++F) {
        if (std::gcd(F,42U)!=1) continue;
        const auto& units=first[powers[F]%seven_mod];
        for (unsigned A: units) {
            if (A>=F) break;
            const Wide delta=powers[F]-powers[A];
            const auto& multiples=second[delta%even_three_mod];
            for (unsigned B: multiples) {
                if (B>=F) break;
                if (std::gcd(A,std::gcd(F,B))!=1) continue;
                ++checked;
                if (delta<=powers[B]) continue;
                const Wide numerator=delta-powers[B];
                if (numerator%3) throw std::logic_error("lost the mod 3 congruence");
                ++positive;
                const Wide q=numerator/3;
                const Wide reduced=q/sixth(42);
                Wide v=reduced;
                if (!unit_part(v,2,8) || !unit_part(v,3,3) || !unit_part(v,7,7)) continue;
                ++eligible;
                auto [first_hit,end_hit]=index.equal_range(signature(v));
                for (auto it=first_hit;it!=end_hit;++it) {
                    ++collisions;
                    auto [T,c,d,e]=it->second;
                    auto [h,k]=ratio(reduced,T);
                    if (!h || !k) {
                        std::cout<<"miss,"<<F<<','<<A<<','<<B<<','<<c<<','<<d<<','<<e<<'\n';
                        continue;
                    }
                    std::cout<<"join,"<<F<<','<<A<<','<<B<<','<<c<<','<<d<<','<<e<<','<<42*h<<','<<k<<'\n';
                    ++solutions;
                }
                U64 W=std::sqrt(static_cast<long double>(q));
                while (square(W)<q) ++W;
                while (W && square(W-1)>=q) --W;
                if (square(W)!=q) continue;
                ++exact;
                if (U64(F)*F==U64(A)*A+U64(B)*B) ++pythagorean;
                else ++other;
                std::cout<<"square,"<<F<<','<<A<<','<<B<<','<<W<<'\n';
            }
        }
    }
    std::cerr << "{\"height\":" << height << ",\"passed_modular_and_primitive\":" << checked
              << ",\"triple_bound\":"<<max_triple<<",\"primitive_shapes\":"<<index.size()
              << ",\"unit_compatible\":"<<eligible<<",\"bucket_hits\":"<<collisions<<",\"solutions\":"<<solutions
              << ",\"positive_remainders\":" << positive << ",\"exact_weights\":" << exact
              << ",\"pythagorean\":" << pythagorean << ",\"nonpythagorean\":" << other << "}\n";
}
