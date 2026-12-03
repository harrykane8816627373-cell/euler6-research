// Search K*h^6-P*i^6=d^6+w^degree on a fixed outer ratio and moving pair.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using U64 = std::uint64_t;
using Wide = unsigned __int128;

Wide raise(U64 x,int degree) {
    const Wide squared=Wide(x)*x;
    return degree==2 ? squared : squared*x;
}

struct Sieve {
    int degree,mod,extra;
    std::vector<std::vector<int>> roots;
    std::vector<bool> extra_powers;
    Sieve(int exponent,int modulus,int other)
        : degree(exponent),mod(modulus),extra(other),roots(mod),extra_powers(extra) {
        std::vector<bool> powers(mod);
        for(int j=0;j<mod;++j) powers[raise(j,degree)%mod]=true;
        for(int j=0;j<extra;++j) extra_powers[raise(j,degree)%extra]=true;
        for(int d=1;d<=mod;++d) {
            const int d6=raise(U64(d)*d,3)%mod;
            for(int k=0;k<mod;++k)
                if (powers[(k+mod-d6)%mod]) roots[k].push_back(d);
        }
    }
};

U64 nth_root(Wide v,int degree) {
    U64 r=degree==2 ? std::sqrt(static_cast<long double>(v)) : std::cbrt(static_cast<long double>(v));
    while(raise(r,degree)>v) --r;
    while(raise(r+1,degree)<=v) ++r;
    return r;
}

int main(){
    const Sieve square(2,16*7*13,11*17*19*23),cube(3,9*7*13*19,31*37*43);
    int f,a,b,c,max_h;
    while(std::cin>>f>>a>>b>>c>>max_h){
        if (a<1 || a>=f || b<1 || c<b || c>20000 || f>2000 || max_h<1 || max_h>512
            || std::gcd(f,a)!=1 || std::gcd(b,c)!=1) throw std::invalid_argument("invalid seed chart");
        const int max_f=f*max_h;
        const int bound=std::max(max_f,c);
        std::vector<Wide> power(bound+1);
        for (int j=1;j<=bound;++j) power[j]=raise(U64(j)*j,3);
        const Wide k=power[f]-power[a],p=power[b]+power[c];
        std::array<U64,2> tested{},hits{};
        for(int h=1;h<=max_h;++h){
            const Wide n=k*power[h];
            for(int i=1;p*power[i]<n;++i){
                const Wide res=n-p*power[i];
                const int g=std::gcd(i,h);
                for(const Sieve* sieve : {&square,&cube}){
                    const auto& s=*sieve;
                    const int index=s.degree-2;
                    const auto& values=s.roots[res%s.mod];
                    int dmax=static_cast<int>(nth_root(nth_root(res-1,3),2));
                    const int residue=res%s.extra;
                    for(int start : values){
                        if(start>dmax) break;
                        for(int d=start;d<=dmax;d+=s.mod){
                            if(!s.extra_powers[(residue+s.extra-power[d]%s.extra)%s.extra] || std::gcd(g,d)>1)
                                continue;
                            const Wide v=res-power[d];
                            ++tested[index];
                            const U64 r=nth_root(v,s.degree);
                            if(raise(r,s.degree)!=v) continue;
                            ++hits[index];
                            std::cout<<s.degree<<' '<<h<<' '<<i<<' '<<d<<' '<<r<<'\n';
                        }
                    }
                }
            }
        }
        std::cout<<"counts";
        for (int i=0;i<2;++i) std::cout<<' '<<tested[i]<<' '<<hits[i];
        std::cout<<'\n';
    }
    return std::cin.eof() ? 0 : 2;
}
