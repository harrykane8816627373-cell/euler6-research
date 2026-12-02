// Exhaust the positive stereographic box for F^2 = A^2+B^2+C^2+D^2.
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Wide = __uint128_t;
using U64 = std::uint64_t;

static Wide cube(U64 x) { return Wide(x)*x*x; }
static Wide sixth(U64 x) { const auto t=cube(x); return t*t; }

static bool exact_power(Wide n, int exponent) {
    U64 root = exponent==2 ? U64(std::sqrt(static_cast<long double>(n)))
                           : U64(std::cbrt(static_cast<long double>(n)));
    const auto evaluate = [exponent](U64 v) { return exponent==2 ? Wide(v)*v : cube(v); };
    while (evaluate(root)>n) --root;
    while (evaluate(root+1)<=n) ++root;
    return evaluate(root)==n;
}

static bool local_sixth(Wide value, int p) {
    int valuation=0;
    while (value%p==0) { value/=p; ++valuation; }
    if (valuation%6) return false;
    if (p==2) return value%8==1;
    if (p==3) return value%9==1;
    int x=int(value%p), result=1;
    for (int e=(p-1)/std::gcd(p-1,6); e; e/=2, x=x*x%p)
        if (e%2) result=result*x%p;
    return result==1;
}

int main(int argc, char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--selftest") {
            const auto x=U64(1)<<46;
            if (!exact_power(Wide(x)*x,2) || exact_power(Wide(x)*x+1,2)
                || !exact_power(cube(x/16),3) || exact_power(cube(x/16)-1,3)
                || !local_sixth(sixth(14),2) || !local_sixth(sixth(21),7)
                || local_sixth(64*3,2) || local_sixth(729*2,3)
                || sixth(12)-4*sixth(6)!=60*sixth(6))
                throw std::logic_error("power or four-square control failed");
            return 0;
        }
        if (argc!=2) throw std::invalid_argument("usage: search_four_square_moment HEIGHT");
        const int height=std::stoi(argv[1]);
        if (height<2 || height>500) throw std::invalid_argument("use a height in 2..500");
        constexpr std::array<int,15> primes{2,3,7,5,13,19,31,37,43,61,73,79,97,109,127};
        constexpr std::array<int,9> moduli{64,81,7,13,19,31,37,43,61};
        std::array<std::array<unsigned,81>,moduli.size()> allowed{};
        for (std::size_t j=0;j<moduli.size();++j) {
            for (int t=0;t<moduli[j];++t) {
                allowed[j][t*t%moduli[j]]|=1;
                allowed[j][t*t*t%moduli[j]]|=2;
            }
        }
        std::vector<Wide> powers(2*height*height+1);
        for (std::size_t n=1;n<powers.size();++n) powers[n]=sixth(n);
        std::array<U64,primes.size()+1> prefix{};
        std::array<int,5> best{};
        int deepest=-1;
        U64 squares=0,cubes=0,sixths=0;
        std::cout<<"{\"parameter_height\":"<<height<<",\"exact_hits\":[";
        bool first_hit=true;
        for (int s=2;s<=height;++s) {
            for (int x=1;3*x*x<s*s;++x) {
                const int sx=std::gcd(s,x);
                for (int y=x;x*x+2*y*y<s*s;++y) {
                    const int sxy=std::gcd(sx,y);
                    for (int z=y;x*x+y*y+z*z<s*s;++z) {
                        if (std::gcd(sxy,z)!=1) continue;
                        const int sum=x*x+y*y+z*z;
                        const Wide K=powers[s*s+sum]-powers[s*s-sum]-powers[2*s*x]-powers[2*s*y]-powers[2*s*z];
                        if (!K) throw std::logic_error("empty positive residue");
                        int depth=0;
                        while (depth<int(primes.size()) && local_sixth(K,primes[depth])) ++depth;
                        ++prefix[std::size_t(depth)];
                        if (depth>deepest) { deepest=depth; best={s,x,y,z,depth}; }
                        unsigned mask=3;
                        for (std::size_t j=0;j<moduli.size() && mask;++j)
                            mask&=allowed[j][std::size_t(K%moduli[j])];
                        const bool square=(mask&1) && exact_power(K,2);
                        const bool cubical=(mask&2) && exact_power(K,3);
                        squares+=square;
                        cubes+=cubical;
                        sixths+=square && cubical;
                        if (square || cubical) {
                            if (!first_hit) std::cout<<',';
                            first_hit=false;
                            std::cout<<'['<<s<<','<<x<<','<<y<<','<<z<<','<<int(square)<<','<<int(cubical)<<','<<depth<<']';
                        }
                    }
                }
            }
        }
        std::cout<<"],\"squares\":"<<squares<<",\"cubes\":"<<cubes<<",\"sixths\":"<<sixths<<",\"probe_primes\":[";
        for (std::size_t i=0;i<primes.size();++i) std::cout<<(i?",":"")<<primes[i];
        std::cout<<"],\"prefix_counts\":[";
        for (std::size_t i=0;i<prefix.size();++i) std::cout<<(i?",":"")<<prefix[i];
        std::cout<<"],\"first_deepest\":[";
        for (std::size_t i=0;i<best.size();++i) std::cout<<(i?",":"")<<best[i];
        std::cout<<"]}\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
