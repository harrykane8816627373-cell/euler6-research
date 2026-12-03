// Stream reduced-lattice lines and test both affine charts at each sieve prime.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Int = __int128_t;
using U64 = std::uint64_t;

Int read_integer() {
    std::string s;
    std::cin >> s;
    const bool negative = !s.empty() && s[0] == '-';
    Int value = 0;
    for (std::size_t i=negative; i<s.size(); ++i) value = 10*value + s[i]-'0';
    return negative ? -value : value;
}

std::string decimal(Int n) {
    std::string out;
    do {
        out.push_back(char('0'+n%10));
        n /= 10;
    } while(n);
    std::reverse(out.begin(),out.end());
    return out;
}

int mod(Int n,int m) {
    const int r = static_cast<int>(n % m);
    return r < 0 ? r + m : r;
}

struct Sieve {
    int p;
    std::vector<std::uint8_t> allowed;
};

int main() {
    // Header: number of primes, chart coefficients, then one ordered prime list.
    int count;
    if (!(std::cin >> count) || count<2) return 2;
    const Int a=read_integer(), b=read_integer(), c=read_integer();
    std::vector<Sieve> tables;
    for (int h=0;h<count;++h) {
        int p;
        std::cin >> p;
        const int u=mod(a,p), v=mod(b,p), w=mod(c,p);
        Sieve table{p,std::vector<std::uint8_t>(p*p)};
        std::vector<int> power(p);
        std::vector<bool> targets(p);
        for (int i=0;i<p;++i) {
            const int cube = (i*i % p)*i % p;
            power[i] = cube*cube % p;
            targets[w*power[i] % p]=true;
        }
        for (int i=0;i<p;++i)
            for (int j=0;j<p;++j)
                table.allowed[i*p+j]=targets[(u*power[i]+v*power[j])%p] && (i || j);
        tables.push_back(std::move(table));
    }

    U64 lines=0, points=0, after_first=0, after_all=0;
    U64 length;
    while (std::cin >> length) {
        const Int x=read_integer(), y=read_integer(), dx=read_integer(), dy=read_integer();
        ++lines;
        points+=length;
        const auto& first=tables[0];
        const int p=first.p;
        int X=mod(x,p),Y=mod(y,p),dX=mod(dx,p),dY=mod(dy,p);
        std::array<int,2> second{mod(x,tables[1].p),mod(y,tables[1].p)};
        const std::array<int,2> second_step{mod(dx,tables[1].p),mod(dy,tables[1].p)};
        const int q=tables[1].p;
        for (int start=0;start<p && U64(start)<length;++start) {
            if (first.allowed[X*p+Y]) {
                int A=(second[0]+second_step[0]*start)%q;
                int B=(second[1]+second_step[1]*start)%q;
                const int dA=second_step[0]*p%q, dB=second_step[1]*p%q;
                for (U64 i=start;i<length;i+=p) {
                    ++after_first;
                    if (tables[1].allowed[A*q+B]) {
                        const Int n=x+dx*i, d=y+dy*i;
                        bool accept=true;
                        for (std::size_t k=2;k<tables.size();++k) {
                            const auto& table=tables[k];
                            const int r=table.p;
                            if (!table.allowed[mod(n,r)*r+mod(d,r)]) {
                                accept=false;
                                break;
                            }
                        }
                        if (accept) {
                            ++after_all;
                            std::cout<<decimal(n)<<' '<<decimal(d)<<'\n';
                        }
                    }
                    if ((A+=dA)>=q) A-=q;
                    if ((B+=dB)>=q) B-=q;
                }
            }
            if ((X+=dX)>=p) X-=p;
            if ((Y+=dY)>=p) Y-=p;
        }
    }
    if (!std::cin.eof()) return 2;
    std::cout<<"counts "<<lines<<' '<<points<<' '<<after_first<<' '<<after_all<<'\n';
}
