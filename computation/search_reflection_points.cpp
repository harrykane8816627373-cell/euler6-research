// Search a one-square lift on the cubic of two reflected pairs.
// Compile with C++17. Records are checked independently in Python.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using I = std::int64_t;

I sixth(I x) { I y = x*x*x; return y*y; }
I sum32(I b, I y) {
    I a = b*b;
    return a*a*a + y*(15*a*a + y*(15*a+y));
}

struct Row { I sum; int b, y; };
bool possible(int e, int a, int b) {
    if (e%2 ? ((a%2) || (b%2)) : ((a+b)%2==0)) return false;
    for (int p : {3,7})
        if ((e%p!=0)+(a%p!=0)+(b%p!=0)!=1) return false;
    return true;
}

int main(int argc, char **argv) {
    const int H = argc==2 ? std::stoi(argv[1]) : 300;
    if (H<2 || H>410) return 1;
    // The loop stops no later than y=4H^2. Even if b=2H, the value at
    // this endpoint is only 32*(2H)^6. Check a known partial lift.
    if (sum32(91,7439)!=32*(sixth(89)-sixth(16)-sixth(24)-sixth(48))) return 2;
    if (!possible(42,6,35) || !possible(42,7,36)) return 3;
    std::vector<Row> rows;
    for(int b=1; b<2*H; ++b) {
        for(int y=1;; ++y) {
            I n = sum32(b,y);
            if (n >= 32*sixth(H)) break;
            if(n%32==0 && y!=b*b) rows.push_back({n/32,b,y});
        }
    }
    std::sort(rows.begin(),rows.end(),[](auto l,auto r){return l.sum<r.sum;});
    std::cerr << "rows=" << rows.size() << "\n";
    I tests=0, hits=0;
    for(int f=2;f<=H;++f) {
        if(std::gcd(f,42)!=1) continue;
        for(int e=1;e<f;++e) {
            I n=sixth(f)-sixth(e);
            if((e%2 && n%64) || (e%3 && n%729) || (e%7 && n%117649)) continue;
            for(int r=1;2*sixth(r)<n;++r) for(int s=r;s<f;++s) {
                I rem=n-sixth(r)-sixth(s);
                if(rem<=0) break;
                if((e%2 && (r+s)%2) || (e%3 && (r+s)%3) || (e%7 && (r+s)%7)) continue;
                ++tests;
                auto it=std::lower_bound(rows.begin(),rows.end(),rem,
                    [](auto l,I val){return l.sum<val;});
                for(;it!=rows.end() && it->sum==rem;++it) {
                    int b=it->b,y=it->y;
                    if(!possible(e,r+s,b)) continue;
                    if(std::gcd(std::gcd(f,e),std::gcd(std::gcd(r,s),b))!=1) continue;
                    ++hits;
                    std::cout<<f<<" "<<e<<" "<<r<<" "<<s<<" "<<b<<" "<<y<<"\n";
                }
            }
        }
    }
    std::cerr<<"lookups="<<tests<<" hits="<<hits<<"\n";
}
