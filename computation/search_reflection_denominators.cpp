// Fixed F:e = 43:42. Enumerate the primitive common denominator m of
// the four rational summands. Build with g++ -O3 -std=c++17 -fopenmp.
#include "reflection_crt.hpp"

struct Stats {
    U outer=0, blocks=0, checked=0, hits=0;
    void add(Stats s) {
        outer+=s.outer; blocks+=s.blocks; checked+=s.checked; hits+=s.hits;
    }
};
constexpr int patterns[5][3]={{4,2,1},{4,3,0},{5,2,0},{6,1,0},{7,0,0}};
constexpr int MAX_M=130000;

// Invert the scaled value. The caller still checks divisibility by 42.
int exact(I n, int hi) {
    int lo=1;
    while (lo<=hi) {
        int mid=(lo+hi)/2;
        I v=scaled(mid);
        if (v==n) return mid;
        if (v<n) lo=mid+1; else hi=mid-1;
    }
    return 0;
}

void last_pair(const Filters& f, int step, int start, int bound, I rem,
               int m, int a, int b, int pat, int low, Stats& stats) {
    if (start>bound || scaled(start)>=rem) return;
    // Compute all nine small residues with one 128-bit remainder.
    constexpr U mod=31ULL*19*13*37*43*61*67*73*79;
    U t=64*U(rem%mod)+low;
    const U *b31=f.f31.bits[t%31], *b19=f.f19.bits[t%19], *b13=f.f13.bits[t%13];
    const U *b37=f.f37.bits[t%37], *b43=f.f43.bits[t%43], *b61=f.f61.bits[t%61];
    const U *b67=f.f67.bits[t%67], *b73=f.f73.bits[t%73], *b79=f.f79.bits[t%79];
    // With two unassigned entries left, keep the smaller first.
    I limit=(pat==0 ? rem-1 : rem/2);
    for (int i=start; i<=bound && scaled(i)<=limit; i+=64*step) {
        ++stats.blocks;
        U z=b31[i%31]&b19[i%19]&b13[i%13]&b37[i%37];
        if (!z) continue;
        z &= b43[i%43]&b61[i%61]&b67[i%67]&b73[i%73]&b79[i%79];
        while (z) {
            int v=i+step*__builtin_ctzll(z);
            z&=z-1;
            if (v>bound || scaled(v)>limit) break;
            ++stats.checked;
            int w=exact(rem-scaled(v),bound);
            if (!w || w%42 || std::gcd(m,std::gcd(std::gcd(a,b),std::gcd(v,w)))!=1)
                continue;
            ++stats.hits;
            #pragma omp critical
            std::cout<<"hit "<<pat<<" "<<m<<" "<<a<<" "<<b<<" "<<v<<" "<<w<<std::endl;
        }
    }
}

int main(int argc, char **argv) {
    if (argc<2 || argc>3) return 1;
    int H=std::stoi(argv[1]);
    if (H<1 || H>MAX_M) return 2;
    I k=sixth(43)-sixth(42);
    // Positive controls specify a four-term sum, with the same unit rules.
    if (argc==3) {
        int j=std::stoi(argv[2]);
        if (H>100 || j<0 || j>5) return 3;
        k=0;
        if (j==5) k=39922116193LL;  // A manufactured example with m=5.
        else for (int i=0; i<4; ++i) {
            int mask=i==3 ? 0 : patterns[j][i];
            k+=sixth(42/((mask&1?2:1)*(mask&2?3:1)*(mask&4?7:1)));
        }
    }
    int cap=1;
    while (sixth(cap)<=k) ++cap;
    // The largest scaled sixth power is below 2^127.
    if (cap*1LL*H>4030000) return 4;
    std::array<Progression,8> ap;
    for (int i=0;i<3;++i) {
        int p=(i==0?2:(i==1?3:7)), period=(i==0?32:(i==1?243:117649));
        vector<int> r;
        for (int x=1;x<period;++x) if ((sixth(x)-k)%sixth(p)==0) r.push_back(x);
        if (r.size()!=(i==2?6:2)) return 5;
        for (int j=0;j<8;++j) {
            if (j&(1<<i)) ap[j].merge(period,r);
            else ap[j].merge(p,{0});
        }
    }
    if (ap[0].step!=42 || ap[1].step!=672) return 6;
    static const Filters free_filter(42), odd_filter(672);
    bool pair31[31]{};
    for (int i=0;i<31;++i) for (int j=0;j<31;++j)
        pair31[int((sixth(i)+sixth(j))%31)]=true;
    Stats total[5];
    U tested=0;
    #pragma omp parallel reduction(+:tested)
    {
        Stats local[5];
        #pragma omp for schedule(dynamic,16)
        for (int m=1;m<=H;++m) {
            if (std::gcd(m,1302)!=1) continue;
            ++tested;
            int bound=cap*m-1;
            I m6=sixth(m);
            I n=k*(m6/64)+k*(m6%64)/64;
            int low=int(k*(m6%64)%64);
            for (int pat=0;pat<5;++pat) {
                auto [p,q,r]=patterns[pat];
                auto aa=ap[p].starts(m,bound);
                if (aa.empty()) continue;
                auto bb=ap[q].starts(m,bound), vv=ap[r].starts(m,bound);
                for (int a0: aa) for (int a=a0;a<=bound;a+=ap[p].step) {
                    I t=n-scaled(a);
                    if (t<=0) break;
                    for (int b0: bb) for (int b=b0;b<=bound;b+=ap[q].step) {
                        I rem=t-scaled(b);
                        if (rem<=0 || (pat==4 && scaled(b)>t/3)) break;
                        int tail=pat==0 ? low : 0;
                        if (!pair31[(64*int(rem%31)+tail)%31]) continue;
                        ++local[pat].outer;
                        for (int v0: vv)
                            last_pair(r ? odd_filter : free_filter,ap[r].step,
                                      pat==4 ? b : v0,bound,rem,m,a,b,pat,tail,local[pat]);
                    }
                }
            }
        }
        #pragma omp critical
        for (int i=0;i<5;++i) total[i].add(local[i]);
    }
    std::cout<<"bound "<<H<<" tested "<<tested<<"\n";
    for (int i=0;i<5;++i) {
        auto s=total[i];
        std::cout<<"partition "<<i<<" "<<s.outer<<" "<<s.blocks<<" "
                 <<s.checked<<" "<<s.hits<<"\n";
    }
}
