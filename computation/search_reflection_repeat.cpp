// Search 2*x^6+y^6+z^6=(f^6-42^6)*m^6. The Python verifier checks
// every output with arbitrary precision. Build with -std=c++17 -O3 -fopenmp.
#include "reflection_crt.hpp"

constexpr U M=31ULL*19*13*37*43*61*67*73*79;
constexpr U P=1000000007;
template<U mod> U pow6(int x) {
    I cube=I(x)*x*x%mod;
    return cube*cube%mod;
}
U power(U a, int e) {
    U r=1;
    for (;e;e>>=1,a=a*a%P) if (e&1) r=r*a%P;
    return r;
}
U low6(U x) { U t=x*x*x; return t*t; }  // unsigned, modulo 2^64

struct Totals {
    U rows=0, blocks=0, roots=0, output=0;
    void add(Totals s) {
        rows+=s.rows; blocks+=s.blocks; roots+=s.roots; output+=s.output;
    }
};

void scan(const Filters& f, U t, int first, int step, int cap, U k, int m, int y,
          Totals& s) {
    const U *b31=f.f31.bits[t%31], *b19=f.f19.bits[t%19], *b13=f.f13.bits[t%13];
    const U *b37=f.f37.bits[t%37], *b43=f.f43.bits[t%43], *b61=f.f61.bits[t%61];
    const U *b67=f.f67.bits[t%67], *b73=f.f73.bits[t%73], *b79=f.f79.bits[t%79];
    ++s.rows;
    for (int i=first; i<=cap; i+=64*step) {
        ++s.blocks;
        U mask=b31[i%31]&b19[i%19]&b13[i%13]&b37[i%37];
        if (!mask) continue;
        mask &= b43[i%43]&b61[i%61]&b67[i%67]&b73[i%73]&b79[i%79];
        while (mask) {
            int z=i+step*__builtin_ctzll(mask);
            mask&=mask-1;
            if (z>cap) break;
            ++s.roots;
            U v=((k%P)*pow6<P>(m)+2*P-pow6<P>(y)-pow6<P>(z))%P;
            U r=v*((P+1)/2)%P;
            // Invert cubing, then take the smaller square root if it exists.
            U u=power(power(r,(2*P-1)/3),(P+1)/4);
            int x=int(std::min(u,P-u));
            if (!x || x>cap || x%42 || pow6<P>(x)!=r) continue;
            if (low6(y)+low6(z)+2*low6(x)!=k*low6(m)) continue;
            if (std::gcd(m,std::gcd(x,std::gcd(y,z)))!=1) continue;
            ++s.output;
            #pragma omp critical
            std::cout<<"candidate "<<m<<" "<<x<<" "<<y<<" "<<z<<std::endl;
        }
    }
}

int main(int argc, char **argv) {
    if (argc!=3) return 1;
    int f=std::stoi(argv[1]), H=std::stoi(argv[2]);
    if (H<1 || H>1000000 || f < -4 || f>200 || (f>0 && (f<=42 || std::gcd(f,42)!=1))) return 2;
    if (f<=0 && H>100) return 3;
    // Nonpositive inputs select manufactured controls, one per unit pattern
    // and an additional primitive point with denominator five.
    U k;
    if (f>0) k=U(sixth(f)-sixth(42));
    else if (f==-4) k=1171428300001ULL;
    else {
        int y=6/((-f&1 ? 2 : 1)*(-f&2 ? 3 : 1));
        k=U(2*sixth(42)+sixth(y)+sixth(42/y));
    }
    int upper=f>0 ? f : 110;
    // Both 19 and 223 are anisotropic for this weighted ternary form.
    // For every primitive solution their valuations in m must be zero.
    constexpr int forbidden=2*3*7*19*31*223;
    std::array<Progression,8> ap;
    for (int i=0;i<3;++i) {
        int p=(i==0?2:(i==1?3:7)), period=(i==0?32:(i==1?243:117649));
        vector<int> r;
        for (int x=1;x<period;++x) if ((sixth(x)-k)%sixth(p)==0) r.push_back(x);
        if (r.size()!=(i==2?6:2)) return 4;
        for (int j=0;j<8;++j) {
            if (j&(1<<i)) ap[j].merge(period,r);
            else ap[j].merge(p,{0});
        }
    }
    // y carries the unique unit at 7. For z the possible masks are 0..3.
    vector<Filters> filters;
    filters.reserve(4);
    for (int j=0;j<4;++j) filters.emplace_back(ap[j].step,2);
    Totals total;
    U tested=0;
    #pragma omp parallel reduction(+:tested)
    {
        Totals s;
        #pragma omp for schedule(dynamic,32)
        for (int m=1;m<=H;++m) {
            if (std::gcd(m,forbidden)!=1) continue;
            ++tested;
            int cap=upper*m-1;
            U target=I(k)*pow6<M>(m)%M;
            for (int j=0;j<4;++j) {
                const auto& a=ap[7-j];
                auto starts=a.starts(m,cap);
                if (starts.empty()) continue;
                auto zs=ap[j].starts(m,cap);
                for (int start:starts) for (int y=start;y<=cap;y+=a.step) {
                    U t=target+M-pow6<M>(y);
                    for (int z:zs) scan(filters[j],t,z,ap[j].step,cap,k,m,y,s);
                }
            }
        }
        #pragma omp critical
        total.add(s);
    }
    std::cout<<"summary "<<f<<" "<<H<<" "<<tested<<" "<<total.rows<<" "
             <<total.blocks<<" "<<total.roots<<" "<<total.output<<"\n";
}
