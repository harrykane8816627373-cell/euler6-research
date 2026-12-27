#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using I = __int128_t;
using U = std::uint64_t;
using std::vector;
inline I sixth(int x) { I c = I(x)*x*x; return c*c; }

// floor(x^6/64) without constructing x^6. Write x^3=8*a+b.
// Exactly one of the four terms is odd, with the prescribed residue mod 64.
inline I scaled(int x) {
    I c=I(x)*x*x, a=c/8, b=c%8;
    return a*a+(16*a*b+b*b)/64;
}

struct Progression {
    int step = 1;
    vector<int> roots = {0};
    // Merge pairwise coprime periods, once for all denominators.
    void merge(int p, const vector<int>& residues) {
        int inv = 1;
        while (1LL*inv*step%p != 1) ++inv;
        vector<int> out;
        for (int a : roots) for (int b : residues)
            out.push_back(a+step*int((b+p-a%p)*1LL*inv%p));
        roots = out;
        step *= p;
    }
    vector<int> starts(int m, int limit) const {
        vector<int> out;
        for (int z : roots) {
            int x = 1LL*z*m%step;
            if (!x) x=step;
            if (x<=limit) out.push_back(x);
        }
        return out;
    }
};

// A bit j survives if rem - (v + step*j)^6 is weight times a sixth power modulo p.
template<int P> struct Filter {
    U bits[P][P]{};
    void init(int step, int weight) {
        bool ok[P]{};
        for (int i=0; i<P; ++i) ok[int(weight*sixth(i)%P)] = true;
        for (int i=0; i<P; ++i)
            for (int j=0; j<64; ++j) {
                int y = sixth((i+step*j)%P)%P;
                for (int r=0; r<P; ++r)
                    if (ok[(r+P-y)%P]) bits[r][i] |= U(1)<<j;
            }
    }
};

struct Filters {
    Filter<31> f31;
    Filter<19> f19;
    Filter<13> f13;
    Filter<37> f37;
    Filter<43> f43;
    Filter<61> f61;
    Filter<67> f67;
    Filter<73> f73;
    Filter<79> f79;
    explicit Filters(int s, int weight=1) {
        f31.init(s,weight); f19.init(s,weight); f13.init(s,weight); f37.init(s,weight); f43.init(s,weight);
        f61.init(s,weight); f67.init(s,weight); f73.init(s,weight); f79.init(s,weight);
    }
};
