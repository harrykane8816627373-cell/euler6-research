// Each input line is F A B. B=0 frees all three remaining sixth-power legs.
// With B>0 two legs are fixed. The square root is always checked exactly.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Wide = unsigned __int128;
using U64 = std::uint64_t;
constexpr int first_mod = 64 * 63 * 65;
constexpr int second_mod = 11 * 17 * 19 * 23;

struct Tables {
    std::vector<bool> first = std::vector<bool>(first_mod);
    std::vector<bool> second = std::vector<bool>(second_mod);
    Tables() {
        for (U64 i=0; i<first.size(); ++i) first[i*i % first_mod] = true;
        for (U64 i=0; i<second.size(); ++i) second[i*i % second_mod] = true;
    }
};

int main() {
    Tables tab;
    int f, a, fixed;
    while (std::cin >> f >> a >> fixed) {
        if (f<2 || f>20000 || a<=0 || a>=f || fixed<0 || fixed>=f)
            throw std::invalid_argument("unsupported chart");
        std::vector<Wide> powers(f+1);
        std::vector<int> residues(f+1), extra(f+1);
        for (int i=1; i<=f; ++i) {
            const U64 cube = U64(i)*i*i;
            powers[i] = Wide(cube)*cube;
            residues[i] = powers[i] % first_mod;
            extra[i] = powers[i] % second_mod;
        }
        std::unordered_map<int,std::vector<int>> cache;
        const Wide total = powers[f]-powers[a];
        for (int b=(fixed ? fixed : 1); b<= (fixed ? fixed : f-1); ++b) {
            if (powers[b]>=total || (!fixed && 3*powers[b]>=total)) break;
            for (int c=(fixed ? 1 : b); powers[b]+2*powers[c]<total; ++c) {
                const Wide residual = total-powers[b]-powers[c];
                const int r = residual % first_mod;
                auto entry = cache.try_emplace(r);
                auto& choices = entry.first->second;
                if (entry.second) {
                    for (int d=1; d<f; ++d)
                        if (tab.first[(r+first_mod-residues[d])%first_mod]) choices.push_back(d);
                }
                const int s = residual % second_mod;
                for (auto it=std::lower_bound(choices.begin(),choices.end(),c);
                     it!=choices.end() && powers[*it]<residual; ++it) {
                    const int d=*it;
                    if (!tab.second[(s+second_mod-extra[d])%second_mod]) continue;
                    const Wide n=residual-powers[d];
                    U64 w=static_cast<U64>(std::sqrt(static_cast<long double>(n)));
                    while (Wide(w)*w>n) --w;
                    while (Wide(w+1)*(w+1)<=n) ++w;
                    if (Wide(w)*w!=n || std::gcd(std::gcd(f,a),std::gcd(b,std::gcd(c,d)))!=1) continue;
                    std::cout<<f<<' '<<a<<' '<<b<<' '<<c<<' '<<d<<' '<<w<<'\n';
                }
            }
        }
    }
    if (!std::cin.eof()) return 2;
}
