// Finite-field prefilter for the two third-multiple scale families.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;

Integer mod(Integer x, Integer m) {
    return (x % m + m) % m;
}

Integer power(Integer x, int e, Integer m) {
    Integer a = 1;
    for (x = mod(x, m); e; e /= 2) {
        if (e % 2) a = a*x % m;
        x = x*x % m;
    }
    return a;
}

Integer form(Integer t, Integer s, const std::array<int,7>& coefficients, Integer m) {
    Integer value = coefficients[0], denominator_power = 1;
    for (std::size_t i=1; i<coefficients.size(); ++i) {
        denominator_power = denominator_power*s % m;
        value = mod(t*value + coefficients[i]*denominator_power, m);
    }
    return value;
}

struct PrimeTable {
    explicit PrimeTable(int prime) : l(prime), inverse(l), sixth(l) {
        for (int x=1; x<l; ++x) inverse[x] = power(x, l-2, l);
        for (int x=0; x<l; ++x) {
            int v = power(x, 6, l);
            if (!sixth[v]) powers.push_back(v);
            sixth[v] = true;
        }
        for (int branch=0; branch<2; ++branch) {
            for (int t=0; t<l; ++t) table[branch].push_back(test(coefficients(t, 1, branch, l), false));
            table[branch].push_back(test(coefficients(1, 0, branch, l), false));
        }
    }

    std::array<Integer,3> coefficients(Integer p, Integer q, int branch, Integer m) const {
        Integer t=p*p % m, s=q*q % m;
        Integer U=mod(s+2*t,m), V=mod(2*s+t,m);
        Integer F=form(t,s,{1,6,15,4,15,6,1},m);
        Integer G=form(t,s,{1,6,111,196,111,6,1},m);
        Integer W=mod(s-t,m)*F % m*G % m;
        if (!branch) {
            Integer H=form(t,s,{1,-6,-33,-68,-33,-6,1},m);
            return {U,V,mod(-W*H,m)};
        }
        Integer K=mod(t*t+t*s+s*s,m);
        Integer L=mod(t*t+4*t*s+s*s,m);
        W=72*W % m*t % m*s % m*mod(t+s,m) % m*L % m;
        return {K*U%m,K*V%m,mod(-W,m)};
    }

    // 0 rejects, 1 has a nonsingular residue witness, and 2 needs higher precision.
    int test(std::array<Integer,3> co, bool valuation_one_allowed) const {
        if (std::find(co.begin(),co.end(),0)!=co.end()) return 2;
        std::array<int,3> v{};
        for (int i=0; i<3; ++i) {
            if (co[i]%l==0) {
                if (!valuation_one_allowed) return 2;
                co[i]/=l;
                v[i]=1;
            }
            co[i] %= l;
        }
        if (v[0]==v[1] && v[1]==v[2]) {
            // x_2=1 or the projective chart with x_2=0.
            if (sixth[mod(-co[1]*inverse[co[0]],l)]) return 1;
            for (auto x:powers) {
                if (sixth[mod((-co[2]-co[0]*x)*inverse[co[1]],l)]) return 1;
            }
            return 0;
        }
        for (int i=0; i<3; ++i) {
            for (int j=i+1; j<3; ++j) {
                if (v[i]==v[j]) return sixth[mod(-co[j]*inverse[co[i]],l)] ? 1 : 0;
            }
        }
        throw std::logic_error("three terms have only two valuation levels");
    }

    bool allows(Integer p, Integer q, int branch) const {
        int b=q%l, a=p%l, index=b ? a*inverse[b]%l : l;
        int result=table[branch][index];
        if (result<2) return result==1;
        Integer m=Integer(l)*l;
        return test(coefficients(p%m,q%m,branch,m),true)!=0;
    }

    int l;
    std::vector<Integer> inverse;
    std::vector<bool> sixth;
    std::vector<int> powers;
    std::array<std::vector<int>,2> table;
};

std::vector<bool> forbidden_odd_parts(int bound) {
    std::vector<bool> composite(bound/2+1), forbidden(bound/2+1);
    for (int l=3; Integer(l)*l<=bound; l+=2) {
        if (composite[l/2]) continue;
        for (Integer a=Integer(l)*l; a<=bound; a+=2*l) composite[a/2]=true;
    }
    for (int l=7; l<=bound; l+=4) {
        if (composite[l/2]) continue;
        Integer p6=1;
        for (int j=0; j<6 && p6<=bound; ++j) p6*=l;
        for (Integer a=l; a<=bound; a+=2*Integer(l)) {
            if (p6>bound || a%p6) {
                forbidden[a/2]=true;
                continue;
            }
            int r=a,e=0;
            do {
                r/=l;
                ++e;
            } while (r%l==0);
            if (e%6) forbidden[a/2]=true;
        }
    }
    return forbidden;
}

bool translated_at_two_and_three(Integer p, Integer q) {
    int e2=0, e3=0;
    for (Integer a=p; a%2==0; a/=2) ++e2;
    bool p_at_three=p%3==0;
    Integer a=p_at_three ? p : q;
    Integer b=p_at_three ? q : p;
    while (a%3==0) {
        a/=3;
        ++e3;
    }
    // v_2(W)=2e2+3 and v_3(W)=2e3+2. K=1 mod 9 is also necessary.
    if (e2%3!=2 || e3%3!=2 || (b%9!=1 && b%9!=8)) return false;
    return power(a,2,9)==(p_at_three ? 7 : 1);
}

int main(int argc,char** argv) {
    if (argc!=2) {
        std::cerr<<"usage: search_kq_third_parameters height\n";
        return 2;
    }
    int height=std::stoi(argv[1]);
    if (height<3 || height>32767) {
        std::cerr<<"height must lie in [3,32767] to fit the sieve indices\n";
        return 2;
    }
    auto forbidden=forbidden_odd_parts(2*height*height);
    std::vector<PrimeTable> tables;
    for (int l : {7,19,31,13,43,67,73,79}) tables.emplace_back(l);
    for (int l=5; l<401; l+=2) {
        if (std::any_of(tables.begin(),tables.end(),[&](const auto& t){return t.l==l;})) continue;
        int d=3;
        while (d*d<=l && l%d) d+=2;
        if (d*d>l) tables.emplace_back(l);
    }

    std::array<Integer,2> elementary{}, support{}, modular{};
    Integer primitive=0;
    for (Integer i=3; i<=height; i+=2) {
        for (Integer j=2; j<i; j+=2) {
            Integer p=2*i*j, q=i*i-j*j;
            if (p>=q) break;
            if (std::gcd(i,j)!=1) continue;
            ++primitive;
            bool possible[2]={p%3==0 && 6*p*p<q*q,translated_at_two_and_three(p,q)};
            for (int branch=0; branch<2; ++branch) {
                if (!possible[branch]) continue;
                ++elementary[branch];
                if (forbidden[(q-p)/2] || forbidden[(q+p)/2]) continue;
                ++support[branch];
                if (!std::all_of(tables.begin(),tables.end(),[&](const auto& t){return t.allows(p,q,branch);})) continue;
                ++modular[branch];
                std::cout<<branch<<','<<i<<','<<j<<','<<p<<','<<q<<'\n';
            }
        }
    }
    std::cerr<<"primitive "<<primitive<<'\n';
    for (int branch=0; branch<2; ++branch) {
        std::cerr<<"branch "<<branch<<" elementary "<<elementary[branch]
            <<" support "<<support[branch]<<" finite "<<modular[branch]<<'\n';
    }
    return 0;
}
