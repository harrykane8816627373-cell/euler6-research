#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

namespace {
using Int = std::uint64_t;

Int sixth(Int a) {
    const Int b = a*a*a;
    return b*b;
}

Int mix(Int value) {
    value ^= value >> 30;
    value *= 0xbf58476d1ce4e5b9ULL;
    value ^= value >> 27;
    value *= 0x94d049bb133111ebULL;
    return value^(value >> 31);
}

struct Entry {
    Int K;
    std::uint32_t packed;
};

struct Hit {
    Int K, F, A;
    std::uint32_t packed;
};

struct Block {
    Int visited = 0;
    std::vector<Hit> hits;
};
}

int main(int argc, char** argv) {
    if (argc!=3) return 1;
    const int height=std::stoi(argv[1]);
    const int workers=std::stoi(argv[2]);
    if (height<4 || height>255 || workers<1) return 1;
    std::vector<Int> powers(height+1);
    for (int i=1;i<=height;++i) powers[i]=sixth(i);
    const Int maximum=powers[height]+powers[height-1]+powers[height-2]+powers[height-3];
    std::vector<Entry> sources;
    sources.reserve(Int(height)*(height-1)*(height-2)*(height-3)/24);
    constexpr Int bits=Int(1)<<28, mask=bits-1;
    std::vector<Int> filter(bits/64);
    auto positions=[](Int k) {
        const Int h=mix(k);
        return std::array<Int,2>{h&mask,(h>>32)&mask};
    };
    for (int a=1;a<=height;++a)
    for (int b=a+1;b<=height;++b)
    for (int c=b+1;c<=height;++c) {
        const int g=std::gcd(std::gcd(a,b),c);
        const Int base=powers[a]+powers[b]+powers[c];
        for (int d=c+1;d<=height;++d) {
            if (std::gcd(g,d)!=1) continue;
            const Int k=base+powers[d];
            const auto key=(std::uint32_t(a)<<24)|(std::uint32_t(b)<<16)|(std::uint32_t(c)<<8)|d;
            sources.push_back({k,key});
            for (Int j:positions(k)) filter[j/64]|=Int(1)<<(j%64);
        }
    }
    std::sort(sources.begin(),sources.end(),[](const Entry& a,const Entry& b){return a.K<b.K;});
    Int distinct=0,previous=0;
    for (const auto& row:sources) {
        if (row.K!=previous) ++distinct;
        previous=row.K;
    }
    std::atomic<Int> next{2};
    std::vector<std::thread> threads;
    std::vector<Block> blocks(workers);
    for (int worker=0;worker<workers;++worker) {
        threads.emplace_back([&,worker] {
            auto& block=blocks[worker];
            constexpr Int chunk=256;
            for (;;) {
                const Int begin=next.fetch_add(chunk);
                if (3*begin*(begin-1)+1>maximum) break;
                for (Int F=begin;F<begin+chunk;++F) {
                    Int K=3*F*(F-1)+1;
                    if (K>maximum) break;
                    for (Int A=F-1;A && K<=maximum;--A,K+=3*(A+1)*A+1) {
                        ++block.visited;
                        const auto h=positions(K);
                        if (!(filter[h[0]/64]&(Int(1)<<(h[0]%64))) ||
                            !(filter[h[1]/64]&(Int(1)<<(h[1]%64)))) continue;
                        auto row=std::lower_bound(sources.begin(),sources.end(),K,
                                                 [](const Entry& r,Int value){return r.K<value;});
                        for (;row!=sources.end() && row->K==K;++row)
                            block.hits.push_back({K,F,A,row->packed});
                    }
                }
            }
        });
    }
    for (auto& t:threads) t.join();
    Int visited=0;
    std::vector<Hit> hits;
    for (const auto& block:blocks) {
        visited+=block.visited;
        hits.insert(hits.end(),block.hits.begin(),block.hits.end());
    }
    std::sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b) {
        return std::array<Int,4>{a.K,a.F,a.A,a.packed}<std::array<Int,4>{b.K,b.F,b.A,b.packed};
    });
    std::cout<<height<<" "<<sources.size()<<" "<<distinct<<" "<<visited<<" "<<hits.size()<<'\n';
    for (const auto& r:hits) {
        std::cout<<r.K<<" "<<r.F<<" "<<r.A;
        for (auto k:{24,16,8,0}) std::cout<<" "<<((r.packed>>k)&255);
        std::cout<<'\n';
    }
}
