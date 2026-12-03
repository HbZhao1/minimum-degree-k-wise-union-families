// Direct mixed six-circuit counts, independent of subspace Mobius inversion.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <vector>

static bool independent(const std::array<unsigned,5>& vectors) {
    std::array<unsigned,5> piv{};
    for(auto v:vectors) {
        while(v) {
            unsigned j=31-__builtin_clz(v);
            if(piv[j]) v^=piv[j];
            else {piv[j]=v;break;}
        }
        if(!v) return false;
    }
    return true;
}
int main(int argc,char** argv) {
    if(argc!=3) throw std::runtime_error("Usage: direct_sixth REPRESENTATIVES_BIN OUTPUT_BIN");
    std::vector<std::uint32_t> circuits;
    for(unsigned a=1;a<32;++a) for(unsigned b=a+1;b<32;++b)
    for(unsigned c=b+1;c<32;++c) for(unsigned d=c+1;d<32;++d)
    for(unsigned e=d+1;e<32;++e) {
        unsigned f=a^b^c^d^e;
        if(f<=e || !independent({a,b,c,d,e})) continue;
        circuits.push_back((1U<<a)|(1U<<b)|(1U<<c)|(1U<<d)|(1U<<e)|(1U<<f));
    }
    if(circuits.size()!=13888) throw std::runtime_error("Wrong six-circuit count");
    unsigned fact[]={1,1,2,6,24,120,720};
    std::array<std::array<unsigned,7>,7> contributions{};
    for(unsigned t=0;t<=6;++t) for(unsigned a=0;a<=t;++a)
        contributions[t][a]=fact[a]*fact[6-a]*fact[t]/(fact[a]*fact[t-a]);
    std::ifstream in(argv[1],std::ios::binary);
    if(!in) throw std::runtime_error("Cannot open representatives");
    std::vector<unsigned char> raw{std::istreambuf_iterator<char>(in),std::istreambuf_iterator<char>()};
    if(raw.size()!=3155*8) throw std::runtime_error("Wrong representative count");
    std::ofstream out(argv[2],std::ios::binary);
    for(unsigned index=0;index<3155;++index) {
        std::uint32_t G=0,H=0;
        for(unsigned j=0;j<4;++j) {G|=std::uint32_t(raw[8*index+j])<<(8*j);H|=std::uint32_t(raw[8*index+4+j])<<(8*j);}
        std::array<std::uint32_t,7> counts{};
        for(auto circuit:circuits) if((H&circuit)==circuit) {
            unsigned t=__builtin_popcount(G&circuit);
            for(unsigned a=0;a<=t;++a) counts[a]+=contributions[t][a];
        }
        for(auto v:counts) {
            if(v>9999360) throw std::runtime_error("Invalid ordered-circuit count");
            for(unsigned j=0;j<4;++j) out.put(char((v>>(8*j))&255U));
        }
    }
    std::cout<<"Directly counted all 13888 six-circuits for all 3155 representatives.\n";
}
