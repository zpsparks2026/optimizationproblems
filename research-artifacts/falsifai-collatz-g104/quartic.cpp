#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using U=__uint128_t;
static constexpr uint64_t A=1024,B=729;
static constexpr uint64_t D=A*A-B*B;
static bool sq(U n) {
    U r=(uint64_t)std::sqrt((long double)n);
    while(r*r>n)--r;
    while((r+1)*(r+1)<=n)++r;
    return r*r==n;
}
static void print(U n) {if(n>=10)print(n/10);std::cout<<(int)(n%10);}
int main(int argc,char**argv){
    const uint64_t d=argc>1?std::stoull(argv[1]):295, N=argc>2?std::stoull(argv[2]):10000;
    if(D%d || N>100000 || N<1 || d>517135) return 2;
    const uint64_t a=D/d,b=2*(A*A+B*B),c=D*d;
    const std::array<int,19> mods={256,81,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,73};
    std::vector<std::vector<unsigned char>> ok;
    for(int m:mods){
        std::vector<unsigned char> qr(m,0),tab(m*m,0);
        for(int i=0;i<m;++i)qr[i*i%m]=1;
        for(int j=0;j<m;++j)for(int i=0;i<m;++i){
            uint64_t p2=(uint64_t)i*i%m,q2=(uint64_t)j*j%m;
            uint64_t v=((a%m)*p2*p2+(b%m)*p2*q2+(c%m)*q2*q2)%m;
            tab[j*m+i]=qr[v];
        }
        ok.push_back(std::move(tab));
    }
    // Enumerate p along only the surviving mod-256 residue classes, then
    // all other modular filters. Exact gcd and exact square test at end.
    uint64_t tests=0,passed=0,primitive=0,hits=0;
    for(uint64_t q=1;q<=N;++q){
        std::vector<int> row;for(int m:mods)row.push_back((q%m)*m);
        for(int s=0;s<256;++s){if(!ok[0][row[0]+s])continue;
            for(uint64_t p=s?s:256;p<=N;p+=256){++tests;
                bool good=true;
                for(int j=1;j<(int)mods.size();++j)if(!ok[j][row[j]+p%mods[j]]){good=false;break;}
                if(!good)continue;++passed;
                if(std::gcd(p,q)!=1)continue;++primitive;
                U p2=(U)p*p,q2=(U)q*q,v=(U)a*p2*p2+(U)b*p2*q2+(U)c*q2*q2;
                if(sq(v)){++hits;std::cout<<"HIT d="<<d<<" p="<<p<<" q="<<q<<" square=";print(v);std::cout<<"\n";}
            }
        }
    }
    std::cout<<"d="<<d<<" N="<<N<<" pairs="<<N*N<<" mod256="<<tests<<" allmod="<<passed<<" primitive="<<primitive<<" hits="<<hits<<"\n";
}
