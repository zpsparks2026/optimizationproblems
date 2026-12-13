#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using U=__uint128_t; using S=__int128_t;
static constexpr uint64_t a=1753,d=295;
static bool square(U n,U &r){r=(uint64_t)std::sqrt((long double)n);while(r*r>n)--r;while((r+1)*(r+1)<=n)++r;return r*r==n;}
static void print(U n){if(n>=10)print(n/10);std::cout<<(int)(n%10);}
int main(int argc,char**argv){uint64_t N=argc>1?std::stoull(argv[1]):10000;if(N>200000||N==0)return 2;
const std::array<int,19> mods={256,81,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,73};std::vector<std::vector<unsigned char>> ok;
for(int m:mods){std::vector<unsigned char> qr(m),tab(m*m);for(int i=0;i<m;i++)qr[i*i%m]=1;for(int q=0;q<m;q++)for(int p=0;p<m;p++){int64_t p2=p*p%m,q2=q*q%m,M=(p2+(d%m)*q2)%m;int64_t x=(4*(a%m)*(a%m)*p2*q2-(d%m)*M*M)%m;if(x<0)x+=m;tab[q*m+p]=qr[x];}ok.push_back(std::move(tab));}
uint64_t tests=0,passed=0,primitive=0,nonnegative=0,hits=0;
for(uint64_t q=1;17*q<=N;q++) {std::vector<int> row;for(int m:mods)row.push_back((q%m)*m);for(uint64_t p=17*q;p<=N&&p<=205*q;p++){if(p*p<d*q*q)continue;++tests;bool good=true;for(int j=0;j<(int)mods.size();j++)if(!ok[j][row[j]+p%mods[j]]){good=false;break;}if(!good)continue;++passed;if(std::gcd(p,q)!=1)continue;++primitive;U p2=(U)p*p,q2=(U)q*q,M=p2+d*q2;S z=(S)(4*(U)a*a*p2*q2)-(S)(d*M*M);if(z<0)continue;++nonnegative;U r;if(square((U)z,r)){++hits;std::cout<<"HIT p="<<p<<" q="<<q<<" root=";print(r);std::cout<<"\n";}}}
std::cout<<"N="<<N<<" tests="<<tests<<" allmod="<<passed<<" primitive="<<primitive<<" nonnegative="<<nonnegative<<" hits="<<hits<<"\n";}
