#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
using I=uint64_t;using W=__uint128_t;
const I M=32768,S=1ULL<<60,Q=1ULL<<36,T=1000000000000ULL,INV=1442695040890ULL;
I ceilq(W x,I d){return (x+d-1)/d;}
std::vector<I> low(M+1),high(M+1),pr,pl{0},ph{0},pv,ps{0};
// Telescoping log table: ln((a+1)/a)=2atanh(1/(2a+1)). Two terms; at S scale
// remainder <1 unit for a>=32768, term floors lose <2 units. No recurrence from generator.
void setup(){I accum=0;for(I k=1;k<=M;k++){I b=2*(M+k-1)+1;accum+=2*W(S)/b+2*W(S)/(3*W(b)*b*b);low[k]=accum/(S/Q);high[k]=ceilq(W(accum)+3*k,S/Q);}assert(W(accum)*INV>W(S)*T);}
std::pair<I,I> lg(I p){I e=63-__builtin_clzll(p),d=1ULL<<e,k=(p-d)*M/d,den=(M+k)*d,rem=p*M-den;assert(rem<d&&k<M);I l=W(rem)*Q/den;return{e*low[M]+low[k]+l-ceilq(l+1,2*M),e*high[M]+high[k]+l+1};}
void build(I cap){std::vector<unsigned char> c(cap+1);for(I p=2;p*p<=cap;p++)if(!c[p])for(I j=p*p;j<=cap;j+=p)c[j]=1;std::vector<std::pair<I,I>> pp;for(I p=2;p<=cap;p++)if(!c[p]){auto [l,h]=lg(p);assert(UINT64_MAX-ph.back()>h);pr.push_back(p);pl.push_back(pl.back()+l);ph.push_back(ph.back()+h);for(I v=p;v<=cap/p;){v*=p;pp.emplace_back(v,h);}}std::sort(pp.begin(),pp.end());for(auto [v,h]:pp){pv.push_back(v);ps.push_back(ps.back()+h);}assert(pr.size()==6303309&&pv.size()==1461);}
I idx(const std::vector<I>&a,I x){return std::upper_bound(a.begin(),a.end(),x)-a.begin();}
struct B{I a,b,c,d;};
std::vector<B> chambers(){std::vector<B> x;for(I z=0;z<420;z++){for(I j=1;j<=7;j++)x.push_back({14*z+j,14,27*z+2*j,27});for(I j=8;j<=13;j++)x.push_back({26*z+2*j-1,26,27*z+2*j,27});}std::sort(x.begin(),x.end(),[](B l,B r){return W(l.b*l.c-l.d*l.a)*r.a*r.c>W(r.b*r.c-r.d*r.a)*l.a*l.c;});x.resize(1000);return x;}
I natural(I n,const std::vector<B>&b){I X=28*n+3;assert(X<=110000000);I upper=ph[idx(pr,X)]+ps[idx(pv,X)],d=0;for(auto z:b){I L=std::max<I>(7,W(28*n+3)*z.d/(28*z.c)),U=(W(n)*z.b-1)/z.a;if(U>L){I a=pl[idx(pr,U)],b=ph[idx(pr,L)];if(a>b)d+=a-b;}}assert(d<=upper);return ceilq(upper-d,Q);}
int main(int argc,char**argv){assert(argc==2);setup();build(110000000);auto b=chambers();std::ifstream f(argv[1]);assert(f);std::string s;std::getline(f,s);assert(s=="begin,n,nat,E,G");I prev=50000000,rows=0,better=0;W margin=~W(0);while(std::getline(f,s)){for(char&c:s)if(c==',')c=' ';std::istringstream is(s);I begin,n,nat,E,G;assert(is>>begin>>n>>nat>>E>>G);I v=natural(n,b);assert(v<=nat);better+=v<nat;W C=W(7+10*n)*T+W(nat)*INV;I ee=(W(3880800484ULL)*27*n*1000-C)/T-18,gg=ceilq(W(6710100019ULL)*27*n*1000+C,T)+25;assert(ee==E&&gg==G&&begin==prev&&E-1>prev);W a=W(4054330000ULL)*prev,bg=W(G)*1000000000ULL;assert(a>=bg);margin=std::min(margin,a-bg);
prev=E-1;rows++;}assert(rows==5405&&prev==200037104&&margin==2800000);std::cout<<"PASS independent sieve/log table: "<<rows<<" rows; "<<better<<" strictly smaller natural-cost bounds; frontier "<<prev<<"; minmargin "<<(I)margin<<"\n";}
