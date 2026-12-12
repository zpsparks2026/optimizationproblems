#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using ll=long long;
constexpr int N=1<<21, X=28*N+3, SCALE=4096;
constexpr ll START=32768, END=118142989;
struct Bound {ll lo,hi;};
struct Band{int a,b,c,d;}; // open (a/b,c/d) for n/p
constexpr Band base[]={ {1,14,2,27},{1,7,4,27},{3,14,2,9},{2,7,8,27},{5,14,10,27},{3,7,4,9},{1,2,14,27},{15,26,16,27},{17,26,2,3},{19,26,20,27},{21,26,22,27},{23,26,8,9},{25,26,26,27} };
vector<int> primes, powers; vector<ll> plo, phi, powhi; int tab[4097];
Bound logbounds(int p){int b=31-__builtin_clz((unsigned)p); int j=int((ll(p)*4096)>>b); assert(j>=4096 && j<8192); return {ll(b)*SCALE+tab[j-4096],ll(b)*SCALE+tab[j+1-4096]+1};}
ll prefix(const vector<int>& v,const vector<ll>& sums,ll x){return sums[upper_bound(v.begin(),v.end(),x)-v.begin()];}
ll clearlcm(int n){
 ll u=prefix(primes,phi,28*n+3)+prefix(powers,powhi,28*n+3);
 // For small n use direct exact fractional deletion test, including valid endpoints.
 if(n<=10000){
   for(size_t i=0;i<primes.size()&&primes[i]<=28*n+3;++i){
     ll p=primes[i]; if(p<=7)continue;
     ll E=((26LL*n-p)%(2*p)+2*p)%(2*p)+4*(14LL*n%p)-2*(27LL*n%p);
     if(E < -3) u-=plo[i+1]-plo[i];
   }
   return u;
 }
 // Delete one factor p for every p in one of these disjoint intervals. p>81 ensures strict 2pE<-3.
 for(int k=0;k<8;++k)for(auto z:base){
   ll a=z.a+ll(k)*z.b,c=z.c+ll(k)*z.d;
   ll L=max(81LL,ll(n)*z.d/c), R=(ll(n)*z.b-1)/a;
   if(L<R)u-=prefix(primes,plo,R)-prefix(primes,plo,L);
 }
 return u; // scaled strict upper bound on log2(d')
}
// 26+191.174*n+log2 d' < (817/200)h and h+12+log2 d'<94.78*n.
// Scale by 1000*SCALE, compare strictly using integer arithmetic.
Bound cover(int n){ll u=clearlcm(n), Q=1000LL*SCALE;
 ll a=26*Q+191174LL*n*SCALE+1000*u;
 ll b=94780LL*n*SCALE-12*Q-1000*u;
 return {a*200/(817*Q)+1,(b-1)/Q};
}
int main(int argc,char**argv){
 assert(argc==2);ifstream t(argv[1]);for(int &x:tab)assert(bool(t>>x));assert(tab[0]==0&&tab[4096]==4096);
 // Odd-only sieve with deterministic complete coverage.
 vector<bool> composite(X/2+1,false);primes.push_back(2);
 for(int p=3;p<=X;p+=2){if(composite[p/2])continue;primes.push_back(p);if(ll(p)*p<=X)for(ll j=ll(p)*p;j<=X;j+=2LL*p)composite[j/2]=true;}
 plo.push_back(0);phi.push_back(0);vector<pair<int,ll>> events;
 for(int p:primes){auto B=logbounds(p);plo.push_back(plo.back()+B.lo);phi.push_back(phi.back()+B.hi);for(ll v=ll(p)*p;v<=X;){events.push_back({int(v),B.hi});if(v>X/p)break;v*=p;}}
 sort(events.begin(),events.end());powhi.push_back(0);for(auto e:events){powers.push_back(e.first);powhi.push_back(powhi.back()+e.second);}
 // Greedy exact cover: find a schedule n that covers the next uncovered h.
 // Search nearby using monotone approximate height relationship ONLY as generation, no coverage assumption.
 ll h=START; int n=1, count=0;ll minwidth=1LL<<60;int min_n=0,max_n=0;
 cout<<"height_lo,height_hi,n,computed_lo,computed_hi,clearlcm_upper_scaled\n";
 while(h<END){
   // Each evaluated interval checked exactly. Advance in n by up to 1/10000*n, or 1.
   // Greedy select max right endpoint among candidates with lo<=h; can recover skipped small n by fallback.
   int guess=int(h*2/113);
   int low=max(1,guess-guess/20-20),high=min(N,guess+guess/20+20);
   int step=max(1,guess/10000);int bestn=0;Bound best{0,h-1};
   // Start near last witness. Scan only until interval lower endpoint exceeds h by robust margin;
   // scan complete small range for early/fragile part.
   for(int i=low;i<=high;i+=step){auto b=cover(i);if(b.lo<=h&&b.hi>=h&&b.hi>best.hi){best=b;bestn=i;}}
   if(bestn==0){for(int i=low;i<=high;++i){auto b=cover(i);if(b.lo<=h&&b.hi>=h&&b.hi>best.hi){best=b;bestn=i;}}}
   if(bestn==0){cerr<<"GAP "<<h<<" candidates "<<low<<".."<<high<<"\n";return 2;}
   ll hi=min(END-1,best.hi);assert(best.lo<=h&&hi>=h);
   cout<<h<<','<<hi<<','<<bestn<<','<<best.lo<<','<<best.hi<<','<<clearlcm(bestn)<<'\n';
   if(count==0)min_n=bestn;max_n=max(max_n,bestn);++count;minwidth=min(minwidth,hi-h+1);h=hi+1;n=bestn;
 }
 cerr<<"primes="<<primes.size()<<" powers="<<powers.size()<<" bands="<<count<<" first_n="<<min_n<<" max_n="<<max_n<<" min_assigned_width="<<minwidth<<" end="<<h<<"\n";
}
