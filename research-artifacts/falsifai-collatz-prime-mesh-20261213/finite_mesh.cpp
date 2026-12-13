#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <limits>
using u=uint64_t; using w=__uint128_t;
constexpr u S=1ULL<<60,Q=1ULL<<32,T=1000000000000ULL, inv=1442695040890ULL;
static u tab[8193],L2;
static std::vector<uint32_t> primes;
static std::vector<u> lows{0},highs{0};
static std::vector<std::pair<u,u>> powers;
struct Band{u ln,ld,rn,rd;};
static std::vector<Band> bands;
static u divup(w n,u d){assert(d>0);return (n+d-1)/d;}
static u bits(u n){assert(n>0);return 64-__builtin_clzll(n);}
void table(){
 for(u k=0;k<=8192;++k){u z=w(S)*k/(16384+k),z2=w(z)*z/S,t=z,sm=0;
  for(u j=1;j<=63;j+=2){sm+=t/j;t=w(t)*z2/S;}
  // Term floor error <2 fixed-point units, each quotient adds <1. 32 terms, factor 2;
  // tail <1 unit at S=2^60: 2/65 * (1/3)^65/(1-1/9) < 1/S.
  u lower=2*sm;tab[k]=lower/(S/Q);if(k==8192)L2=lower;
  assert(w(tab[k]+2)*(S/Q)>=w(lower)+193);
 }
 assert(w(L2)*inv>w(S)*T);
}
std::pair<u,u> logbounds(u p){u e=bits(p)-1,d=1ULL<<e,k=(p-d)*8192/d;
 assert(k<8192);u den=(8192+k)*d,rem=p*8192-den;assert(rem<d);
 u lin=w(rem)*Q/den;u lower=e*tab[8192]+tab[k]+lin-divup(lin+1,16384);
 u upper=e*(tab[8192]+2)+tab[k]+2+lin+1;assert(lower<=upper);return{lower,upper};}
void sieve(u cap){std::vector<bool> comp(cap/2+1,false);
 for(u p=3;p*p<=cap;p+=2)if(!comp[p/2])for(u j=p*p;j<=cap;j+=2*p)comp[j/2]=true;
 auto add=[&](u p){auto [l,h]=logbounds(p);primes.push_back(p);assert(UINT64_MAX-highs.back()>h);lows.push_back(lows.back()+l);highs.push_back(highs.back()+h);for(u x=p;x<=cap/p;){x*=p;powers.push_back({x,h});}};
 add(2);for(u p=3;p<=cap;p+=2)if(!comp[p/2])add(p);
 std::sort(powers.begin(),powers.end());for(size_t i=1;i<powers.size();i++)powers[i].second+=powers[i-1].second;
 assert(std::upper_bound(primes.begin(),primes.end(),1000000)-primes.begin()==78498);
 assert(std::upper_bound(primes.begin(),primes.end(),10000000)-primes.begin()==664579);
 if(cap>=100000000)assert(std::upper_bound(primes.begin(),primes.end(),100000000)-primes.begin()==5761455);
 fprintf(stderr,"sieve cap=%llu primes=%zu powers=%zu\n",(unsigned long long)cap,primes.size(),powers.size());}
size_t idx(u p){return std::upper_bound(primes.begin(),primes.end(),p)-primes.begin();}
u psi(u x){auto i=std::upper_bound(powers.begin(),powers.end(),std::pair<u,u>{x,UINT64_MAX});return highs[idx(x)]+(i==powers.begin()?0:(i-1)->second);}
// Choose by exact interval width in p/n. All endpoints are independently generated from
// the 13 negative chambers for the 13n,14n,14n;27n profile, period 1 in n/p.
void initbands(u count){for(u i=0;i<420;++i)for(u j=1;j<=13;++j){u ln,ld,rn,rd=27;rn=2*j+i*27;if(j<=7){ln=j+14*i;ld=14;}else{ln=2*j-1+26*i;ld=26;} bands.push_back({ln,ld,rn,rd});}
 auto width=[](Band b){return std::pair<u,u>{b.ld*b.rn-b.rd*b.ln,b.ln*b.rn};};
 std::sort(bands.begin(),bands.end(),[&](Band a,Band b){auto [an,ad]=width(a);auto [bn,bd]=width(b);return w(an)*bd>w(bn)*ad;});
 bands.resize(count);std::sort(bands.begin(),bands.end(),[](Band a,Band b){return w(a.ln)*b.ld<w(b.ln)*a.ld;});
 for(size_t i=0;i<bands.size();++i){auto b=bands[i];assert(w(b.ln)*b.rd<w(b.rn)*b.ld);if(i)assert(w(bands[i-1].rn)*b.ld<=w(b.ln)*bands[i-1].rd);}}
struct Row{u n,nat,E,G;};
Row row(u n,u cap){assert(n>=1&&28*n+3<=cap);u cost=psi(28*n+3),del=0;
 for(auto b:bands){ // p > (n+3/28)/v ; p < n/l. Exact strict inequalities, no exception set needed.
  u x=std::max<u>(7,(w(28*n+3)*b.rd)/(28*b.rn));u y=(w(n)*b.ld-1)/b.ln;
  assert(y<=cap);if(y>x){u a=lows[idx(y)],h=highs[idx(x)];if(a>h)del+=a-h;}}
 assert(del<=cost);u nat=divup(cost-del,Q);
 // common clearing bound 7+10n+ceil(natural cost)*upper reciprocal ln 2.
 w C=w(7+10*n)*T+w(nat)*inv;
 w U=w(3880800484ULL)*27*n*1000,V=w(6710100019ULL)*27*n*1000;
 assert(U>C+18*T);return{n,nat,u((U-C)/T)-18,divup(V+C,T)+25};}
int main(int argc,char**argv){assert(argc==6);u cap=strtoull(argv[1],0,10),start=strtoull(argv[2],0,10),target=strtoull(argv[3],0,10),nu=strtoull(argv[4],0,10),count=strtoull(argv[5],0,10);assert(cap<=110000000&&start>=1000000&&target>start&&nu>4000000000ULL&&count<=5460);
 table();sieve(cap);initbands(count);
 // Candidate index approximation is not trusted. Every accepted row satisfies exact
 // endpoint inequalities. Search limited nearby indices; a failure is reported, never skipped.
 u f=start,prev=0,rows=0,tests=0;w minmargin=~w(0);printf("begin,n,nat,E,G\n");
 while(f<target){u n0=std::min<u>((cap-3)/28,f/56),lo=std::max<u>(1,f/57-100),hi=n0;Row best{};
  // Approximate monotonicity used only for search; no proof depends on it.
  while(lo<=hi){u n=lo+(hi-lo)/2;Row r=row(n,cap);tests++;if(w(r.G)*1000000000ULL<=w(nu)*f){if(r.E>best.E)best=r;lo=n+1;}else hi=n-1;}
  // check 16 neighbours and accept exact inequalities only
  u center=best.n?best.n:hi;for(u n=std::max<u>(1,center-8);n<=center+8&&28*n+3<=cap;n++){Row r=row(n,cap);tests++;if(w(r.G)*1000000000ULL<=w(nu)*f&&r.E>best.E)best=r;}
  if(!best.n||best.E<=f+1){fprintf(stderr,"GAP frontier=%llu bestE=%llu tests=%llu\n",(unsigned long long)f,(unsigned long long)best.E,(unsigned long long)tests);return 2;}
  assert(best.n>=prev&&best.E-1>f&&w(best.G)*1000000000ULL<=w(nu)*f);w margin=w(nu)*f-w(best.G)*1000000000ULL;minmargin=std::min(minmargin,margin);
  printf("%llu,%llu,%llu,%llu,%llu\n",(unsigned long long)f,(unsigned long long)best.n,(unsigned long long)best.nat,(unsigned long long)best.E,(unsigned long long)best.G);if(++rows%100==0){fflush(stdout);fprintf(stderr,"rows=%llu frontier=%llu\n",(unsigned long long)rows,(unsigned long long)f);}prev=best.n;f=best.E-1;
 }
 assert(minmargin<=UINT64_MAX);fprintf(stderr,"PASS rows=%llu tests=%llu frontier=%llu minmargin=%llu\n",(unsigned long long)rows,(unsigned long long)tests,(unsigned long long)f,(unsigned long long)minmargin);
}
