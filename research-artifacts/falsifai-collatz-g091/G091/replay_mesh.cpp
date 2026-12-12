// Independent direct replay of the frozen G090 interval witnesses.
// Input: exact directed table from log_table.py, CSV from mesh_4085.cpp.
// Uses direct prime-by-prime deletion predicate, no interval band search.
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
using I=long long; using W=__int128_t;
int main(int argc,char**argv){
 assert(argc==3); int t[4097];ifstream tab(argv[1]);for(int &v:t)assert(bool(tab>>v));assert(t[0]==0&&t[4096]==4096);for(int j=1;j<4097;++j)assert(t[j]>=t[j-1]);
 struct Row{I l,u,n,cl,cu,d;};vector<Row> rows;ifstream f(argv[2]);string s;getline(f,s);I h=32768,maxn=0;
 while(getline(f,s)){replace(s.begin(),s.end(),',',' ');istringstream a(s);Row r;assert(bool(a>>r.l>>r.u>>r.n>>r.cl>>r.cu>>r.d));assert(r.l==h&&r.u>=r.l&&r.cl<=r.l&&r.cu>=r.u&&r.n>0&&r.n<=2097152);h=r.u+1;maxn=max(maxn,r.n);rows.push_back(r);}
 assert(h==118142989&&rows.size()==1161);int X=28*maxn+3;vector<bool> sieve(X+1,true);sieve[0]=sieve[1]=false;
 for(int p=2;I(p)*p<=X;++p)if(sieve[p])for(I v=I(p)*p;v<=X;v+=p)sieve[v]=false;
 struct Prime{int p;I lo,hi;};vector<Prime> ps;for(int p=2;p<=X;++p)if(sieve[p]){int b=0;while((1LL<<(b+1))<=p)++b;int k=(I(p)*4096)/(1LL<<b);ps.push_back({p,I(b)*4096+t[k-4096],I(b)*4096+t[k+1-4096]+1});}
 I tests=0,deleted=0,tighter=0,minSlack=1LL<<62;const W Q=4096000;
 for(auto r:rows){I d=0,x=28*r.n+3;for(auto P:ps){I p=P.p;if(p>x)break;I v=p,a=1;while(v<=x/p){v*=p;++a;}d+=a*P.hi;
  if(p>7){++tests;I b=(26*r.n)%p,c=(14*r.n)%p,e=(27*r.n)%p;I degree=b+4*c+4;
    // For odd central residue exponent, antisymmetry and properness;
    // for even exponent, coefficient degree < e after mod-p reduction.
    bool del=(b&1)?degree<=2*e:degree<=2*e-p;
    if(del){++deleted;d-=P.lo;}
  }
 }
 assert(d<=r.d);if(d<r.d)++tighter;
 W A=26*Q+191174*W(r.n)*4096+1000*W(d);W B=94780*W(r.n)*4096-12*Q-1000*W(d);
 assert(200*A<817*Q*r.l);assert(Q*r.u<B);
 W gap=min(817*Q*r.l-200*A,B-Q*r.u);assert(gap>0&&gap<(1LL<<62));minSlack=min(minSlack,I(gap));
 }
 cout<<"rows="<<rows.size()<<" max_n="<<maxn<<" sieve_limit="<<X<<" primes="<<ps.size()<<" direct_prime_predicates="<<tests<<" deletions="<<deleted<<" tighter_rows="<<tighter<<" minimum_integer_margin="<<minSlack<<" end="<<h<<"\n";
}
