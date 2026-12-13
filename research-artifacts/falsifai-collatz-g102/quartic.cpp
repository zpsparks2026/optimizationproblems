#include <iostream>
#include <numeric>
#include <array>
#include <vector>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;using U=unsigned long long;using B=boost::multiprecision::uint256_t;
int main(){const int N=12000;const vector<pair<U,U>> ratios={{1024,729},{729,512},{3,2},{205891132094649ULL,140737488355328ULL},{94143178827ULL,68719476736ULL},{387420489ULL,268435456ULL},{536870912ULL,387420489ULL},{137438953472ULL,94143178827ULL},{281474976710656ULL,205891132094649ULL},{4,3}};const vector<int> ps={64,63,65,11,13,17,19,23,29,31,37,41,43,47,53,59};vector<int> phi(N+1);iota(phi.begin(),phi.end(),0);for(int p=2;p<=N;p++)if(phi[p]==p)for(int j=p;j<=N;j+=p)phi[j]-=phi[j]/p;long long total=0;for(int v=2;v<=N;v++)total+=phi[v];
for(auto [a,b]:ratios){vector<vector<unsigned char>> ok;for(int p:ps){vector<unsigned char> qr(p);for(int j=0;j<p;j++)qr[j*j%p]=1;vector<unsigned char> t(p*p);int aa=(a%p)*(a%p)%p,bb=(b%p)*(b%p)%p;for(int u=0;u<p;u++)for(int v=0;v<p;v++){int U2=u*u%p,V2=v*v%p;t[u*p+v]=qr[((V2-U2+p)%p)*((aa*V2-bb*U2+p*p)%p)%p];}ok.push_back(move(t));}
long long full=0,hits=0;for(int v=2;v<=N;v++){vector<int> vr;for(int p:ps)vr.push_back(v%p);for(int u=1;u<v;u++){bool pass=true;for(int j=0;j<(int)ps.size();j++)if(!ok[j][(u%ps[j])*ps[j]+vr[j]]){pass=false;break;}if(!pass||gcd(u,v)!=1)continue;full++;B z=B(v*v-u*u)*(B(a)*a*v*v-B(b)*b*u*u);B s=sqrt(z);if(s*s==z){hits++;cout<<a<<'/'<<b<<" hit "<<u<<'/'<<v<<" sqrt="<<s<<endl;}}}cout<<a<<'/'<<b<<" count="<<total<<" full="<<full<<" hits="<<hits<<endl;}}
