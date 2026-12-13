#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using U=uint64_t;
struct R{U key, widths; bool operator<(const R& o)const{return key<o.key||(key==o.key&&widths<o.widths);}};
U core(U a){while(a%2==0)a/=2;while(a%3==0)a/=3;return a;}
int main(int argc,char**argv){U L=argc>1?std::stoull(argv[1]):4000;if(L>7000||!L)return 2;
std::vector<R> rows;rows.reserve(L*(L+1)/2);
for(U a=1;a<=L;++a)for(U b=a;b<=L;++b){U n=a*a+b*b,c=core(a*b);rows.push_back({(n<<32)|c,(a<<32)|b});}
std::sort(rows.begin(),rows.end());U comparisons=0,primitive=0,band=0;std::map<std::pair<U,U>,U> ratios;
for(size_t i=0,j;i<rows.size();i=j){for(j=i+1;j<rows.size()&&rows[j].key==rows[i].key;++j){}for(size_t k=i;k<j;++k)for(size_t l=k+1;l<j;++l){++comparisons;U a=rows[k].widths>>32,b=rows[k].widths&0xffffffff,c=rows[l].widths>>32,d=rows[l].widths&0xffffffff;if(std::gcd(std::gcd(a,b),std::gcd(c,d))!=1)continue;++primitive;U x=a*b,y=c*d;if(x<y){std::swap(a,c);std::swap(b,d);std::swap(x,y);}U g=std::gcd(x,y),A=x/g,B=y/g;auto key=std::make_pair(A,B);if(++ratios[key]==1)std::cout<<"ratio "<<A<<'/'<<B<<" widths "<<a<<','<<b<<','<<c<<','<<d<<"\n";if(A*1000>B*1353&&A*1000<B*1478){++band;std::cout<<"IN-BAND "<<A<<'/'<<B<<" widths "<<a<<','<<b<<','<<c<<','<<d<<"\n";}}}
std::cout<<"L="<<L<<" rows="<<rows.size()<<" equal_norm_core="<<comparisons<<" primitive="<<primitive<<" ratios="<<ratios.size()<<" inband="<<band<<"\n";}
