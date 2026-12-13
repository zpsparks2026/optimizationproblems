#include <iostream>
#include <numeric>
#include <algorithm>
#include <array>
using namespace std; using I=__int128_t; using U=unsigned long long;
bool smooth(U x){while(x%2==0)x/=2;while(x%3==0)x/=3;return x==1;}
int main(){int N=220;long long tested=0,spread=0,split=0,hit=0;for(U a=1;a+3<=N;a++)for(U b=a+1;b+2<=N;b++)for(U c=b+1;c+1<=N;c++)for(U d=c+1;d<=N;d++){if(gcd(gcd(a,b),gcd(c,d))!=1)continue;tested++;U A=a*a,B=b*b,C=c*c,D=d*d;array<U,4>w{a*(B-A)*(C-A)*(D-A),b*(B-A)*(C-B)*(D-B),c*(C-A)*(C-B)*(D-C),d*(D-A)*(D-B)*(D-C)};auto z=w;sort(z.begin(),z.end());if(I(1000)*z[3]>=I(1478)*z[0])continue;spread++;if(I(1000)*z[2]<=I(1353)*z[1])continue;split++;U g=gcd(gcd(z[0],z[1]),gcd(z[2],z[3]));if(!smooth(z[0]/g)||!smooth(z[1]/g)||!smooth(z[2]/g)||!smooth(z[3]/g))continue;hit++;cout<<"hit "<<a<<' '<<b<<' '<<c<<' '<<d<<" denominators ";for(auto x:w)cout<<x/g<<' ';cout<<endl;}cout<<"N="<<N<<" tested="<<tested<<" spread="<<spread<<" split="<<split<<" hits="<<hit<<endl;}
