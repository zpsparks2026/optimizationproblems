#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_map>
using namespace std;using ll=long long;
struct Pt{int x=-1,y=0;bool operator==(const Pt&b)const{return x==b.x&&y==b.y;}};
struct Curve{
 int p,a,b; Curve(int p):p(p),a(mod(-1580017)),b(mod(557256278016LL)){} // coefficients checked independently below
 int mod(ll x)const{x%=p;if(x<0)x+=p;return x;}
 int inv(int x)const{assert(x);int r=p,s=x;ll u=0,v=1;while(s){int q=r/s,t=r%s;r=s;s=t;ll z=u-q*v;u=v;v=z;}assert(r==1);return mod(u);}
 int pow(int x,int e)const{int y=1;for(;e;e>>=1,x=mod(ll(x)*x))if(e&1)y=mod(ll(x)*y);return y;}
 int f(int x)const{return mod(ll(x)*mod(ll(x)*mod(x+a)+b));}
 Pt neg(Pt x)const{if(x.x>=0)x.y=mod(-x.y);return x;}
 Pt add(Pt x,Pt y)const{if(x.x<0)return y;if(y.x<0)return x;int t;if(x.x==y.x){if(mod(x.y+y.y)==0)return {};assert(x.y==y.y);t=mod(ll(mod(3LL*x.x*x.x+2LL*a*x.x+b))*inv(mod(2LL*x.y)));}else t=mod(ll(mod(y.y-x.y))*inv(mod(y.x-x.x)));int X=mod(ll(t)*t-a-x.x-y.x);return {X,mod(ll(t)*(x.x-X)-x.y)};}
 Pt mul(Pt x,int n)const{Pt y;for(;n;n>>=1,x=add(x,x))if(n&1)y=add(y,x);return y;}
 int sqrtmod(int n)const{if(!n)return 0;if(pow(n,(p-1)/2)!=1)return -1;if(p%4==3)return pow(n,(p+1)/4);int q=p-1,s=0;while(!(q&1)){q/=2;s++;}int z=2;while(pow(z,(p-1)/2)!=p-1)z++;int c=pow(z,q),r=pow(n,(q+1)/2),t=pow(n,q);while(t!=1){int i=1,u=mod(ll(t)*t);while(u!=1){u=mod(ll(u)*u);i++;}assert(i<s);int d=pow(c,1<<(s-i-1));r=mod(ll(r)*d);c=mod(ll(d)*d);t=mod(ll(t)*c);s=i;}assert(mod(ll(r)*r)==n);return r;}
 ll key(Pt x)const{return x.x<0?-1:ll(x.x)*p+x.y;}
 int literal()const{int count=p+1;for(int x=0;x<p;x++){int t=f(x);if(t)count+=(pow(t,(p-1)/2)==1?1:-1);}return count;}
};
long long fallbacks=0,extra=0,checks=0;int count(int p){Curve E(p);assert(E.a==E.mod(-1024LL*1024-729LL*729));assert(E.b==E.mod(1024LL*1024*729*729));if(p<100)return E.literal();int B=int(sqrt(4.0*p));while(ll(B+1)*(B+1)<=4LL*p)B++;while(ll(B)*B>4LL*p)B--;int lo=((p+1-B+3)/4)*4,hi=((p+1+B)/4)*4;assert(lo<=hi);vector<int> poss;for(int n=lo;n<=hi;n+=4)poss.push_back(n);int len=poss.size(),w=int(sqrt(len))+1;bool first=true;for(int x=1;x<p&&x<=100&&poss.size()>1;x++){int y=E.sqrtmod(E.f(x));if(y<=0)continue;Pt P{x,y};if(first){first=false;Pt four=E.mul(P,4);unordered_map<ll,vector<int>> tab;Pt t;for(int j=0;j<w;j++){tab[E.key(t)].push_back(j);t=E.add(t,four);}Pt step=E.neg(t),target=E.neg(E.mul(P,lo));vector<int> next;for(int i=0;i*w<len;i++){auto it=tab.find(E.key(target));if(it!=tab.end())for(int j:it->second){int k=i*w+j;if(k<len)next.push_back(lo+4*k);}target=E.add(target,step);}assert(!next.empty());sort(next.begin(),next.end());poss=move(next);}else{extra++;vector<int>next;for(int n:poss)if(E.mul(P,n).x<0)next.push_back(n);assert(!next.empty());poss=move(next);}checks++;}
 if(poss.size()==1){if(p<5000)assert(poss[0]==E.literal());return poss[0];}fallbacks++;int n=E.literal();assert(find(poss.begin(),poss.end(),n)!=poss.end());return n;}
int main(int argc,char**argv){int K=argc>1?stoi(argv[1]):3000000;vector<int> sp(K+1),a(K+1),prime; a[1]=1;for(int p=2;p<=K;p++){if(!sp[p]){sp[p]=p;prime.push_back(p);if(p==2)a[p]=0;else if(p==3)a[p]=-1;else if(p==5||p==59||p==1753)a[p]=1;else a[p]=p+1-count(p);}for(int q:prime){if(q>sp[p]||ll(p)*q>K)break;sp[p*q]=q;}if(sp[p]!=p){int q=sp[p],n=p/q;bool bad=q==2||q==3||q==5||q==59||q==1753;a[p]=a[q]*a[n]-(bad||n%q?0:q*a[n/q]);}assert(abs(a[p])<=p);}ofstream f("coeff.bin",ios::binary);f.write((char*)a.data(),a.size()*sizeof(int));cerr<<"K="<<K<<" primes="<<prime.size()<<" point_checks="<<checks<<" extra="<<extra<<" literal_fallbacks="<<fallbacks<<"\n";}
