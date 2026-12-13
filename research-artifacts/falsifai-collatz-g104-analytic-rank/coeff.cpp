#include <iostream>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <cassert>
using namespace std;
int main(int argc,char**argv){int A=atoi(argv[1]),B=atoi(argv[2]),K=atoi(argv[3]); vector<int> spf(K+1),ap(K+1),an(K+1);an[1]=1;for(int p=2;p<=K;p++)if(!spf[p]){for(int n=p;n<=K;n+=p)if(!spf[n])spf[n]=p; if(p==2){ap[p]=0;continue;}int a=(1LL*A*A)%p,b=(1LL*B*B)%p;if(!a||!b){ap[p]=(p%4==1?1:-1);continue;}if(a==b){ap[p]=1;continue;}vector<int> chi(p,-1);chi[0]=0;for(int x=1;x<p;x++)chi[1LL*x*x%p]=1;int t=0;for(int x=0;x<p;x++)t+=chi[x]*chi[(x-a+p)%p]*chi[(x-b+p)%p];ap[p]=-t;assert(1LL*t*t<=4LL*p);}for(int n=2;n<=K;n++){int p=spf[n],m=n,e=0;while(m%p==0){m/=p;e++;}int v=1,w=ap[p];for(int j=2;j<=e;j++){int z=ap[p]*w-((p!=2 && A%p && B%p && (1LL*A*A-1LL*B*B)%p)?p*v:0);v=w;w=z;}an[n]=an[m]*w;}for(int i=1;i<=K;i++)cout<<an[i]<<'\n';}
