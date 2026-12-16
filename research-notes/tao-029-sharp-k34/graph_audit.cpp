// Exhaustive seven-vertex adversarial test, all 2^21 simple graphs, embedded in N=43 by isolated vertices.
#include <cstdio>
#include <cstdint>
#include <algorithm>
#include <cassert>
using ll=long long;
int pc(unsigned x){return __builtin_popcount(x);}
int C2(int x){return x*(x-1)/2;}
int C3(int x){return x*(x-1)*(x-2)/6;}
int main(){
 int u[21],v[21],n=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){u[n]=i;v[n++]=j;}
 ll graphs=0,free=0,tri_free=0,bad=0,tf_bad=0,detect=0,tf_detect=0,special=0,combined=0;
 for(unsigned m=0;m<(1u<<21);m++){
  unsigned A[7]={};for(int k=0;k<21;k++)if((m>>k)&1){A[u[k]]|=1u<<v[k];A[v[k]]|=1u<<u[k];}
  bool bic=false,tri=false;int E=pc(m),W=0,S=0,Q2=0;
  for(int i=0;i<7;i++){int d=pc(A[i]);W+=C2(d);S+=C3(d);for(int j=i+1;j<7;j++){int c=pc(A[i]&A[j]);Q2+=C2(c);if(c&&((A[i]>>j)&1))tri=true;for(int k=j+1;k<7;k++)if(pc(A[i]&A[j]&A[k])>=4)bic=true;}}
  assert(Q2%2==0);int Q=Q2/2;bool cut=false;
  for(int k=2;k<=10;k++)if(8*(k-1)*Q>6*S+k*(k-1)*W)cut=true;
  bool sp=12*Q+7*W>12*S+18*E;
  graphs++;
  if(!bic){free++;assert(!cut);if(!tri){tri_free++;assert(!sp);}}
  else{bad++;if(cut)detect++;if(!tri){tf_bad++;if(cut)tf_detect++;if(sp)special++;if(cut||sp)combined++;}}
 }
 printf("graphs=%lld K34_free=%lld triangle_and_K34_free=%lld containing_K34=%lld family_detected=%lld triangle_free_containing_K34=%lld family_detected_tf=%lld special_detected_tf=%lld combined_detected_tf=%lld\n",graphs,free,tri_free,bad,detect,tf_bad,tf_detect,special,combined);
}
