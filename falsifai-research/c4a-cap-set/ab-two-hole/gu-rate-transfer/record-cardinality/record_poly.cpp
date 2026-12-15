// Source-dependent exact macro record polynomial; no original row table bundled.
// Input: 27 decimal row masks from the hash-pinned alternate_standalone.py.
#include <boost/multiprecision/cpp_int.hpp>
#include <array>
#include <vector>
#include <unordered_map>
#include <iostream>
#include <set>
#include <cassert>
using boost::multiprecision::cpp_int;
using namespace std;
constexpr int B=192, W=2048, M=138, O=1024;
using Map=unordered_map<int,cpp_int>;
struct Edge { int a,b,g,h,m,k; bool block; };
int bit(int r,int k){return (r>>k)&1;}
int main(){
 vector<int> rows; int r;while(cin>>r){assert(r>=0&&r<256);rows.push_back(r);}
 assert(rows.size()==27&&set<int>(rows.begin(),rows.end()).size()==27);
 cpp_int bound=1;for(int j=0;j<28;++j)bound*=54;assert(bound<(cpp_int(1)<<B));
 cpp_int mask=(cpp_int(1)<<B)-1;
 cout<<"{\"radix_bits\":"<<B<<",\"coefficient_bound\":\""<<bound<<"\",\"cells\":[";
 for(int s=0;s<2;++s)for(int t=0;t<2;++t){
  cpp_int accepted=0,all=0;size_t peak=0;
  for(int root=0;root<2;++root){
   array<Map,2> plain; array<cpp_int,2> blocked{}; plain[root][O*W+O]=1;
   for(int j=0;j<28;++j){
    vector<Edge> edges;
    for(int r:rows){
     if(j==14&&bit(r,2)!=s)continue;
     if(j==27&&1-bit(r,5)!=t)continue;
     int a=bit(r,0),b=1-bit(r,1),h=1-bit(r,4);
     int p=3*(a+b)-2,q=abs(a-b)-2*h*(a+b-1),d=a-b;
     int m=0;for(int k:{2,3,5,6,7})if(!(j==14&&k==2)&&!(j==27&&k==5))m+=bit(r,k);
     edges.push_back(j<14?Edge{a,b,4*p-2*d,3*q-4*d,m,h,r==236}:Edge{1-b,1-a,3*q,4*p,m,h,r==236});
    }
    array<Map,2> next;array<cpp_int,2> nb{},sum{};
    for(int a=0;a<2;++a)for(auto const& [key,v]:plain[a])sum[a]+=v;
    for(auto e:edges){
     int shift=B*e.m+e.k;
     nb[e.b]+=blocked[e.a]<<shift;
     if(e.block)nb[e.b]+=sum[e.a]<<shift;
     else for(auto const& [key,v]:plain[e.a]){
      int x=key/W-O+e.g,y=key%W-O+e.h;
      assert(x>-O&&x<O&&y>-O&&y<O);
      next[e.b][(x+O)*W+y+O]+=v<<shift;
     }
    }
    plain.swap(next);blocked.swap(nb);peak=max(peak,plain[0].size()+plain[1].size());
   }
   accepted+=blocked[root];all+=blocked[root];
   for(auto const&[key,v]:plain[root]){all+=v;if(key/W-O>=1+root&&key%W-O>=2-root)accepted+=v;}
  }
  if(s||t)cout<<',';
  cout<<"{\"in\":"<<s<<",\"out\":"<<t<<",\"peak\":"<<peak;
  for(auto pr:{pair<string,cpp_int>{"admitted",accepted}, {"unrestricted",all}}){
   cout<<",\""<<pr.first<<"\":[";cpp_int val=pr.second,total=0;
   for(int m=0;m<=M;++m){cpp_int c=val&mask;val>>=B;assert(c<=bound);total+=c;if(m)cout<<',';cout<<'"'<<c<<'"';}
   assert(val==0&&total<=bound);cout<<']';
  }
  cout<<'}';
 }
 cout<<"]}\n";
}
