// Independent integer enumeration. Rows and entries sorted in tuple order;
// actual minimum is first entry of lexicographically first row.
#include <algorithm>
#include <array>
#include <iostream>
#include <unordered_map>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;using boost::multiprecision::cpp_int;
using Table=array<array<unsigned,3>,3>;
uint64_t pack(Table t){for(auto &r:t)sort(r.begin(),r.end());sort(t.begin(),t.end());uint64_t v=0;for(auto r:t)for(auto a:r)v=(v<<4)|a;return v;}
Table unpack(uint64_t v){Table t{};for(int r=2;r>=0;r--)for(int c=2;c>=0;c--){t[r][c]=v&15;v>>=4;}return t;}
int main(){cpp_int A("703125000000000"), B("34246804710903"),den("3034038727194381"),power=1;unordered_map<uint64_t,cpp_int> dist{{0,1}};for(int n=1;n<=12;n++){
 unordered_map<uint64_t,cpp_int> next; for(auto const &[key,count]:dist){Table t=unpack(key);cpp_int ca=count*A,cb=count*B;for(int r=0;r<3;r++){
  int s=(r+1)%3,u=(r+2)%3;Table q=t;for(int c=0;c<3;c++){q[s][c]++;q[u][c]++;}next[pack(q)]+=ca;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){Table z=q;z[s][i]--;z[u][j]--;next[pack(z)]+=cb;}
 }}dist.swap(next);power*=den;array<cpp_int,13> bins{};cpp_int total=0;for(auto const &[key,count]:dist){Table t=unpack(key);unsigned m=t[0][0];for(auto r:t)for(auto x:r)m=min(m,x);bins[m]+=count;total+=count;}if(total!=power)return 2;cout<<n<<' '<<dist.size()<<' '<<total;for(int i=0;i<=n;i++)cout<<' '<<bins[i];cout<<'\n';}
}
