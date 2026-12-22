// Independent CHL check using generic six-term determinant and cofactor indexing.
#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
#include <cassert>
using I=int64_t;using E=std::array<I,2>;using M=std::array<std::array<I,4>,4>;constexpr I Q=10000;
I cofactor(const M& a,int i,int j){I x[9];int p=0;for(int k=0;k<4;k++)if(k!=i)for(int l=0;l<4;l++)if(l!=j)x[p++]=a[k][l];I t=x[0]*x[4]*x[8]+x[1]*x[5]*x[6]+x[2]*x[3]*x[7]-x[2]*x[4]*x[6]-x[1]*x[3]*x[8]-x[0]*x[5]*x[7];return ((i+j)&1)?-t:t;}
bool bad(const M& a){I det=0;for(int j=0;j<4;j++){I c=cofactor(a,0,j);if(c<0)return false;det+=a[0][j]*c;}if(det>=0)return false;for(int i=1;i<4;i++)for(int j=i;j<4;j++)if(cofactor(a,i,j)<0)return false;return true;}
int main(){int k;while(std::cin>>k){std::array<int,6> m;for(int &x:m)std::cin>>x;std::array<std::vector<E>,6> O;I n=1;for(auto&o:O){int t;std::cin>>t;o.resize(t);n*=t;for(auto& z:o)std::cin>>z[0]>>z[1];}I all=0,pos=0;std::array<I,8> orth{};for(I ix=0;ix<n;ix++){I j=ix;std::array<E,6>b;for(int p=5;p>=0;p--){b[p]=O[p][j%O[p].size()];j/=O[p].size();}int r=0;for(int s=0;s<8;s++){M a{};int p=0;for(int i=0;i<4;i++){a[i][i]=Q;for(int j=i+1;j<4;j++){bool equal=((s<<1)>>i&1)==((s<<1)>>j&1);a[i][j]=a[j][i]=equal?b[p][1]:-b[p][0];p++;}}if(bad(a)){r|=1<<s;orth[s]++;}}all+=r!=0;pos+=(r&1)!=0;}std::cout<<k;for(int x:m)std::cout<<' '<<x;std::cout<<' '<<n<<' '<<pos<<' '<<all;for(I x:orth)std::cout<<' '<<x;std::cout<<'\n';}}
