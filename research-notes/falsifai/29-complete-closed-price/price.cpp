#include <array>
#include <vector>
#include <iostream>
#include <cstdint>
#include <cassert>
using I=int64_t; using E=std::array<I,2>; using A=std::array<I,6>; constexpr I Q=10000;
I d3(I a,I b,I c,I d,I e,I f,I g,I h,I i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
bool reject(const A&x){I a=x[0],b=x[1],c=x[2],d=x[3],e=x[4],f=x[5];
 // Nonnegative off-diagonal edges can never connect negative components.
 unsigned reach=1; for(int z=0;z<3;z++){if(a<0&&(reach&3))reach|=3;if(b<0&&(reach&5))reach|=5;if(c<0&&(reach&9))reach|=9;if(d<0&&(reach&6))reach|=6;if(e<0&&(reach&10))reach|=10;if(f<0&&(reach&12))reach|=12;} if(reach!=15)return false;
 I U=d3(Q,d,e,d,Q,f,e,f,Q), V=-d3(a,d,e,b,Q,f,c,f,Q), W=d3(a,Q,e,b,d,f,c,e,Q), X=-d3(a,Q,d,b,d,Q,c,e,f);
 if(U<0||V<0||W<0||X<0||Q*U+a*V+b*W+c*X>=0)return false;
 return d3(Q,b,c,b,Q,f,c,f,Q)>=0 && d3(Q,a,c,a,Q,e,c,e,Q)>=0 && d3(Q,a,b,a,Q,d,b,d,Q)>=0 && -d3(Q,b,c,a,d,e,c,f,Q)>=0 && d3(Q,b,c,a,d,e,b,Q,f)>=0 && -d3(Q,a,c,a,Q,e,b,d,f)>=0;
}
int price(const std::array<E,6>&b){constexpr int p[6]={0,0,0,1,1,2},q[6]={1,2,3,2,3,3};int r=0;for(int s=0;s<8;s++){A a;for(int i=0;i<6;i++){bool eq=((s<<1)>>p[i]&1)==((s<<1)>>q[i]&1);a[i]=eq?b[i][1]:-b[i][0];}if(reject(a))r|=1<<s;}return r;}
int main(){int k;while(std::cin>>k){std::array<int,6> m;for(int&x:m)std::cin>>x;std::array<std::vector<E>,6> O;I n=1;for(auto &o:O){int t;std::cin>>t;o.resize(t);n*=t;for(auto& z:o){std::cin>>z[0]>>z[1];assert(-Q<=z[0]&&z[0]<=z[1]&&z[1]<=Q);}}I bad=0,pos=0;std::array<I,8> orth{};std::array<E,6>b;for(auto a:O[0])for(auto c:O[1])for(auto d:O[2])for(auto e:O[3])for(auto f:O[4])for(auto g:O[5]){b={a,c,d,e,f,g};int r=price(b);bad+=r!=0;pos+=(r&1)!=0;for(int s=0;s<8;s++)orth[s]+=(r>>s)&1;}std::cout<<k;for(int x:m)std::cout<<' '<<x;std::cout<<' '<<n<<' '<<pos<<' '<<bad;for(I x:orth)std::cout<<' '<<x;std::cout<<'\n';}}
