#include "aggregate.hpp"
#include <iostream>
#include <memory>
#include <string>
using namespace kgagg;
int main(){try{
 int n,m,s;ck(bool(std::cin>>n>>m>>s),"header");ck(n>=1&&n<=1401&&(n&1)&&m>=0&&m<=2100,"header shape");ck(s>=1&&s<=16&&s<=int64_t(m+1)*(m+2)/2,"shards");
 Mat a(m+1,std::vector<W>(n+1)),c=a;std::vector<W> lin(n+1),v(n+1);for(auto& row:a)for(auto& x:row)ck(bool(std::cin>>x),"A read");for(auto& row:c)for(auto& x:row)ck(bool(std::cin>>x),"C read");for(auto& x:lin)ck(bool(std::cin>>x),"lin read");
 Profile p(n,m,a);std::vector<std::unique_ptr<Shard>> owned;std::vector<const Shard*> refs;
 for(int z=0;z<s;++z){owned.push_back(std::make_unique<Shard>(p,p.count*z/s,p.count*(z+1)/s));auto& shard=*owned.back();while(!shard.complete()){for(auto& x:v)ck(bool(std::cin>>x),"V read");shard.add(shard.i(),shard.k(),v);}refs.push_back(&shard);}
 std::string extra;ck(!(std::cin>>extra),"trailing");Mat out=finish(p,refs,c,lin);std::cout<<n<<' '<<(n+1)*(n+3)/4<<'\n';for(int j=0;j<=n;++j)for(int d=1-(j&1);d<=n-j;d+=2)std::cout<<j<<' '<<d<<' '<<out[j][d]<<'\n';
 }catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 2;}}
