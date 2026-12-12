#include "kgagg.hpp"
#include "shard_export.hpp"
#include "bound_shard.hpp"
#include <iostream>
using namespace kgagg;
int main(int argc,char** argv){try{
 ck(argc>=4,"fixture args");std::string mode=argv[1];int n=std::stoi(argv[2]),m=std::stoi(argv[3]);
 ck(n>=1&&n<=1401&&n%2&&m>=0&&m<=11,"fixture size");
 auto gen=[](int i,int j,int k)->W{return W((i*71+j*37+k*19+i*j*11)%33-16)*(Q/1024);};
 Mat A(m+1,std::vector<W>(n+1)),C=A;std::vector<W> lin(n+1);
 for(int i=0;i<=m;++i)for(int j=0;j<=n;++j){A[i][j]=(i==0&&j%2==0)?0:gen(i,j,1);C[i][j]=i==0?(j==0?W(Q):0):gen(i,j,2);}
 for(int j=0;j<=n;++j)lin[j]=j%2?gen(0,j,3):0;
 // Large-N control uses sparse V so the norm guard remains valid.
 auto vv=[&](int i,int k){std::vector<W> v(n+1);for(int d=0;d<=n;++d)if(n<=31||d%127==0)v[d]=gen(i,k+d,4);return v;};
 Profile p(n,m,A);
 auto array=[](const std::vector<W>& a){std::string s="[";for(size_t i=0;i<a.size();++i){if(i)s+=',';s+='"';s+=std::to_string(a[i]);s+='"';}return s+"]";};
 auto matrix=[&](const Mat& a){std::string s="[";for(size_t i=0;i<a.size();++i){if(i)s+=',';s+=array(a[i]);}return s+"]";};
 if(mode=="profile"){auto v=kgtransport::profile_json(p,C,lin);ck(v=="{\"A\":"+matrix(A)+",\"C\":"+matrix(C)+",\"lin\":"+array(lin)+"}","profile identity");std::cout<<v;return 0;}
 if(mode=="finish"){
  Shard s(p,0,p.count);while(!s.complete()){int i=s.i(),k=s.k();s.add(i,k,vv(i,k));}
  auto a=finish(p,{&s},C,lin);for(int j=0;j<=n;++j)for(int d=1-(j&1);d<=n-j;d+=2)std::cout<<j<<' '<<d<<' '<<a[j][d]<<'\n';return 0;
 }
 ck(argc>=6,"range args");int64_t lo=std::stoll(argv[4]),hi=std::stoll(argv[5]);Shard s(p,lo,hi);
 if(mode=="pairs"){
  std::cout<<'[';bool first=true;while(!s.complete()){int i=s.i(),k=s.k();auto v=vv(i,k);if(!first)std::cout<<',';first=false;std::cout<<'['<<i<<','<<k<<','<<array(v)<<']';s.add(i,k,v);}std::cout<<']';return 0;
 }
 ck(argc==9,"digest args");ck(kgtransport::hash(kgtransport::profile_json(p,C,lin))==argv[6],"profile digest mismatch");
 kgtransport::BoundShard b(p,C,lin,lo,hi,argv[7]);
 if(mode=="shard")while(!b.complete()){int i=b.i(),k=b.k();b.add(i,k,vv(i,k));}
 else if(mode=="poison"){try{b.add(b.i(),b.k()+1,vv(b.i(),b.k()));}catch(...){};}
 else ck(mode=="partial","fixture mode");
 auto res=b.finish();ck(res.pair_sha256==argv[8],"pair digest mismatch");std::cout<<res.data;return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
