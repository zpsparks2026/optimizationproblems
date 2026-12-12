#pragma once
// Include after the pinned kgagg.hpp; hashes must be supplied by a source-bound executor.
#include <string>
namespace kgtransport {
inline bool digest(const std::string& s){return s.size()==64&&s.find_first_not_of("0123456789abcdef")==std::string::npos;}
inline std::string dec(kgagg::I x){
  using U=__uint128_t; bool neg=x<0; U a=neg?U(-(x+1))+1:U(x);
  std::string s;do{s.push_back(char('0'+a%10));a/=10;}while(a);if(neg)s.push_back('-');
  return std::string(s.rbegin(),s.rend());
}
inline std::string export_shard(const kgagg::Shard& s,const std::string& profile,const std::string& producer,const std::string& pairs){
  using namespace kgagg;
  ck(s.complete(),"incomplete export");ck(digest(profile)&&digest(producer)&&digest(pairs),"digest format");
  const auto& p=s.profile();const auto& a=s.data();
  ck(a.size()==size_t(p.n+1)*(p.n+1),"export shape");
  std::string out="{\"schema\":\"kgagg-q80-v1\",\"lo\":"+std::to_string(s.lo())+",\"hi\":"+std::to_string(s.hi())+",\"profile_sha256\":\""+profile+"\",\"producer_sha256\":\""+producer+"\",\"pair_input_sha256\":\""+pairs+"\",\"acc\":[";
  bool first=true;size_t slots=0;I bound=I(s.hi()-s.lo())*(I(1)<<84);
  for(int j=0;j<=p.n;++j)for(int d=1-(j&1);d<=p.n-j;d+=2){
    I v=a[size_t(j)*(p.n+1)+d];ck(v>=-bound&&v<=bound,"export width");
    if(!first)out+=',';
    first=false;out+='"';out+=dec(v);out+='"';++slots;
  }
  ck(slots==size_t(p.n+1)*(p.n+3)/4,"export slots");out+="]}";return out;
}
} // namespace kgtransport
