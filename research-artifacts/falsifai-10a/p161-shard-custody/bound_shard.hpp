#pragma once
// Locally qualified adapter: binds the exact pair records consumed by kgagg::Shard.
// The external executor still verifies the producer executable and input provenance.
#include <openssl/evp.h>
#include <memory>
#include <string>
namespace kgtransport {
class Sha256 {
  std::unique_ptr<EVP_MD_CTX,decltype(&EVP_MD_CTX_free)> ctx_{EVP_MD_CTX_new(),EVP_MD_CTX_free};
  bool done_=false;
 public:
  Sha256(){kgagg::ck(ctx_&&EVP_DigestInit_ex(ctx_.get(),EVP_sha256(),nullptr)==1,"sha init");}
  void add(const std::string& s){kgagg::ck(!done_&&EVP_DigestUpdate(ctx_.get(),s.data(),s.size())==1,"sha update");}
  std::string finish(){unsigned char b[32];unsigned int n=0;kgagg::ck(!done_&&EVP_DigestFinal_ex(ctx_.get(),b,&n)==1&&n==32,"sha finish");done_=true;std::string s;const char* hex="0123456789abcdef";for(auto x:b){s+=hex[x>>4];s+=hex[x&15];}return s;}
};
inline std::string hash(const std::string& s){Sha256 h;h.add(s);return h.finish();}
inline std::string json_array(const std::vector<kgagg::W>& a){std::string s="[";for(size_t i=0;i<a.size();++i){if(i)s+=',';s+='"';s+=std::to_string(a[i]);s+='"';}return s+"]";}
inline std::string json_matrix(const kgagg::Mat& a){std::string s="[";for(size_t i=0;i<a.size();++i){if(i)s+=',';s+=json_array(a[i]);}return s+"]";}
inline std::string profile_json(const kgagg::Profile& p,const kgagg::Mat& C,const std::vector<kgagg::W>& lin){
  using namespace kgagg;shape(C,p.n,p.m);ck(int(lin.size())==p.n+1,"lin shape");
  ck(C[0][0]==Q,"C zero-mode");for(int d=0;d<=p.n;++d){ck(ab(I(lin[d]))<2*Q,"lin width");if(!(d&1))ck(lin[d]==0,"lin parity");if(d)ck(C[0][d]==0,"C zero-mode");}
  return "{\"A\":"+json_matrix(p.A)+",\"C\":"+json_matrix(C)+",\"lin\":"+json_array(lin)+"}";
}
struct BoundResult {std::string data,pair_sha256;};
class BoundShard {
  kgagg::Shard s_;Sha256 h_;const std::string profile_,producer_;bool first_=true,poison_=false,done_=false;
 public:
  BoundShard(const kgagg::Profile& p,const kgagg::Mat& C,const std::vector<kgagg::W>& lin,int64_t lo,int64_t hi,const std::string& producer):s_(p,lo,hi),profile_(hash(profile_json(p,C,lin))),producer_(producer){kgagg::ck(digest(producer_),"producer identity format");h_.add("[");}
  int i()const{return s_.i();}int k()const{return s_.k();}bool complete()const{return s_.complete()&&!poison_;}
  void add(int i,int k,const std::vector<kgagg::W>& v){
    kgagg::ck(!poison_&&!done_,"closed bound shard");
    try{s_.add(i,k,v);h_.add((first_?std::string():",")+"["+std::to_string(i)+","+std::to_string(k)+","+json_array(v)+"]");first_=false;}catch(...){poison_=true;throw;}
  }
  BoundResult finish(){
    kgagg::ck(complete()&&!done_,"incomplete bound shard");done_=true;
    h_.add("]");auto p=h_.finish();return {export_shard(s_,profile_,producer_,p),p};
  }
};
} // namespace kgtransport
