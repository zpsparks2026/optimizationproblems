// Q62 pair weights, Q80 deterministic aggregation; mathematical subroutine only.
#pragma once
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>
namespace kgagg {
using I=__int128_t; using W=int64_t; using B=boost::multiprecision::cpp_int;
using Mat=std::vector<std::vector<W>>;
constexpr I Q=I(1)<<62, R=I(1)<<80, SHIFT=I(1)<<44, OUT=I(1)<<18;
inline void ck(bool b,const char* s){if(!b)throw std::runtime_error(s);}
inline I ab(I x){return x<0?-x:x;}
inline I rn(I x,I d){I a=x/d,r=x%d;if(2*ab(r)>=d)a+=(x<0?-1:1);return a;}
inline B brn(const B& x,const B& d){B a=x/d,r=x%d;if(2*boost::multiprecision::abs(r)>=d)a+=(x<0?-1:1);return a;}
inline B ceilroot(const B& x){if(x==0)return 0;B lo=0,hi=B(1)<<((boost::multiprecision::msb(x)+2)/2);while(hi-lo>1){B mid=(lo+hi)/2;if(mid*mid>=x)hi=mid;else lo=mid;}return hi;}
inline void shape(const Mat& a,int n,int m){ck(int(a.size())==m+1,"rows");for(auto& row:a){ck(int(row.size())==n+1,"cols");for(W x:row)ck(ab(I(x))<2*Q,"coord");}}
struct Profile {
 const int n,m;const Mat A;const int64_t count;
 Profile(int n_,int m_,const Mat& a):n(n_),m(m_),A(a),count((int64_t(m_)+1)*(int64_t(m_)+2)/2){
  ck(n>=1&&n<=1401&&(n&1)&&m>=0&&m<=2100,"shape");shape(A,n,m);
  B sum=0;for(auto& row:A){B x=0;for(W v:row)x+=B(v)*v;sum+=ceilroot(x);}ck(sum*sum<17000*B(Q)*Q,"A norm");
  for(int j=0;j<=n;j+=2)ck(A[0][j]==0,"A zero-mode parity");
 }
 int64_t offset(int i)const{return int64_t(i)*(2*m+3-i)/2;}
};
class Shard {
 const Profile& p_;int64_t lo_,hi_,next_;int i_,k_;std::vector<I> a_;
 public:
 Shard(const Profile& p,int64_t lo,int64_t hi):p_(p),lo_(lo),hi_(hi),next_(lo),i_(0),k_(0),a_(size_t(p.n+1)*(p.n+1)){
  ck(0<=lo&&lo<hi&&hi<=p.count,"range");int l=0,r=p.m+1;while(r-l>1){int mid=(l+r)/2;if(p.offset(mid)<=lo)l=mid;else r=mid;}i_=l;k_=i_+int(lo-p.offset(i_));
 }
 const Profile& profile()const{return p_;}int64_t lo()const{return lo_;}int64_t hi()const{return hi_;}bool complete()const{return next_==hi_;}
 const std::vector<I>& data()const{return a_;}
 int i()const{return i_;}int k()const{return k_;}
 void add(int i,int k,const std::vector<W>& v){
  ck(next_<hi_&&i==i_&&k==k_,"pair ordinal");ck(int(v.size())==p_.n+1,"V shape");I norm=0;for(W x:v)norm+=ab(I(x));ck(100*norm<=101*Q,"V mass");
  const auto& aa=p_.A[i];const auto& bb=p_.A[k];int mult=1+(i!=k);
  for(int j=0;j<=p_.n;++j){I w=rn(I(aa[j])*bb[j],Q);if(!w)continue;for(int d=1-(j&1);d<=p_.n-j;d+=2){if(v[d])a_[size_t(j)*(p_.n+1)+d]+=mult*rn(w*v[d],SHIFT);}}
  ++next_;if(++k_>p_.m){++i_;k_=i_;}
 }
};
inline Mat finish(const Profile& p,const std::vector<const Shard*>& shards,const Mat& C,const std::vector<W>& lin){
 shape(C,p.n,p.m);ck(int(lin.size())==p.n+1,"lin shape");for(int d=0;d<=p.n;++d){ck(ab(I(lin[d]))<2*Q,"lin coord");if(!(d&1))ck(lin[d]==0,"lin parity");}
 ck(C[0][0]==Q,"C zero-mode");for(int d=1;d<=p.n;++d)ck(C[0][d]==0,"C zero-mode");
 int64_t next=0;for(auto s:shards){ck(s&& &s->profile()==&p&&s->complete()&&s->lo()==next,"shard coverage");next=s->hi();}ck(next==p.count,"incomplete coverage");
 std::vector<B> base(p.m+1);for(int i=0;i<=p.m;++i)base[i]=B(p.A[i][0])*C[i][0]*C[i][0]*C[i][0];B q=Q,q4=q*q*q*q,q5=q4*q;
 Mat out(p.n+1);I mass=0;for(int j=0;j<=p.n;++j){out[j].resize(p.n-j+1);for(int d=1-(j&1);d<=p.n-j;d+=2){I acc=0;for(auto s:shards)acc+=s->data()[size_t(j)*(p.n+1)+d];B val=rn(acc,OUT);
  if(j==0){B t=0;for(int i=0;i<=p.m;++i)t+=base[i]*C[i][d];B l=lin[d];val+=brn(4*(-2*t*l+l*l*q4),q5);}
  ck(val>=std::numeric_limits<W>::min()&&val<=std::numeric_limits<W>::max(),"output width");W z=val.convert_to<W>();mass+=ab(I(z));ck(2*mass<=3*Q,"output mass");out[j][d]=z;
 }}return out;
}
} // namespace kgagg
