// Conditional fixed-point pair evaluator. No production dispatch or native receipt.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
using I=__int128_t; using U=__uint128_t; using W=int64_t;
static_assert(sizeof(unsigned long)>=8,"GMP unsigned long must hold uint64");
constexpr W Q=W(1)<<62; constexpr int N=1401;
void ck(bool x,const char*m){if(!x)throw std::runtime_error(m);}
U mag(I a){return a<0?U(-(a+1))+1:U(a);}
I roundpow(I a,int s){if(!s)return a;U x=mag(a),h=U(1)<<(s-1);U y=(x>>s)+((x&((U(1)<<s)-1))>=h);return a<0?-I(y):I(y);}
void rowguard(const std::vector<W>&a){U D=U(Q)+44,lim=D*D,s=0;for(W x:a){U y=mag(x);ck(y<=D,"row entry");U v=y*y;ck(v<=lim-s,"row norm");s+=v;}}
std::vector<W> pair_eval(const std::vector<W>&a,const std::vector<W>&c,int b){
 ck(a.size()==c.size()&&!a.empty()&&a.size()<=N+1,"shape");ck(b==40||b==44||b==124,"scale");rowguard(a);rowguard(c);const size_t n=a.size();
 // Balanced digit radix; S<2^(b+1) implies S^4<2^(4b+4)<radix/2.
 const size_t B=(4*b+6+7)/8; const mp_bitcnt_t bits=8*B*n;
 std::vector<unsigned char> bytes(B*n); int borrow=0;U S=0,cap=U(1)<<(b+1);
 for(size_t i=0;i<n;++i){I x=roundpow(I(a[i])*I(c[i]),124-b);U m=mag(x);ck(m<cap-S,"product mass");S+=m;
  I v=x-borrow;borrow=v<0;U u=U(v);for(size_t k=0;k<B;++k)bytes[B*i+k]=k<16?static_cast<unsigned char>(u>>(8*k)):static_cast<unsigned char>(borrow?255:0);
 }
 mpz_class z,t;mpz_import(z.get_mpz_t(),bytes.size(),-1,1,0,0,bytes.data());mpz_mul(t.get_mpz_t(),z.get_mpz_t(),z.get_mpz_t());mpz_fdiv_r_2exp(t.get_mpz_t(),t.get_mpz_t(),bits);mpz_mul(z.get_mpz_t(),t.get_mpz_t(),t.get_mpz_t());mpz_fdiv_r_2exp(z.get_mpz_t(),z.get_mpz_t(),bits);
 std::fill(bytes.begin(),bytes.end(),0);size_t outn=0;mpz_export(bytes.data(),&outn,-1,1,0,0,z.get_mpz_t());ck(outn<=bytes.size(),"radix output width");
 std::vector<W> out(n);int carry=0;mpz_class digit,half=mpz_class(1)<<(4*b-63),rad=mpz_class(1)<<(8*B),mid=rad/2;
 for(size_t i=0;i<n;++i){mpz_import(digit.get_mpz_t(),B,-1,1,0,0,bytes.data()+B*i);digit+=carry;carry=digit>=mid;if(carry)digit-=rad;ck(digit>-mid&&digit<mid,"centered digit range");bool neg=digit<0;if(neg)digit=-digit;digit+=half;mpz_fdiv_q_2exp(digit.get_mpz_t(),digit.get_mpz_t(),4*b-62);ck(digit<=std::numeric_limits<W>::max(),"output narrowing");out[i]=neg?-W(digit.get_ui()):W(digit.get_ui());}
 return out;
}
std::vector<W> oracle(const std::vector<W>&a,const std::vector<W>&c,int b){size_t n=a.size();std::vector<mpz_class> v(n),s(n),t(n);for(size_t i=0;i<n;++i){I x=roundpow(I(a[i])*I(c[i]),124-b);U y=mag(x);uint64_t w[2]={uint64_t(y),uint64_t(y>>64)};mpz_import(v[i].get_mpz_t(),2,-1,8,0,0,w);if(x<0)v[i]=-v[i];}for(size_t i=0;i<n;++i)for(size_t j=0;i+j<n;++j)s[i+j]+=v[i]*v[j];for(size_t i=0;i<n;++i)for(size_t j=0;i+j<n;++j)t[i+j]+=s[i]*s[j];std::vector<W> o(n);mpz_class h=mpz_class(1)<<(4*b-63);for(size_t i=0;i<n;++i){bool neg=t[i]<0;if(neg)t[i]=-t[i];t[i]+=h;mpz_fdiv_q_2exp(t[i].get_mpz_t(),t[i].get_mpz_t(),4*b-62);ck(t[i]<=std::numeric_limits<W>::max(),"oracle width");o[i]=neg?-W(t[i].get_ui()):W(t[i].get_ui());}return o;}
std::vector<W> sample(std::mt19937_64&r,size_t n,int type){std::vector<W>a(n); if(type==0){a[r()%n]=((r()&1)?Q:-Q);return a;}W den=1;while(U(den)*den<n)++den;W lim=Q/den;for(size_t i=0;i<n;++i){if(type==2&&r()%5)continue;U v=U(r())*U(lim);W z=W(v>>64);a[i]=(r()&1)?z:-z;}return a;}

#ifndef PAIR_LIBRARY
int main(){try{std::mt19937_64 r(0x1610630);long long oraclecells=0,fullcells=0;int cases=0;for(int n:{1,2,3,5,17,32,63,97})for(int s=0;s<15;++s){auto a=sample(r,n,s%3),c=sample(r,n,(s+1)%3);for(int b:{40,44,124}){auto v=pair_eval(a,c,b);ck(v==oracle(a,c,b),"oracle mismatch");oraclecells+=n;++cases;}}std::vector<std::pair<std::vector<W>,std::vector<W>>> test;for(int i=0;i<100;++i)test.emplace_back(sample(r,N+1,1+i%2),sample(r,N+1,1+(i/2)%2));std::vector<std::vector<W>> ref;long long us124=0,us40=0,us44=0;U mx40=0,mx44=0;for(auto& [a,c]:test){auto t0=std::chrono::steady_clock::now();ref.push_back(pair_eval(a,c,124));us124+=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-t0).count();}for(int b:{40,44})for(size_t k=0;k<test.size();++k){auto t0=std::chrono::steady_clock::now();auto v=pair_eval(test[k].first,test[k].second,b);auto us=std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now()-t0).count();(b==40?us40:us44)+=us;U e=0;for(size_t j=0;j<v.size();++j)e+=mag(I(v[j])-ref[k][j]);ck(e<(b==40?U(12000000000ULL):U(800000000ULL)),"full comparison l1 bound");U&mx=b==40?mx40:mx44;mx=std::max(mx,e);fullcells+=v.size();}
 int rejected=0;auto bad=[&](auto a,auto c,int b){try{pair_eval(a,c,b);}catch(const std::exception&){++rejected;return;}throw std::runtime_error("bad accepted");};bad(std::vector<W>{Q,Q},std::vector<W>{Q,Q},40);bad(std::vector<W>{Q},std::vector<W>{Q,0},40);bad(std::vector<W>{Q},std::vector<W>{Q},39);bad(std::vector<W>{std::numeric_limits<W>::min()},std::vector<W>{Q},40);bad(std::vector<W>{},std::vector<W>{},40);
 std::cout<<"{\"oracle_cases\":"<<cases<<",\"oracle_cells\":"<<oraclecells<<",\"matched_dense_sparse_inputs\":"<<test.size()<<",\"full_comparison_cells\":"<<fullcells<<",\"microseconds_124\":"<<us124<<",\"microseconds_40\":"<<us40<<",\"microseconds_44\":"<<us44<<",\"max_observed_l1_Q62_40\":"<<uint64_t(mx40)<<",\"max_observed_l1_Q62_44\":"<<uint64_t(mx44)<<",\"negative_controls\":"<<rejected<<"}\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}

#endif
