#include <string>
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>
using Z=mpz_class; using U=unsigned long;
// Candidate generation only, GMP 6.x private half-GCD ABI. All accepted
// pairs are checked by public GMP integer arithmetic, regardless of generator.
struct HG {mp_size_t alloc,n;mp_ptr p[2][2];};
extern "C" {void __gmpn_hgcd_matrix_init(HG*,mp_size_t,mp_ptr);mp_size_t __gmpn_hgcd_itch(mp_size_t);mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HG*,mp_ptr);}
struct S {Z p,q,t;};
S split(U a,U b,U base){if(b-a==1){Z p=2*a+1,q=(2*a+3)*base*base;return {p,q,q};} U c=(a+b)/2;auto l=split(a,c,base),r=split(c,b,base);return {l.p*r.p,l.q*r.q,l.t*r.q+l.p*r.t};}
Z log_floor(U base,U bits){U N=(bits+8)/2;auto s=split(0,N,base);Z num=s.t;num<<=bits+1;return num/(s.q*base);}
U bl(const Z&z){return mpz_sizeinbase(z.get_mpz_t(),2);}
Z imp(mp_srcptr p,mp_size_t n){Z z;mpz_import(z.get_mpz_t(),n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,p);return z;}
struct Pair{Z p,q,r,s;};
Pair gen(const Z&x,const Z&y){mp_size_t n=mpz_size(x.get_mpz_t());std::vector<mp_limb_t>a(n),b(n),m(4*((n+1)/2+1)),tmp(__gmpn_hgcd_itch(n));size_t k;mpz_export(a.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,x.get_mpz_t());mpz_export(b.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,y.get_mpz_t());HG h;__gmpn_hgcd_matrix_init(&h,n,m.data());auto nn=__gmpn_hgcd(a.data(),b.data(),n,&h,tmp.data());assert(nn>0);return {imp(h.p[0][0],h.n),imp(h.p[1][0],h.n),imp(h.p[0][1],h.n),imp(h.p[1][1],h.n)};}
Z ceilshift(const Z& x,U n){Z y;mpz_cdiv_q_2exp(y.get_mpz_t(),x.get_mpz_t(),n);return y;}
int main(int argc,char**argv){constexpr U J=1UL<<20,END=1UL<<22,B=2*(END+2048); U start=argc>1?std::stoul(argv[1]):J,stop=argc>2?std::stoul(argv[2]):END;Z L2=log_floor(3,B),L3=log_floor(2,B),U2=L2+2,U3=L3+2;std::cerr<<"log enclosures ready\n";
 // Exact same physical span and entropy transfer as the pinned 81/16 bridge.
 Z w[2][4]={{0,1,0,0},{0,1,0,0}};for(U i=1;i<68;++i){Z v[2][4];for(U bit=0;bit<2;++bit)for(U run=1;run<=(bit?3:2);++run){v[1-bit][1]+=w[bit][run];if(run<(bit?3:2))v[bit][run+1]+=w[bit][run];}for(U bit=0;bit<2;++bit)for(U run=0;run<4;++run)w[bit][run]=v[bit][run];}Z C=0;for(U bit=0;bit<2;++bit)for(U run=1;run<4;++run)C+=w[bit][run];assert(C==Z("24589469950191200"));Z scale=Z(1)<<69;assert(25*16*scale*(3*U3-4*L2)+25*81*C*L2<19*16*scale*L2);assert(3*L2>2*(Z(1)<<B));assert(Z(531441)>(Z(1)<<19));
 U count=0;long minslack=1000000000;for(U j=start;j<stop;){U u=std::min(END,33*j/32),bits=2*(u+2048),shift=B-bits;Z l2=L2>>shift,l3=L3>>shift,u2=ceilshift(U2,shift),u3=ceilshift(U3,shift);auto [p,q,r,s]=gen(l3,u2);assert(p>0&&q>0&&r>0&&s>0);if(q>s){std::swap(p,r);std::swap(q,s);}Z det=p*s-q*r;assert(det==1||det==-1);assert((p*u2<q*l3&&r*l2>s*u3)||(r*u2<s*l3&&p*l2>q*u3));assert(q>(Z(1)<<(u+1)));U b=bl(q),L=(12*(u+b+2)+18)/19,N=L+1,lc=bl(Z(3)*N);long slack=25L*j-25L*lc-19L*N;assert(slack>0);minslack=std::min(minslack,slack);std::cout<<j<<","<<u<<","<<b<<","<<bl(s)<<","<<L<<","<<lc<<","<<slack<<"\n"<<std::flush;
 if(u==END){U e=40534UL*J/10000;assert(3*q<(Z(1)<<e));std::cerr<<"single bracket residual test PASS e="<<e<<"\n";}++count;j=u;}
 std::cerr<<"complete bands="<<count<<" minslack="<<minslack<<"\n";
}
