// Generate and verify an exact adjacent rational bracket from independently generated atanh floors.
#include <gmpxx.h>
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <utility>
using Z=mpz_class;using I=unsigned long;
struct HG{mp_size_t alloc,n;mp_ptr p[2][2];};
extern "C" {void __gmpn_hgcd_matrix_init(HG*,mp_size_t,mp_ptr);mp_size_t __gmpn_hgcd_itch(mp_size_t);mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HG*,mp_ptr);}
I bits(const Z&z){assert(z>0);return mpz_sizeinbase(z.get_mpz_t(),2);}
Z imp(mp_srcptr p,mp_size_t n){Z z;mpz_import(z.get_mpz_t(),n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,p);return z;}
int main(int argc,char**argv){assert(argc==4);I J=std::stoul(argv[1]),U=std::stoul(argv[2]),B=2*(U+2048);assert(J<U);std::string mode=argv[3],a,c;std::ifstream fa("a.hex"),fc("c.hex");assert(fa>>a&&fc>>c);Z A(a,16),C(c,16);assert(bits(A)==B-1&&bits(C)==B-3);Z L2=2*A+C,U2=L2+6,L3=3*A+2*C,U3=L3+10,P,Q,R,S;
 if(mode=="verify"){std::ifstream in("witness.hex");std::string p,q,r,s;assert(in>>p>>q>>r>>s);P=Z(p,16);Q=Z(q,16);R=Z(r,16);S=Z(s,16);}else{assert(mode=="generate");mp_size_t n=mpz_size(L3.get_mpz_t());std::vector<mp_limb_t>a(n),b(n),m(4*((n+1)/2+1)),tmp(__gmpn_hgcd_itch(n));size_t k;mpz_export(a.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,L3.get_mpz_t());mpz_export(b.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,U2.get_mpz_t());HG h;__gmpn_hgcd_matrix_init(&h,n,m.data());assert(__gmpn_hgcd(a.data(),b.data(),n,&h,tmp.data())>0);P=imp(h.p[0][0],h.n);Q=imp(h.p[1][0],h.n);R=imp(h.p[0][1],h.n);S=imp(h.p[1][1],h.n);}
 assert(P>0&&Q>0&&R>0&&S>0);if(Q>S){std::swap(P,R);std::swap(Q,S);}Z det=P*S-Q*R;assert(det==1||det==-1);assert((P*U2<Q*L3&&R*L2>S*U3)||(R*U2<S*L3&&P*L2>Q*U3));assert(Q>(Z(1)<<(U+1)));assert(3*L2>2*(Z(1)<<B));I e=40534UL*J/10000;assert(3*Q<(Z(1)<<e));
 if(mode=="generate"){std::ofstream f("witness.hex.tmp");f<<P.get_str(16)<<"\n"<<Q.get_str(16)<<"\n"<<R.get_str(16)<<"\n"<<S.get_str(16)<<"\n";f.close();assert(f);assert(std::rename("witness.hex.tmp","witness.hex")==0);}std::cout<<"J="<<J<<" U="<<U<<" B="<<B<<" Qbits="<<bits(Q)<<" Sbits="<<bits(S)<<" e="<<e<<" det="<<det<<" PASS\n";
}
