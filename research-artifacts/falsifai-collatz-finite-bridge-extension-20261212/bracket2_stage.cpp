#include <cstdint>
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <fstream>
#include <cassert>
#include <algorithm>
#include <string>
using Z=mpz_class;
// GMP 6.x private ABI used solely as a candidate generator. The exact
// verifier below does not rely on its correctness or quotient history.
struct HG {mp_size_t alloc,n;mp_ptr p[2][2];};
extern "C" {void __gmpn_hgcd_matrix_init(HG*,mp_size_t,mp_ptr);mp_size_t __gmpn_hgcd_itch(mp_size_t);mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HG*,mp_ptr);}
struct S {Z p,q,t;};
S split(unsigned a,unsigned b,unsigned base){
 if(b-a==1){Z p=2UL*a+1,q=(2UL*a+3)*base*base;return {p,q,q};}
 unsigned c=(a+b)/2;auto l=split(a,c,base),r=split(c,b,base);return {l.p*r.p,l.q*r.q,l.t*r.q+l.p*r.t};
}
Z log_floor(unsigned base,unsigned bits){assert(base==7||base==17);assert(Z(16807)>(Z(1)<<14)&&Z(17)>(Z(1)<<4));unsigned N=base==7?(5UL*(bits+8)+27)/28:(bits+15)/8;auto s=split(0,N,base);Z num=s.t;num<<=bits+1;Z den=s.q*base;return num/den;}
unsigned bl(const Z&z){return mpz_sizeinbase(z.get_mpz_t(),2);}
Z imp(mp_srcptr p,mp_size_t n){Z z;mpz_import(z.get_mpz_t(),n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,p);return z;}
int main(int argc,char**argv){unsigned J=1<<22,U=1<<24,B=2*(U+2048); if(argc==2&&std::string(argv[1])=="small"){J=1024;U=4096;B=2*(U+80);} bool replay=argc==2&&std::string(argv[1])=="verify";
 std::string mode=argc==2?argv[1]:"generate";
 if(mode=="a"||mode=="c"){unsigned b=mode=="a"?7:17;Z x=log_floor(b,B);std::ofstream f(mode+".hex.tmp");f<<x.get_str(16)<<"\n";f.close();assert(f);assert(std::rename((mode+".hex.tmp").c_str(),(mode+".hex").c_str())==0);std::cout<<mode<<" bits="<<B<<" done\n";return 0;}
 Z A,C; if(mode=="small"){A=log_floor(7,B);C=log_floor(17,B);}else {std::string a,c;std::ifstream fa("a.hex"),fc("c.hex");assert(fa>>a);assert(fc>>c);A=Z(a,16);C=Z(c,16);assert(bl(A)==B-1&&bl(C)==B-3);}
 Z L2=2*A+C,U2=L2+6,L3=3*A+2*C,U3=L3+10,P,Q,R,S;
 if(replay){std::ifstream in("witness2.hex");std::string p,q,r,s;assert(in>>p>>q>>r>>s);P=Z(p,16);Q=Z(q,16);R=Z(r,16);S=Z(s,16);}else{
 mp_size_t n=mpz_size(L3.get_mpz_t());std::vector<mp_limb_t>a(n),b(n),m(4*((n+1)/2+1)),tmp(__gmpn_hgcd_itch(n));size_t k;
 mpz_export(a.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,L3.get_mpz_t());mpz_export(b.data(),&k,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,U2.get_mpz_t());HG h;__gmpn_hgcd_matrix_init(&h,n,m.data());auto nn=__gmpn_hgcd(a.data(),b.data(),n,&h,tmp.data());assert(nn>0);P=imp(h.p[0][0],h.n);Q=imp(h.p[1][0],h.n);R=imp(h.p[0][1],h.n);S=imp(h.p[1][1],h.n);std::cerr<<"candidate denominators "<<bl(Q)<<","<<bl(S)<<"\n";
 }
 assert(P>0&&Q>0&&R>0&&S>0);if(Q>S){std::swap(P,R);std::swap(Q,S);}Z det=P*S-Q*R;assert(det==1||det==-1);assert((P*U2<Q*L3&&R*L2>S*U3)||(R*U2<S*L3&&P*L2>Q*U3));assert(Q>(Z(1)<<(U+1)));assert(3*L2>2*(Z(1)<<B));
 unsigned e=(uint64_t(40534)*J)/10000;assert(3*Q<(Z(1)<<e));
 if(!replay && U==(1<<24)){std::ofstream out("witness2.hex");out<<P.get_str(16)<<"\n"<<Q.get_str(16)<<"\n"<<R.get_str(16)<<"\n"<<S.get_str(16)<<"\n";}
 std::cout<<"J="<<J<<" U="<<U<<" B="<<B<<" Qbits="<<bl(Q)<<" Sbits="<<bl(S)<<" e="<<e<<" det="<<det<<" PASS\n";
}
