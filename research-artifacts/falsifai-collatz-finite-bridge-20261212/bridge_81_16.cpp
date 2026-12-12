// Exact finite Farey bridge, local independent reviewer (no native receipt).
// g++ -O3 -std=c++17 bridge.cpp -lgmpxx -lgmp -o bridge && ./bridge
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cstdint>
#include <cassert>
#include <algorithm>
using Z=mpz_class; using U=uint64_t; using I=int64_t;
constexpr unsigned J=1<<20, B=2*J+256;
struct S {Z p,q,t;};
S split(unsigned a,unsigned b,unsigned base){
 if(b-a==1){Z p=2UL*a+1,q=(2UL*a+3)*base*base;return {p,q,q};}
 unsigned c=(a+b)/2; auto l=split(a,c,base),r=split(c,b,base);
 return {l.p*r.p,l.q*r.q,l.t*r.q+l.p*r.t};
}
// For base>=2, omitted positive tail of 2*atanh(1/base) <2^(1-2N).
// Taking N=(B+8)/2 gives tail < 1 scaled unit; one unit for floor.
Z log_floor(unsigned base,unsigned bits){unsigned N=(bits+8)/2;auto s=split(0,N,base); Z num=s.t;num<<=bits+1; Z den=s.q*base;return num/den;}
unsigned bl(const Z& z){return mpz_sizeinbase(z.get_mpz_t(),2);}
struct M {I a=1,b=0,c=0,d=1;};
Z lin(I a,const Z& x,I b,const Z& y){return Z((long)a)*x+Z((long)b)*y;}
int main(){
 Z L2=log_floor(3,B);std::cerr<<"ln2 enclosure generated\n";
 Z L3=log_floor(2,B);std::cerr<<"ln3 enclosure generated\n";
 Z U2=L2+2,U3=L3+2;
 // Exact parity count: 68 symbols, zero-run <=2 and one-run <=3.
 Z w[2][4]={{0,1,0,0},{0,1,0,0}};
 for(unsigned i=1;i<68;++i){Z v[2][4];for(unsigned bit=0;bit<2;++bit)for(unsigned run=1;run<=(bit?3:2);++run){v[1-bit][1]+=w[bit][run];if(run<(bit?3:2))v[bit][run+1]+=w[bit][run];}for(unsigned bit=0;bit<2;++bit)for(unsigned run=0;run<4;++run)w[bit][run]=v[bit][run];}
 Z C=0;for(unsigned bit=0;bit<2;++bit)for(unsigned run=1;run<4;++run)C+=w[bit][run];
 assert(C==Z("24589469950191200"));
 Z scale=Z(1)<<69;
 assert(25*16*scale*(3*U3-4*L2)+25*81*C*L2<19*16*scale*L2);
 assert(3*L2>2*(Z(1)<<B));
 assert(Z(531441)>(Z(1)<<19)); // 3^12 > 2^19
 std::cerr<<"parity count and span transfer verified C="<<C<<"\n";
 // gamma is strictly between L3/U2 and U3/L2.
 Z x=L3,y=U2,hp=0,h=1,qp=1,q=0;
 std::vector<std::pair<unsigned,unsigned>> bands;
 for(unsigned j=32768;j<J;){unsigned u=std::min(J,33*j/32);bands.push_back({j,u});j=u;}
 unsigned bi=0; bool have=false; Z P,Q; unsigned count=0,batches=0,fallback=0;
 auto consume=[&](U a){Z H=Z((unsigned long)a)*h+hp, QQ=Z((unsigned long)a)*q+qp;hp=std::move(h);h=std::move(H);qp=std::move(q);q=std::move(QQ);++count;
  if(bi>=bands.size())return;
  auto [j,u]=bands[bi];
  if(have){
   assert(q>Q); Z det=h*Q-P*q;assert(det==1||det==-1);
   // Cross products verify opposite sides of the entire outward enclosure.
   bool a_low=P*U2<Q*L3, a_high=P*L2>Q*U3;
   bool b_low=h*U2<q*L3, b_high=h*L2>q*U3;
   assert((a_low&&b_high)||(a_high&&b_low));
   assert(Q>(Z(1)<<(u+1)));
   unsigned L=(12*(u+bl(Q)+2)+18)/19, N=L+1;
   unsigned logceil=bl(Z(3)*N); // strict upper bound for log2
   long slack=25L*j-25L*logceil-19L*N;
   assert(slack>0);
   std::cout<<j<<","<<u<<","<<bl(Q)<<","<<bl(q)<<","<<L<<","<<logceil<<","<<slack<<","<<count<<"\n"<<std::flush;
   ++bi;have=false;
  }
  if(bi<bands.size()&&!have&&q>(Z(1)<<(bands[bi].second+1))){P=h;Q=q;have=true;}
 };
 // Exact acceptance of batched Euclid: if all candidate quotients positive and final 0<=s<r,
 // reverse recurrence proves all quotient divisions correct. Otherwise take one exact step.
 while(bi<bands.size()){
  assert(y>0&&x>=y); unsigned shift=bl(x)>62?bl(x)-62:0;
  Z xx=x>>shift, yy=y>>shift; U X=xx.get_ui(),Y=yy.get_ui();
  std::vector<U> as; M m;
  if(Y>0){while(Y>0 && as.size()<24){U a=X/Y;if(a==0||a>1000000000)break;
    __int128 c=(__int128)m.a-(__int128)a*m.c,d=(__int128)m.b-(__int128)a*m.d;
    if(c>1000000000||c< -1000000000||d>1000000000||d< -1000000000)break;
    m={m.c,m.d,(I)c,(I)d};as.push_back(a);U r=X%Y;X=Y;Y=r;}}
  bool ok=false; Z r,s;
  if(!as.empty()){r=lin(m.a,x,m.b,y);s=lin(m.c,x,m.d,y);ok=(r>0&&s>=0&&s<r);}
  if(!ok){Z a=x/y;assert(mpz_fits_ulong_p(a.get_mpz_t()));U aa=a.get_ui();assert(aa>0);r=y;s=x-a*y;as={aa};++fallback;}else ++batches;
  // Update convergent matrix in bulk unless it could cross a threshold.
  // Replaying each small quotient is inexpensive relative to big divisions, but use matrix
  // for batches safely below the next threshold to avoid repeated huge products.
  if(ok&&!have){I a=1,b=0,c=0,d=1;for(U t:as){I A=c,Bb=d,C=a+(I)t*c,D=b+(I)t*d;a=A;b=Bb;c=C;d=D;}
   Z newq=lin(c,qp,d,q);
   if(newq<=(Z(1)<<(bands[bi].second+1))){Z nh=lin(c,hp,d,h),nhp=lin(a,hp,b,h),nqp=lin(a,qp,b,q);h=std::move(nh);hp=std::move(nhp);q=std::move(newq);qp=std::move(nqp);count+=as.size();}
   else for(U aa:as){consume(aa);if(bi==bands.size())break;}
  }else for(U aa:as){consume(aa);if(bi==bands.size())break;}
  x=std::move(r);y=std::move(s);
 }
 std::cerr<<"complete bands="<<bi<<" quotients="<<count<<" batches="<<batches<<" fallback="<<fallback<<"\n";
}
