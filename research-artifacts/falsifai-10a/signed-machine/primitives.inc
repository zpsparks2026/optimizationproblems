// Host-independent integer outward arithmetic for inherited P4 direct grid.
// GMP exact integer endpoints; checked 128-bit local dots. No floating point.
#include <gmpxx.h>
#include <bits/stdc++.h>
using namespace std;using Z=mpz_class;using W=__int128_t;using UW=__uint128_t;
const int P=80,Q=56,N=16384,F=2037,M=3585;const Z S=Z(1)<<P;
Z fl(const Z&a,const Z&b){assert(b>0);Z z;mpz_fdiv_q(z.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return z;}
Z ce(const Z&a,const Z&b){return -fl(-a,b);}
Z ab(const Z&a){return a<0?-a:a;}
struct I{Z l,h; I():l(0),h(0){} I(long a):l(Z(a)*S),h(l){} I(Z a,Z b):l(move(a)),h(move(b)){assert(l<=h);} };
I rat(Z a,Z b=1){return I(fl(a*S,b),ce(a*S,b));}
I operator+(const I&a,const I&b){return I(a.l+b.l,a.h+b.h);} I operator-(const I&a){return I(-a.h,-a.l);}I operator-(const I&a,const I&b){return a+-b;}
I operator*(const I&a,const I&b){Z t[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return I(fl(*min_element(t,t+4),S),ce(*max_element(t,t+4),S));}
I operator/(const I&a,const I&b){assert(b.l>0||b.h<0);if(b.h<0)return (-a)/(-b);Z l[]={fl(a.l*S,b.l),fl(a.l*S,b.h),fl(a.h*S,b.l),fl(a.h*S,b.h)};Z h[]={ce(a.l*S,b.l),ce(a.l*S,b.h),ce(a.h*S,b.l),ce(a.h*S,b.h)};return I(*min_element(l,l+4),*max_element(h,h+4));}
I powi(I a,int n){I b(1);for(;n;n>>=1){if(n&1)b=b*a;if(n>1)a=a*a;}return b;}
I sq(const I&a){Z x=a.l*a.l,y=a.h*a.h;Z lo=(a.l<=0&&a.h>=0)?Z(0):min(x,y);return I(fl(lo,S),ce(max(x,y),S));}
I root(const I&a){assert(a.l>=0);Z lo,hi,t=a.l*S;mpz_sqrt(lo.get_mpz_t(),t.get_mpz_t());t=a.h*S;mpz_sqrt(hi.get_mpz_t(),t.get_mpz_t());if(hi*hi<t)++hi;return I(lo,hi);}
Z fromW(W x){bool neg=x<0;UW u=neg?UW(-(x+1))+1:UW(x);uint64_t t[2]={(uint64_t)u,(uint64_t)(u>>64)};Z z;mpz_import(z.get_mpz_t(),2,-1,8,0,0,t);return neg?-z:z;}
long quant(const Z&z){Z a=fl(z,Z(1)<<(P-Q));assert(a.fits_slong_p());return a.get_si();}
const W U=W(1)<<Q;
long shift(W x){W z=x/U;if(x<0&&x%U)z--;assert(z>=LONG_MIN&&z<=LONG_MAX);return (long)z;}
