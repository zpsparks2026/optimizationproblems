// Diagnostic against the exact pinned conventional producer, not a P4 replay.
#define main original_producer_main
#include "integer_p4.cpp"
#undef main
#include <iostream>
using R=mpq_class;
R frac(Z n,Z d=1){R r(n,d);r.canonicalize();return r;}
R low(const I&x){return frac(x.l,S);} R high(const I&x){return frac(x.h,S);}
void cover(const I&x,const R&lo,const R&hi){assert(low(x)<=lo && hi<=high(x));}
Z factz(int n){Z v=1;for(int k=2;k<=n;++k)v*=k;return v;}
R powr(R x,int n){R v=1;while(n){if(n&1)v*=x;n>>=1;if(n)x*=x;}return v;}
R absr(const R& x){return x>=0?x:-x;}
pair<R,R> atan_ref(int d){R s=0;for(int n=0;n<100;++n)s+=frac(n%2?-1:1,Z(2*n+1)*powr(R(d),2*n+1).get_num());R t=frac(1,Z(201)*powr(R(d),201).get_num());return {s,s+t};}
// Use degree 70 Taylor polynomials and the universal real trig derivative bound.
pair<R,R> trig_ref(R x,bool cos){R s=0;for(int k=0;k<=70;++k){if((k%2==0)!=cos)continue;R t=powr(x,k)/R(factz(k));if((k/2)%2)t=-t;s+=t;}R e=powr(absr(x),71)/R(factz(71));return {s-e,s+e};}
pair<R,R> exp_ref(R x){R a=absr(x),t=1,b=1;int K=256;assert(a<R(K+2)/2);for(int n=1;n<=K;++n){t=t*a/n;b+=t;}R next=t*a/(K+1);R e=2*next;if(x<0)return {1/(b+e),1/b};return {b,b+e};}
int main(int argc,char**argv){
 if(argc>1){string s=argv[1];if(s=="division") {auto x=I(1)/I(-S,S);cout<<x.l;} else if(s=="root") {auto x=root(I(-1));cout<<x.l;} else if(s=="wide_trig") {auto x=trig(I(-10*S,10*S));cout<<x.first.l;} else if(s=="exp_range") {auto x=expneg(I(2048));cout<<x.l;} else if(s=="quant_overflow") {cout<<quant(Z(1)<<100);} else if(s=="shift_overflow") {cout<<shift(W(1)<<126);} else return 2;return 0;}
 size_t round=0,primitive=0,transcendental=0,phase=0,fftcount=0,word=0;
 for(int n=-200;n<=200;++n)for(int d=1;d<=31;++d){Z f=fl(Z(n),Z(d)),c=ce(Z(n),Z(d));assert(f*d<=n&&n<(f+1)*d);assert((c-1)*d<n&&n<=c*d);++round;}
 for(int k=-25;k<=25;k++)for(int v=-3;v<=3;v++){Z z=Z(k)*(Z(1)<<(P-Q))+v;Z q=quant(z);assert(q*(Z(1)<<(P-Q))<=z&&z<(q+1)*(Z(1)<<(P-Q)));W u=W(k)*U+v;Z qq=shift(u),uz=fromW(u);assert(qq*(Z(1)<<Q)<=uz&&uz<(qq+1)*(Z(1)<<Q));round+=2;}
 for(int a=-5;a<=5;++a)for(int b=a;b<=5;++b)for(int c=-5;c<=5;++c)for(int d=c;d<=5;++d){I x(rat(a,7).l,rat(b,7).h),y(rat(c,11).l,rat(d,11).h);R al=low(x),ah=high(x),bl=low(y),bh=high(y);cover(x+y,al+bl,ah+bh);cover(x-y,al-bh,ah-bl);vector<R> z={al*bl,al*bh,ah*bl,ah*bh};cover(x*y,*min_element(z.begin(),z.end()),*max_element(z.begin(),z.end()));R sl=al*al,sh=ah*ah;cover(sq(x),al<=0&&ah>=0?R(0):min(sl,sh),max(sl,sh));primitive+=4;
 if(bl>0||bh<0){vector<R> v={al/bl,al/bh,ah/bl,ah/bh};cover(x/y,*min_element(v.begin(),v.end()),*max_element(v.begin(),v.end()));++primitive;}}
 for(int a=0;a<=100;++a){I x=rat(a,17),y=root(x);assert(low(y)>=0&&low(y)*low(y)<=low(x)&&high(y)*high(y)>=high(x));++primitive;}
 auto [a5,b5]=atan_ref(5);auto [a239,b239]=atan_ref(239);cover(PI,16*a5-4*b239,16*b5-4*a239);++transcendental;
 for(int n=-24;n<=24;++n){R x=frac(n,8);auto [cl,ch]=trig_ref(x,true);auto [sl,sh]=trig_ref(x,false);for(int k: {-17,0,23}){auto [c,s]=trig(rat(n,8)+I(2*k)*PI);cover(c,cl,ch);cover(s,sl,sh);transcendental+=2;}}
 for(int n: {-100,-64,-32,-10,-2,-1,0,1,2,10,32,64,100}){auto [l,h]=exp_ref(R(n));cover(expneg(I(n)),l,h);++transcendental;}
 // Exact integer conversion of the signed 128-bit extremal values, no negation overflow.
 W maxw=(W(1)<<126)-1;maxw+=W(1)<<126;W minw=-maxw-1;
 assert(fromW(maxw)==(Z(1)<<127)-1);assert(fromW(minw)==-(Z(1)<<127));W tmp;assert(__builtin_add_overflow(maxw,W(1),&tmp));assert(__builtin_add_overflow(minw,W(-1),&tmp));word+=4;
 // Exhaustively check the scalar induction step at all n of the actual phase budget.
 Z UZ=Z(1)<<Q;for(int n=0;n<F;++n){R en=frac(6*n,UZ-4*n),en1=frac(6*(n+1),UZ-4*(n+1));assert((1+frac(4,UZ))*en+frac(6,UZ)<=en1);++phase;}assert(frac(6*F,UZ-4*F)<frac(1,Z(1)<<40));++phase;
 // Compare actual signed floor-shift recurrence, including mixed signs, to exact rational unit-circle powers.
 for(int sr:{-1,1})for(int si:{-1,1}){R br=frac(3*sr,5),bi=frac(4*si,5);long bc=quant(rat(3*sr,5).l),bs=quant(rat(4*si,5).l);R cr=1,ci=0;long c=1L<<Q,s=0;
 for(int n=0;n<=F;++n){R er=frac(c,UZ)-cr,ei=frac(s,UZ)-ci,e=frac(6*n,UZ-4*n);assert(er*er+ei*ei<=e*e);++phase;if(n==F)break;long u=shift(W(c)*bc-W(s)*bs),v=shift(W(s)*bc+W(c)*bs);c=u;s=v;R tr=cr*br-ci*bi,ti=cr*bi+ci*br;cr=tr;ci=ti;}}
 // Exercise actual production FFT (full 16,384 points, all retained output modes) on synthetic exact quarter-period impulses.
 initfft();vector<I> x(N);x[0]=I(2);x[N/4]=I(-3);x[N/2]=I(5);x[3*N/4]=I(-7);auto o=fft(x);assert(o.size()==F+1);
 for(int k=0;k<=F;++k){int re=0,im=0;switch(k%4){case 0:re=-3;break;case 1:re=-3;im=-4;break;case 2:re=17;break;case 3:re=-3;im=4;break;}cover(o[k].r,R(re),R(re));cover(o[k].i,R(im),R(im));++fftcount;}
 cout<<"{\"rounding_checks\":"<<round<<",\"interval_checks\":"<<primitive<<",\"transcendental_checks\":"<<transcendental<<",\"phase_checks\":"<<phase<<",\"signed_word_checks\":"<<word<<",\"synthetic_fft_modes\":"<<fftcount<<",\"production_pair_replay\":false,\"production_energy_replay\":false,\"native_receipt\":false}\n";
}
