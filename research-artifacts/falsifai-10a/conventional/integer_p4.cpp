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
I arctan(int m){I z;Z p=m;for(int k=0;k<64;k++){z=z+rat(k%2?-1:1,Z(2*k+1)*p);p*=m*m;}return I(z.l,z.h+ce(S,Z(129)*p));}
const I PI=I(16)*arctan(5)-I(4)*arctan(239);
Z absup(const I&a){return max(ab(a.l),ab(a.h));}
pair<I,I> trig(I x){Z mid=PI.l+PI.h;Z k=fl(x.l+fl(mid,2),mid);I y=x-I(k*S,k*S)*I(2)*PI;assert(absup(y)<4*S);I yy=sq(y),c(1),s=y,ct(1),st=y;for(int n=1;n<=24;n++){ct=-(ct*yy)/I((2*n-1)*(2*n));st=-(st*yy)/I((2*n)*(2*n+1));c=c+ct;s=s+st;}return {I(c.l-1,c.h+1),I(s.l-1,s.h+1)};}
I expneg(I x){I y=x/I(2048);assert(absup(y)<=S/2);I z(1),t(1);for(int k=1;k<=24;k++){t=t*y/I(k);z=z+t;}z=I(z.l-1,z.h+1);assert(z.l>0);for(int k=0;k<11;k++)z=sq(z);return z;}
struct C{I r,i;};C add(const C&a,const C&b){return {a.r+b.r,a.i+b.i};}C sub(const C&a,const C&b){return {a.r-b.r,a.i-b.i};}C mul(const C&a,const C&b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
struct BTerm{int j,m;array<int,4> e;};struct Term{int k,l,m;array<int,4> e;};
#include "profiles.inc"
using D=array<I,5>;
const vector<I> b={rat(Z("-91762684324025364521"),Z("50000000000000000000")),rat(Z("2630271982013917217"),Z("6250000000000000000")),rat(Z("-7544371695907842207"),Z("50000000000000000000")),rat(Z("1412826035912896311"),Z("25000000000000000000")),rat(Z("-1900116405707627717"),Z("100000000000000000000")),rat(Z("106820616638860551"),Z("25000000000000000000"))};
const vector<I> a={rat(Z("-683664790512221"),Z("5000000000000000")),rat(Z("210251029030421"),Z("2500000000000000")),rat(Z("-2136926142618817"),Z("50000000000000000")),rat(Z("3815733882548219"),Z("250000000000000000"))};
D poly(I x,const vector<I>&coef,I factor,I base){D d={x*base,base,I(),I(),I()};for(int k=1;k<=(int)coef.size();k++){I w=factor*I(k);auto [c,s]=trig(x*w);D td={s,c,-s,-c,s};I t=coef[k-1];for(int j=0;j<5;j++){d[j]=d[j]+t*td[j];t=t*w;}}return d;}
I mon(const D&d,const array<int,4>&e){I z(1);for(int j=0;j<4;j++)if(e[j])z=z*powi(d[j+1],e[j]);return z;}
Z fromW(W x){bool neg=x<0;UW u=neg?UW(-(x+1))+1:UW(x);uint64_t t[2]={(uint64_t)u,(uint64_t)(u>>64)};Z z;mpz_import(z.get_mpz_t(),2,-1,8,0,0,t);return neg?-z:z;}
long quant(const Z&z){Z a=fl(z,Z(1)<<(P-Q));assert(a.fits_slong_p());return a.get_si();}
const W U=W(1)<<Q;
long shift(W x){W z=x/U;if(x<0&&x%U)z--;assert(z>=LONG_MIN&&z<=LONG_MAX);return (long)z;}
vector<vector<C>> local(){int K=keys.size();vector<vector<long>> weights(K,vector<long>(M));vector<Z> mass(K),err(K);vector<long> bc(M),bs(M),c(M,1L<<Q),s(M);vector<bool> odd(K);for(int j=0;j<K;j++)odd[j]=(keys[j][1]+keys[j][3])%2;
I ell=rat(Z("17234670337576735171"),Z("20000000000000000000"));I den=I(256)*root(I(2)*PI);
for(int i=0;i<M;i++){I x=rat(i,256);D d=poly(x,b,rat(3,4),ell);I w=expneg(-sq(x)/I(2))/den*I(i?2:1);auto [cr,sr]=trig(d[0]*PI/I(32));bc[i]=quant(cr.l);bs[i]=quant(sr.l);for(auto z:{pair<I,long>(cr,bc[i]),pair<I,long>(sr,bs[i])}){Z cen=Z(z.second)<<(P-Q);assert(z.first.l>=cen&&z.first.h-cen<=2*(Z(1)<<(P-Q)));}
for(int j=0;j<K;j++){I v=w*mon(d,keys[j]);long q=quant(v.l);weights[j][i]=q;Z cen=Z(q)<<(P-Q);assert(v.l>=cen);mass[j]+=ab(cen);err[j]+=v.h-cen;}}
// |w-w*|_2<=4/U and component rounding error <=1/U, so error <= n*6/(U-4n) < 2^-40.
assert(Z(F)*6*(Z(1)<<40)<(Z(1)<<Q)-4*F);
vector<vector<C>> out(K,vector<C>(F+1));for(int n=0;n<=F;n++){for(int j=0;j<K;j++){if(n==0&&odd[j])continue;W acc=0;auto&v=odd[j]?s:c;for(int i=0;i<M;i++){W t=W(weights[j][i])*v[i];if(__builtin_add_overflow(acc,t,&acc))abort();}Z exact=fromW(acc),lo=fl(exact,Z(1)<<(2*Q-P)),hi=ce(exact,Z(1)<<(2*Q-P));Z rad=err[j]+ce(mass[j],Z(1)<<40);I z(lo-rad,hi+rad);if(odd[j])out[j][n].i=z;else out[j][n].r=z;}
for(int i=0;i<M;i++){long u=shift(W(c[i])*bc[i]-W(s[i])*bs[i]),v=shift(W(s[i])*bc[i]+W(c[i])*bs[i]);c[i]=u;s[i]=v;assert(W(c[i])<=2*U&&W(c[i])>=-2*U&&W(s[i])<=2*U&&W(s[i])>=-2*U);}}
cerr<<"local profiles "<<K<<" done\n";return out;}
vector<vector<C>> tw;vector<int> rev(N);void initfft(){for(int i=0;i<N;i++){int t=i,r=0;for(int j=0;j<14;j++){r=(r<<1)|(t&1);t>>=1;}rev[i]=r;}for(int m=2;m<=N;m*=2){vector<C> z;for(int j=0;j<m/2;j++){auto [c,s]=trig(rat(-2*j,m)*PI);z.push_back({c,s});}tw.push_back(move(z));}}
vector<C> fft(const vector<I>&x){vector<C> z(N);for(int i=0;i<N;i++)z[i].r=x[rev[i]];int m=2;for(auto &w:tw){for(int i=0;i<N;i+=m)for(int j=0;j<m/2;j++){C t=mul(z[i+j+m/2],w[j]),v=z[i+j];z[i+j]=add(v,t);z[i+j+m/2]=sub(v,t);}m*=2;}z.resize(F+1);return z;}
const long caps[5][10]={{9063841,80358034,15016989853,7499363284726,22229180,447953735,130852569557,180882162,5345670984,2383912957},{9548104,90528497,18101127142,9604943416771,26390127,577130993,181359354758,238982927,7769066642,3520827297},{10128939,103860590,22477814577,12804604766655,31985480,769605570,263298611599,326974138,11852594548,5459825359},{10842290,122040737,29030039062,17997512723427,39816935,1072863962,405949127242,467923018,19249292278,9015187405},{11746115,148155188,39560054160,27198852018584,51369948,1587161310,678604829237,711012828,33987162878,16187438828}};
const long cap0[5][4]={{107064852,252866543,2095763377,27620732030},{112581922,301077449,2769058071,40807135104},{119217973,365913799,3789074002,63301158346},{127389684,456676122,5423516048,104555207899},{137769150,590601079,8243277095,187795363316}};
int main(int argc,char**argv){int start=argc>1?atoi(argv[1]):0,end=argc>2?atoi(argv[2]):5;assert(start>=0&&end<=5&&start<end);auto L=local();initfft();vector<D> ds;for(int i=0;i<N;i++)ds.push_back(poly(rat(i<N/2?i:i-N,256),a,I(2),I(1)));cerr<<"primary grid ready\n";
for(int ri=start;ri<end;ri++){I r=rat(81+2*ri,100),v=I(1)-r,ar=I(1)+r,var=r*v/ar,scale=I(16)*root(I(1)-sq(r));vector<I> w(N);vector<array<I,7>> ms(N);vector<vector<I>> js={{},{I(1)},{I(),-I(1)/v},{-I(1)/v,I(),I(1)/sq(v)},{I(),I(3)/sq(v),I(),-I(1)/powi(v,3)}};
for(int i=0;i<N;i++){I y=ds[i][0],mu=v*y/ar;w[i]=expneg(-sq(y)/ar)/(I(512)*PI);ms[i][0]=I(1);ms[i][1]=mu;for(int k=2;k<=6;k++)ms[i][k]=mu*ms[i][k-1]+I(k-1)*var*ms[i][k-2];}
map<tuple<int,int,int>,vector<C>> cache;map<pair<int,int>,vector<array<I,4>>> hc;
auto H=[&](int p,int k)->const vector<array<I,4>>&{auto key=make_pair(p,k);if(!hc.count(key)){vector<array<I,4>> h(N);for(int i=0;i<N;i++)for(auto t:bell[k]){assert(p+t.j>0&&p+t.j<5);I z=I(t.m)*mon(ds[i],t.e);for(int j=0;j<(int)js[p+t.j].size();j++)h[i][j]=h[i][j]+z*js[p+t.j][j];}hc.emplace(key,move(h));}return hc.at(key);};
auto outer=[&](int p,int k,int l)->const vector<C>&{auto key=make_tuple(p,k,l);if(!cache.count(key)){auto&c=H(p,k);auto&d=H(p,l);vector<I> x(N);for(int i=0;i<N;i++){I z;for(int j=0;j<4;j++)for(int h=0;h<4;h++)if((c[i][j].l!=0||c[i][j].h!=0)&&(d[i][h].l!=0||d[i][h].h!=0))z=z+c[i][j]*d[i][h]*ms[i][j+h];x[i]=w[i]*z;}cache.emplace(key,fft(x));}return cache.at(key);};
int ci=0;auto row=[&](int p,int q,long cap){I total;for(auto t:expterms[q]){auto&o=outer(p,t.k,t.l);I val;for(int n=0;n<=F;n++){C pr={I(1),I()};for(int e:t.e)pr=mul(pr,L[e][n]);val=val+I(n?2:1)*mul(o[n],pr).r;}total=total+I(t.m)*val;}I z=total/scale;Z pad=ce(S,Z("10000000000000000"));z.l-=pad;z.h+=pad;bool pass=z.h*100000000<Z(cap)*S;bool adverse=z.l*Z("1000000000000")>Z(cap)*9998*S;cout<<81+2*ri<<'\t'<<p<<'\t'<<q<<'\t'<<cap<<'\t'<<z.l<<'\t'<<z.h<<'\t'<<pass<<'\t'<<adverse<<endl;cerr<<81+2*ri<<" "<<p<<" "<<q<<" "<<pass<<" "<<adverse<<endl;};
for(int p=0;p<4;p++)for(int q=1;q<=4-p;q++)row(p,q,caps[ri][ci++]);for(int p=1;p<=4;p++)row(p,0,cap0[ri][p-1]);}
}
