#include "primitives.inc"
using R=mpq_class;
void req(bool b){if(!b)throw runtime_error("independent oracle mismatch");}
R rr(const Z&a,const Z&b){R q(a,b);q.canonicalize();return q;}
void tight(const I&a,const R&l,const R&h){req(R(a.l)<=l&&l<R(a.l+1)&&R(a.h-1)<h&&h<=R(a.h));}
int main(int argc,char**argv){static_assert(sizeof(long)==8&&sizeof(W)==16&&sizeof(uint64_t)==8&&CHAR_BIT==8);if(argc>1){string s=argv[1];if(s=="zero-divisor") {auto a=I(1)/I(Z(-1),Z(1));cout<<a.l;}else if(s=="negative-root"){auto a=root(I(-1));cout<<a.l;}else if(s=="shift-overflow"){cout<<shift((W(LONG_MAX)+1)*U);}else if(s=="quant-overflow"){cout<<quant((Z(LONG_MAX)+1)*(Z(1)<<(P-Q)));}else if(s=="negative-denominator"){cout<<fl(1,-1);}else return 2;return 0;}
long f=0,div=0,mulc=0,sqc=0,roots=0,sh=0,im=0,qu=0,addc=0;const Z T=Z(1)<<(P-Q);
for(long a=-200;a<=200;a++)for(long b=1;b<=101;b++){Z aa=a,bb=b;R x=rr(aa,bb);req(R(fl(aa,bb))<=x&&x<R(fl(aa,bb)+1));req(R(ce(aa,bb)-1)<x&&x<=R(ce(aa,bb)));f++;}
vector<Z> grid={-2*S,-S,-S/3,-Z(17),-Z(1),Z(0),Z(1),Z(17),S/3,S,2*S};
for(size_t i=0;i<grid.size();i++)for(size_t j=i;j<grid.size();j++){
 I a(grid[i],grid[j]); Z lo=grid[i],hi=grid[j]; R x=rr(lo*lo,S),y=rr(hi*hi,S);R sl=min(x,y),su=max(x,y);if(lo<=0&&hi>=0)sl=0;tight(sq(a),sl,su);sqc++;
 if(lo>=0){I v=root(a);req(v.l>=0&&v.l*v.l<=lo*S&&(v.l+1)*(v.l+1)>lo*S&&v.h*v.h>=hi*S&&(v.h==0||(v.h-1)*(v.h-1)<hi*S));roots++;}
 for(size_t k=0;k<grid.size();k++)for(size_t l=k;l<grid.size();l++){I b(grid[k],grid[l]);I c=a+b,d=a-b;req(c.l==lo+b.l&&c.h==hi+b.h&&d.l==lo-b.h&&d.h==hi-b.l);addc+=2;vector<R> p;for(auto u:{a.l,a.h})for(auto v:{b.l,b.h})p.push_back(rr(u*v,S));tight(a*b,*min_element(p.begin(),p.end()),*max_element(p.begin(),p.end()));mulc++;if(b.l>0||b.h<0){p.clear();for(auto u:{a.l,a.h})for(auto v:{b.l,b.h})p.push_back(rr(u*S,v));tight(a/b,*min_element(p.begin(),p.end()),*max_element(p.begin(),p.end()));div++;}}
}
// Construct each test from two unsigned 64-bit limbs, using only representable signed conversions.
mt19937_64 gen(0x10a20261212ULL); vector<pair<uint64_t,uint64_t>> limbs={{0,0},{0,1},{0,UINT64_MAX},{1,0},{UINT64_MAX,UINT64_MAX},{UINT64_C(0x8000000000000000),0},{UINT64_C(0x7fffffffffffffff),UINT64_MAX}};for(int i=0;i<20000;i++)limbs.push_back({gen(),gen()});
for(auto [h,l]:limbs){UW bits=(UW(h)<<64)|UW(l);W val=(h>>63)?-W(~bits)-1:W(bits);Z expected=Z(to_string(h))* (Z(1)<<64)+Z(to_string(l));if(h>>63)expected-=Z(1)<<128;req(fromW(val)==expected);im++;}
vector<long> qs={LONG_MIN,LONG_MIN+1,-1000,-1,0,1,1000,LONG_MAX-1,LONG_MAX};for(int i=0;i<10000;i++){uint64_t x=gen();qs.push_back(x>>63?-long(~x)-1:long(x));}
for(long q:qs){for(W rem:{W(0),W(1),U/2,U-1}){W x=W(q)*U+rem;req(shift(x)==q);sh++;}for(Z rem:vector<Z>{Z(0),Z(1),Z(T/2),Z(T-1)}){req(quant(Z(q)*T+rem)==q);qu++;}}
cout<<"{\"floor_ceil_pairs\":"<<f<<",\"interval_add_sub\":"<<addc<<",\"interval_products\":"<<mulc<<",\"interval_divisions\":"<<div<<",\"interval_squares\":"<<sqc<<",\"interval_roots\":"<<roots<<",\"signed_128_import\":"<<im<<",\"signed_floor_shift\":"<<sh<<",\"signed_quant\":"<<qu<<"}\n";}
