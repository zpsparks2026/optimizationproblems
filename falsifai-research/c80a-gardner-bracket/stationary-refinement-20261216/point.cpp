// Adapted from pinned 4ec27cc5a85e574ee0efa92895b52633cc9c0590 point.cpp.
#include <cstdio>
#include <cstdlib>
#include <array>
#include <utility>
#include <cstring>
extern "C" {
struct M{long p;int s;long e;unsigned long *d;};
void mpfr_init2(M*,long); void mpfr_clear(M*);
int mpfr_set(M*,const M*,int); int mpfr_set_si(M*,long,int); int mpfr_set_str(M*,const char*,int,int);
int mpfr_cmp(const M*,const M*); int mpfr_cmp_si(const M*,long);
int mpfr_add(M*,const M*,const M*,int);int mpfr_sub(M*,const M*,const M*,int);int mpfr_mul(M*,const M*,const M*,int);int mpfr_div(M*,const M*,const M*,int);
int mpfr_sqrt(M*,const M*,int);int mpfr_exp(M*,const M*,int);int mpfr_log(M*,const M*,int);int mpfr_erfc(M*,const M*,int);int mpfr_tanh(M*,const M*,int);int mpfr_cosh(M*,const M*,int);int mpfr_const_pi(M*,int);int mpfr_printf(const char*,...);const char* mpfr_get_version();
}
constexpr int DN=3,UP=2; constexpr long PREC=224;
struct V{M v;V(){mpfr_init2(&v,PREC);}V(const V& x):V(){mpfr_set(&v,&x.v,0);}V& operator=(const V& x){mpfr_set(&v,&x.v,0);return *this;}~V(){mpfr_clear(&v);}};
struct I{V l,u;I(){}I(long n){mpfr_set_si(&l.v,n,DN);mpfr_set_si(&u.v,n,UP);}explicit I(const char*s){if(mpfr_set_str(&l.v,s,10,DN)!=0||mpfr_set_str(&u.v,s,10,UP)!=0)std::exit(10);}};
I operator+(const I&a,const I&b){I c;mpfr_add(&c.l.v,&a.l.v,&b.l.v,DN);mpfr_add(&c.u.v,&a.u.v,&b.u.v,UP);return c;}
I operator-(const I&a,const I&b){I c;mpfr_sub(&c.l.v,&a.l.v,&b.u.v,DN);mpfr_sub(&c.u.v,&a.u.v,&b.l.v,UP);return c;}
I operator*(const I&a,const I&b){I c;V t;bool first=true;for(auto x:{&a.l.v,&a.u.v})for(auto y:{&b.l.v,&b.u.v}){mpfr_mul(&t.v,x,y,DN);if(first||mpfr_cmp(&t.v,&c.l.v)<0)c.l=t;mpfr_mul(&t.v,x,y,UP);if(first||mpfr_cmp(&t.v,&c.u.v)>0)c.u=t;first=false;}return c;}
I operator/(const I&a,const I&b){if(mpfr_cmp_si(&b.l.v,0)<=0)std::exit(11);I r;I one(1L);mpfr_div(&r.l.v,&one.l.v,&b.u.v,DN);mpfr_div(&r.u.v,&one.u.v,&b.l.v,UP);return a*r;}
using Fun=int(*)(M*,const M*,int);
I inc(const I&a,Fun f){I c;f(&c.l.v,&a.l.v,DN);f(&c.u.v,&a.u.v,UP);return c;}
I dec(const I&a,Fun f){I c;f(&c.l.v,&a.u.v,DN);f(&c.u.v,&a.l.v,UP);return c;}
I pi(){I p;mpfr_const_pi(&p.l.v,DN);mpfr_const_pi(&p.u.v,UP);return p;}
I sq(const I&a){if(mpfr_cmp_si(&a.l.v,0)<0 && mpfr_cmp_si(&a.u.v,0)>0)std::exit(12);return a*a;}
I rt(const I&a){return inc(a,mpfr_sqrt);}I ex(const I&a){return inc(a,mpfr_exp);}I lg(const I&a){return inc(a,mpfr_log);}
void show(const char*name,const I&a){std::printf("%s ",name);mpfr_printf("[%.32RDe, %.32RUe]\n",&a.l.v,&a.u.v);}
const I one(1L),two(2L),zero(0L),h=one/I(512L),normal=one/rt(two*pi()),invsqrt2=one/rt(two);
I phi(const I&t){return normal*ex(zero-sq(t)/two);}I Q(const I&t){return dec(t*invsqrt2,mpfr_erfc)/two;}
I inflate(const I&a){I d;d.l=(a-I("1e-26")).l;d.u=(a+I("1e-26")).u;return d;}
std::array<I,6145> z,w;
void init(){for(int k=0;k<=6144;k++){z[k]=I((long)k)*h;w[k]=phi(z[k]);}}
std::pair<I,I> rl(const I&a,const I&q,bool logq){I b=rt(q/(one-q)),R(0L),L(0L);for(int k=0;k<=6144;k++){I t=b*z[k],p=phi(t),v=Q(t);R=R+w[k]*sq(p/v);if(logq)L=L+w[k]*lg(v);if(k){I vm=Q(zero-t);R=R+w[k]*sq(p/vm);if(logq)L=L+w[k]*lg(vm);}}return {a/(one-q)*inflate(R*h),inflate(L*h)};}
std::pair<I,I> pc(const I&psi,bool wantC){I b=rt(psi),P(0L),C(0L);for(int k=0;k<=6144;k++){I t=b*z[k],wk=k?two*w[k]:w[k];P=P+wk*sq(inc(t,mpfr_tanh));if(wantC)C=C+wk*lg(two*inc(t,mpfr_cosh));}return {inflate(P*h),inflate(C*h)};}
I residual(const I&a,const I&q){return pc(rl(a,q,false).first,false).first-q;}
I energy(const I&a,const I&q){auto r=rl(a,q,true);return zero-r.first*(one-q)/two+pc(r.first,true).second+a*r.second;}
int main(int argc,char**argv){const char* mode=argc>1?argv[1]:"normal";bool badq=!std::strcmp(mode,"bad-q"),badsign=!std::strcmp(mode,"bad-sign"),badbudget=!std::strcmp(mode,"bad-budget");std::printf("MPFR %s, precision %ld, step 1/512, symmetric quadrature; %s\n",mpfr_get_version(),PREC,mode);init();const I ql(badq?"0.56394908008458":"0.56394908008455"),qm("0.563949080084565"),qh("0.56394908008458");const char* as[]={badsign?"0.8330785997395792336890870":"0.8330785997395792336890868","0.8330785997395792336890870"};const I error(badbudget?"1e-24":"6.75e-28");for(int k=0;k<2;k++){I a(as[k]);I fl=residual(a,ql),fh=residual(a,qh),g=energy(a,qm);std::printf("alpha %s\n",as[k]);show("F(left)",fl);show("F(right)",fh);show("H(mid)",g);if(mpfr_cmp_si(&fl.l.v,0)<=0||mpfr_cmp_si(&fh.u.v,0)>=0){puts("REJECT fixed-point bracket");return 3;}I lower=g-error;show("root lower enclosure endpoint",lower);if((k==0&&mpfr_cmp_si(&lower.l.v,0)<=0)||(k==1&&mpfr_cmp_si(&g.u.v,0)>=0)){puts("REJECT free-energy sign");return 4;}}puts("PASS stationary transfer signs, conditional scalar bracket");}
