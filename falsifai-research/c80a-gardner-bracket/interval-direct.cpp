// Independent MPFR directed-interval trapezoid replay of the scalar Gardner root.
// Linux LP64 MPFR ABI declarations (headers unavailable in execution environment).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
#include <string>
extern "C" {
struct mp {long prec; int sign; long exp; unsigned long *limbs;};
void mpfr_init2(mp*,long); void mpfr_clear(mp*); int mpfr_set(mp*,const mp*,int); int mpfr_set_str(mp*,const char*,int,int); int mpfr_set_si(mp*,long,int); int mpfr_cmp(const mp*,const mp*); int mpfr_cmp_si(const mp*,long);
int mpfr_add(mp*,const mp*,const mp*,int);int mpfr_sub(mp*,const mp*,const mp*,int);int mpfr_mul(mp*,const mp*,const mp*,int);int mpfr_div(mp*,const mp*,const mp*,int);int mpfr_neg(mp*,const mp*,int);
int mpfr_sqrt(mp*,const mp*,int);int mpfr_exp(mp*,const mp*,int);int mpfr_log(mp*,const mp*,int);int mpfr_erfc(mp*,const mp*,int);int mpfr_tanh(mp*,const mp*,int);int mpfr_cosh(mp*,const mp*,int);int mpfr_const_pi(mp*,int);int mpfr_printf(const char*,...); const char* mpfr_get_version();
}
constexpr int D=3,U=2; constexpr long PREC=192;
struct F {mp x; F(){mpfr_init2(&x,PREC);} F(const F&v):F(){mpfr_set(&x,&v.x,0);} F&operator=(const F&v){mpfr_set(&x,&v.x,0);return *this;} ~F(){mpfr_clear(&x);} };
struct I { F l,h; I(){} I(long n){mpfr_set_si(&l.x,n,D);mpfr_set_si(&h.x,n,U);} I(const char*s){if(mpfr_set_str(&l.x,s,10,D)||mpfr_set_str(&h.x,s,10,U)){} } };
I operator+(const I&a,const I&b){I c;mpfr_add(&c.l.x,&a.l.x,&b.l.x,D);mpfr_add(&c.h.x,&a.h.x,&b.h.x,U);return c;}
I operator-(const I&a,const I&b){I c;mpfr_sub(&c.l.x,&a.l.x,&b.h.x,D);mpfr_sub(&c.h.x,&a.h.x,&b.l.x,U);return c;}
I operator-(const I&a){return I(0L)-a;}
I operator*(const I&a,const I&b){I c;F t;const mp* aa[]={&a.l.x,&a.h.x};const mp* bb[]={&b.l.x,&b.h.x};bool first=true;for(auto x:aa)for(auto y:bb){mpfr_mul(&t.x,x,y,D);if(first||mpfr_cmp(&t.x,&c.l.x)<0)c.l=t;mpfr_mul(&t.x,x,y,U);if(first||mpfr_cmp(&t.x,&c.h.x)>0)c.h=t;first=false;}return c;}
I operator/(const I&a,const I&b){if(mpfr_cmp_si(&b.l.x,0)<=0){fprintf(stderr,"nonpositive divisor\n");exit(2);}I c;I one(1);mpfr_div(&c.l.x,&one.l.x,&b.h.x,D);mpfr_div(&c.h.x,&one.h.x,&b.l.x,U);return a*c;}
I sq(const I&a){I c; if(mpfr_cmp_si(&a.l.x,0)>=0){mpfr_mul(&c.l.x,&a.l.x,&a.l.x,D);mpfr_mul(&c.h.x,&a.h.x,&a.h.x,U);}else if(mpfr_cmp_si(&a.h.x,0)<=0){mpfr_mul(&c.l.x,&a.h.x,&a.h.x,D);mpfr_mul(&c.h.x,&a.l.x,&a.l.x,U);}else{mpfr_set_si(&c.l.x,0,D);F t;mpfr_mul(&c.h.x,&a.l.x,&a.l.x,U);mpfr_mul(&t.x,&a.h.x,&a.h.x,U);if(mpfr_cmp(&t.x,&c.h.x)>0)c.h=t;}return c;}
using Fn=int(*)(mp*,const mp*,int);
I increasing(const I&a,Fn f){I c;f(&c.l.x,&a.l.x,D);f(&c.h.x,&a.h.x,U);return c;}
I erfc(const I&a){I c;mpfr_erfc(&c.l.x,&a.h.x,D);mpfr_erfc(&c.h.x,&a.l.x,U);return c;}
I absI(const I&a){if(mpfr_cmp_si(&a.l.x,0)>=0)return a;if(mpfr_cmp_si(&a.h.x,0)<=0)return -a;I c(0L);F t;mpfr_neg(&t.x,&a.l.x,U);c.h=mpfr_cmp(&t.x,&a.h.x)>0?t:a.h;return c;}
I hull(const I&a,const I&b){I c;c.l=mpfr_cmp(&a.l.x,&b.l.x)<0?a.l:b.l;c.h=mpfr_cmp(&a.h.x,&b.h.x)>0?a.h:b.h;return c;}
I pi(){I p;mpfr_const_pi(&p.l.x,D);mpfr_const_pi(&p.h.x,U);return p;}
I sqrt(const I&a){return increasing(a,mpfr_sqrt);} I exp(const I&a){return increasing(a,mpfr_exp);} I log(const I&a){return increasing(a,mpfr_log);} I tanh(const I&a){return increasing(a,mpfr_tanh);} I cosh(const I&a){return increasing(absI(a),mpfr_cosh);}
void show(const char*n,const I&a){printf("%s [",n);mpfr_printf("%.35RDe, %.35RUe]\n",&a.l.x,&a.h.x);}
I norm=I(1)/sqrt(I(2)*pi()),is2=I(1)/sqrt(I(2)),step=I(1)/I(384),err=hull(-I("1e-24"),I("1e-24"));
I phi(const I&z){return norm*exp(-sq(z)/I(2));} I Q(const I&t){return erfc(t*is2)/I(2);}
std::array<I,9217> z,w;
void init(){for(int k=-4608;k<=4608;k++){int j=k+4608;z[j]=I(k)*step;w[j]=phi(z[j]);}}
// Each returned expectation includes an analytic quadrature/tail radius 1e-24.
std::array<I,2> RL(const I&a,const I&q,bool wantL){I b=sqrt(q/(I(1)-q)),R(0L),L(0L);for(int j=0;j<9217;j++){I t=b*z[j],surv=Q(t);R=R+w[j]*sq(phi(t)/surv);if(wantL)L=L+w[j]*log(surv);}return {a/(I(1)-q)*(R*step+err),L*step+err};}
std::array<I,2> PC(const I&psi,bool wantC){I b=sqrt(psi),P(0L),C(0L);for(int j=0;j<9217;j++){I t=b*z[j];P=P+w[j]*sq(tanh(t));if(wantC)C=C+w[j]*log(I(2)*cosh(t));}return {P*step+err,C*step+err};}
int main(){printf("MPFR %s precision %ld; h=1/384; N=9217; expectation radius=1e-24\n",mpfr_get_version(),PREC);init();const char* A[]={"0.8330785997395792","0.8330785997395793"};const char* QL[]={"0.5639490800845616094601","0.5639490800845616890114"};const char* QH[]={"0.5639490800845616094606","0.5639490800845616890120"};for(int i=0;i<2;i++){I a(A[i]),ql(QL[i]),qh(QH[i]);I pl=RL(a,ql,false)[0],ph=RL(a,qh,false)[0];I fl=PC(pl,false)[0]-ql,fh=PC(ph,false)[0]-qh;printf("alpha=%s q=[%s,%s]\n",A[i],QL[i],QH[i]);show("F low",fl);show("F high",fh);if(mpfr_cmp_si(&fl.l.x,0)<=0||mpfr_cmp_si(&fh.h.x,0)>=0)return 3;I q=hull(ql,qh),psi=RL(a,q,false)[0];I L=RL(a,q,true)[1],C=PC(psi,true)[1];I G=-psi*(I(1)-q)/I(2)+C+a*L;show("psi",psi);show("G",G);if((i==0&&mpfr_cmp_si(&G.l.x,0)<=0)||(i==1&&mpfr_cmp_si(&G.h.x,0)>=0))return 4;fflush(stdout);}puts("PASS strict endpoint signs; conditional scalar bracket");}
