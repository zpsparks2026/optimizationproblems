// Independent source-seed recurrence verification at 128-bit MPFR directed precision.
// Does not regenerate source seed or execute pair polynomial convolutions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>
#include <omp.h>
extern "C" {
struct M{long prec;int sign;long exp;unsigned long* limbs;};
enum R{RN=0,RZ=1,RU=2,RD=3};
const char*mpfr_get_version();void mpfr_init2(M*,long);void mpfr_clear(M*);int mpfr_set(M*,const M*,R);int mpfr_set_si(M*,long,R);int mpfr_mul_2si(M*,const M*,long,R);int mpfr_add(M*,const M*,const M*,R);int mpfr_mul(M*,const M*,const M*,R);int mpfr_div(M*,const M*,const M*,R);int mpfr_cmp(const M*,const M*);int mpfr_cmp_si(const M*,long);int mpfr_cmp_d(const M*,double);int mpfr_number_p(const M*);void mpfr_swap(M*,M*);
}
constexpr int F=1408,N=1603; static_assert(sizeof(long)==8&&sizeof(M)==32);
void req(bool a,const char*m){if(!a)throw std::runtime_error(m);}
struct I{M l,h;I(){mpfr_init2(&l,128);mpfr_init2(&h,128);mpfr_set_si(&l,0,RN);mpfr_set_si(&h,0,RN);}~I(){mpfr_clear(&l);mpfr_clear(&h);}I(const I&)=delete;I&operator=(const I&)=delete;};
void cp(I&z,const I&a){mpfr_set(&z.l,&a.l,RD);mpfr_set(&z.h,&a.h,RU);}
void exact(I&z,long x){mpfr_set_si(&z.l,x,RN);mpfr_set_si(&z.h,x,RN);}
void add(I&z,const I&a,const I&b){mpfr_add(&z.l,&a.l,&b.l,RD);mpfr_add(&z.h,&a.h,&b.h,RU);}
void mul(I&z,const I&a,const I&b,I&t){int al=mpfr_cmp_si(&a.l,0),ah=mpfr_cmp_si(&a.h,0),bl=mpfr_cmp_si(&b.l,0),bh=mpfr_cmp_si(&b.h,0);if(al>=0){mpfr_mul(&z.l,bl>=0?&a.l:&a.h,&b.l,RD);mpfr_mul(&z.h,bh>=0?&a.h:&a.l,&b.h,RU);}else if(ah<=0){mpfr_mul(&z.l,bh>=0?&a.l:&a.h,&b.h,RD);mpfr_mul(&z.h,bl>=0?&a.h:&a.l,&b.l,RU);}else if(bl>=0){mpfr_mul(&z.l,&a.l,&b.h,RD);mpfr_mul(&z.h,&a.h,&b.h,RU);}else if(bh<=0){mpfr_mul(&z.l,&a.h,&b.l,RD);mpfr_mul(&z.h,&a.l,&b.l,RU);}else{mpfr_mul(&z.l,&a.l,&b.h,RD);mpfr_mul(&t.l,&a.h,&b.l,RD);if(mpfr_cmp(&t.l,&z.l)<0)mpfr_set(&z.l,&t.l,RD);mpfr_mul(&z.h,&a.l,&b.l,RU);mpfr_mul(&t.h,&a.h,&b.h,RU);if(mpfr_cmp(&t.h,&z.h)>0)mpfr_set(&z.h,&t.h,RU);}}
void divpos(I&z,const I&a,const I&b){req(mpfr_cmp_si(&b.l,0)>0,"positive divisor");mpfr_div(&z.l,&a.l,mpfr_cmp_si(&a.l,0)<0?&b.l:&b.h,RD);mpfr_div(&z.h,&a.h,mpfr_cmp_si(&a.h,0)<0?&b.h:&b.l,RU);}
void readiv(std::istream&f,I&z){for(M*v:{&z.l,&z.h}){int64_t m;int32_t e;req(bool(f.read((char*)&m,8))&&bool(f.read((char*)&e,4)),"seed read");req(e>=-15000&&e<=15000,"seed exponent");req(mpfr_set_si(v,m,RN)==0&&mpfr_mul_2si(v,v,e,RN)==0,"exact dyadic ingress");}req(mpfr_cmp(&z.l,&z.h)<=0,"seed order");}
struct Row{I u,g;int k;std::array<I,56>x,w;};
std::vector<std::array<double,2>> readarr(const char*p,size_t n){std::vector<std::array<double,2>>x(n);std::ifstream f(p,std::ios::binary);req(bool(f.read((char*)x.data(),n*16))&&f.peek()==EOF,"binary size");return x;}
bool contains(const std::array<double,2>&x,const I&a){return mpfr_number_p(&a.l)&&mpfr_number_p(&a.h)&&mpfr_cmp(&a.l,&a.h)<=0&&mpfr_cmp_d(&a.l,x[0])>=0&&mpfr_cmp_d(&a.h,x[1])<=0;}
int main(int argc,char**argv){try{int first=argc>1?std::stoi(argv[1]):0,last=argc>2?std::stoi(argv[2]):F;req(first>=0&&last<=F&&first<=last,"range");omp_set_num_threads(4);double st=omp_get_wtime();std::ifstream f("full_seed.bin",std::ios::binary);int h[5];req(bool(f.read((char*)h,20))&&h[0]==F&&h[1]==N&&h[2]==56&&h[3]==269&&h[4]==F+1,"seed header");I delta,err;readiv(f,delta);mpfr_set_si(&err.l,-1,RN);mpfr_set_si(&err.h,1,RN);mpfr_mul_2si(&err.l,&err.l,-269,RN);mpfr_mul_2si(&err.h,&err.h,-269,RN);std::unique_ptr<I[]>sq(new I[N+1]);for(int j=1;j<=N;j++)readiv(f,sq[j]);std::unique_ptr<Row[]>rows(new Row[F+1]);for(int n=0;n<=F;n++){int ix,k;req(bool(f.read((char*)&ix,4))&&bool(f.read((char*)&k,4))&&ix==n&&k>=55&&k<=56,"row coverage");auto&r=rows[n];r.k=k;readiv(f,r.u);readiv(f,r.g);for(int i=0;i<k;i++){readiv(f,r.x[i]);readiv(f,r.w[i]);}}req(f.peek()==EOF,"trailing seed data");auto V=readarr("V_REPAIRED_FULL_le64.bin",size_t(F)*(N+1)),Z=readarr("Z_REPAIRED_FULL_le64.bin",N+1);std::vector<int> bad(F+1),count(F+1),firstbad(F+1,-1);int parity=0;
#pragma omp parallel for schedule(dynamic,4) reduction(+:parity)
for(int n=first;n<=last;n++){auto&r=rows[n];I g,a,b,t,z;cp(g,r.g);if(mpfr_cmp_si(&r.u.l,56)>=0)exact(g,0);if(n)divpos(a,g,r.u);else exact(a,0);for(int i=0;i<r.k;i++)add(a,a,r.w[i]);add(a,a,err);if(n){count[n]++;if(!contains(V[size_t(n-1)*(N+1)],a)){bad[n]++;firstbad[n]=0;}}else{parity+=(mpfr_cmp_si(&a.l,0)<=0&&mpfr_cmp_si(&a.h,0)>=0);}
for(int i=0;i<r.k;i++){mul(b,r.w[i],r.x[i],t);cp(r.w[i],b);}for(int j=1;j<=N;j++){cp(a,g);for(int i=0;i<r.k;i++)add(a,a,r.w[i]);add(a,a,err);if(n){count[n]++;if(!contains(V[size_t(n-1)*(N+1)+j],a)){bad[n]++;if(firstbad[n]<0)firstbad[n]=j;}}else if(j&1){mul(z,delta,a,t);count[n]++;if(!contains(Z[j],z)){bad[n]++;if(firstbad[n]<0)firstbad[n]=j;}}else{if(Z[j][0]==0&&Z[j][1]==0)parity++;}if(j<N){mul(b,g,r.u,t);divpos(g,b,sq[j+1]);for(int i=0;i<r.k;i++){mul(b,r.w[i],r.x[i],t);divpos(r.w[i],b,sq[j+1]);}}}}
int nb=0,nc=0;for(int n=first;n<=last;n++){nc+=count[n];nb+=bad[n];if(bad[n]&&nb==bad[n])std::cerr<<"first mismatch "<<n<<","<<firstbad[n]<<" row count "<<bad[n]<<"\n";}std::cout<<"{\"first\":"<<first<<",\"last\":"<<last<<",\"checked\":"<<nc<<",\"mismatches\":"<<nb<<",\"zero_parity\":"<<parity<<",\"precision\":128,\"mpfr\":\""<<mpfr_get_version()<<"\",\"seconds\":"<<omp_get_wtime()-st<<"}\n";return nb?2:0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
