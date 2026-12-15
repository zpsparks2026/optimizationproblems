// Independent exact omission-weight review. No BLAS, GMP or polynomial convolution.
#include <boost/multiprecision/cpp_int.hpp>
#include <bit>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <limits>
#include <algorithm>
#include <omp.h>
using boost::multiprecision::cpp_int; using U=unsigned __int128;
constexpr int F=1408,N=1604;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
std::vector<unsigned char> load(const char*p,size_t n){std::ifstream f(p,std::ios::binary);std::vector<unsigned char>x(n);f.read((char*)x.data(),n);req(bool(f)&&f.peek()==EOF,"size");return x;}
uint64_t le64(const unsigned char*p){uint64_t z=0;for(int i=7;i>=0;--i)z=(z<<8)|p[i];return z;}
uint64_t quant(uint64_t b){ // ceil(abs(x)*2^52), solely from IEEE binary64 bits
 b &= (uint64_t(1)<<63)-1;unsigned e=b>>52;uint64_t m=b&((uint64_t(1)<<52)-1);req(e<1025,"amplitude <4");if(!e)return m?1:0;m|=uint64_t(1)<<52;int s=int(e)-1023;if(s>=0)return m<<s;if(s<=-64)return 1;unsigned k=-s;return (m>>k)+bool(m&((uint64_t(1)<<k)-1));}
std::vector<uint64_t> read(const char*p){auto b=load(p,size_t(F)*N*16);std::vector<uint64_t>a(F*N);for(size_t i=0;i<a.size();++i){uint64_t x=le64(&b[16*i]),y=le64(&b[16*i+8]);req(std::bit_cast<double>(x)<=std::bit_cast<double>(y),"endpoint order");a[i]=std::max(quant(x),quant(y));req(a[i]<(uint64_t(1)<<54),"limb range");}return a;}
U dot(const uint64_t*a,const uint64_t*b){U s=0;for(int i=0;i<N;++i)s+=U(a[i])*b[i];return s;}
cpp_int big(U a){return (cpp_int(uint64_t(a>>64))<<64)+uint64_t(a);}
cpp_int weight(U a,U b,int m){cpp_int x=big(a),y=big(b),d=cpp_int(10)<<440; x=x*x; x=x*x*y*m;return (x+d-1)/d;}
int main(){try{static_assert(std::numeric_limits<double>::is_iec559);omp_set_num_threads(4);double t=omp_get_wtime();auto a=read("Feat_full_le64.bin"),b=read("V_REPAIRED_FULL_le64.bin");constexpr int count=F*(F+1)/2;auto mask=load("PAIR_OMIT_MASK.bin",(count+7)/8),stored=load("PAIR_MASS_Q80.bin",size_t(count)*16);req(quant(1)==1&&quant(0)==0&&quant(std::bit_cast<uint64_t>(1.0))==(uint64_t(1)<<52),"quant controls");
// All dot products fit uint128: N*(2^54-1)^2 < 2^119.
std::vector<cpp_int> sums(F);std::vector<uint64_t> counts(F),bad(F),diag(F);
#pragma omp parallel for schedule(dynamic,4)
for(int u=0;u<F;u++){size_t off=size_t(u)*F-size_t(u)*(u-1)/2; for(int v=u;v<F;v++,off++){if(!(mask[off/8]>>(off%8)&1))continue;U x=dot(&a[u*N],&a[v*N]),y=dot(&b[u*N],&b[v*N]);auto z=weight(x,y,u==v?1:2);if(z!=((cpp_int(le64(&stored[16*off+8]))<<64)+le64(&stored[16*off])))bad[u]++;sums[u]+=z;counts[u]++;diag[u]+=(u==v);}}
cpp_int sum=0;uint64_t n=0,errors=0,dn=0;for(int i=0;i<F;i++){sum+=sums[i];n+=counts[i];errors+=bad[i];dn+=diag[i];}req(n==561801&&errors==0,"weight mismatch");req(sum==cpp_int("1208914864951")&&sum*1000000000000LL<(cpp_int(1)<<80),"omission ceiling");
cpp_int raw=0;uint64_t rc=0;for(int i=0;i<count;i++)if(mask[i/8]>>(i%8)&1){raw+=(cpp_int(le64(&stored[16*i+8]))<<64)+le64(&stored[16*i]);rc++;}req(raw==sum&&rc==n,"raw mass replay");
// Adverse controls: doubling multiplicity matters; exact budget must reject next minimum retained weight.
req(weight(U(1)<<104,U(1)<<104,2)>weight(U(1)<<104,U(1)<<104,1),"multiplicity monotonic");cpp_int next=cpp_int(1)<<128;for(int i=0;i<count;i++)if(!(mask[i/8]>>(i%8)&1)){cpp_int z=(cpp_int(le64(&stored[16*i+8]))<<64)+le64(&stored[16*i]);if(z<next)next=z;}req((sum+next)*1000000000000LL>(cpp_int(1)<<80),"additional pair adverse control");
std::cout<<"{\"omitted_weights\":"<<n<<",\"diagonal_omitted\":"<<dn<<",\"exact_norm_dots\":"<<2*n<<",\"mismatches\":"<<errors<<",\"omitted_Q80_mass\":\""<<sum<<"\",\"next_archived_weight\":\""<<next<<"\",\"seconds\":"<<omp_get_wtime()-t<<",\"status\":\"PASS\"}\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
