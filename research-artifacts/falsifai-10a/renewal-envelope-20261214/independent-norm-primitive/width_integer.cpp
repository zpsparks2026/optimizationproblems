// Exact independent retained norm budget: no floating matrix multiply or pair polynomial replay.
#define main omission_main
#include "omission_integer.cpp"
#undef main
struct Dy{cpp_int mant;int exp;};
Dy dy(uint64_t b){unsigned e=(b>>52)&2047;uint64_t m=b&((uint64_t(1)<<52)-1);req(e<2047,"finite");if(e)m|=uint64_t(1)<<52;return {b>>63?-cpp_int(m):cpp_int(m),e?int(e)-1075:-1074};}
uint64_t width(uint64_t x,uint64_t y){if(x==y)return 0;auto l=dy(x),h=dy(y);int e=std::min(l.exp,h.exp);cpp_int w=(h.mant<<(h.exp-e))-(l.mant<<(l.exp-e));req(w>=0,"width order");if(!w)return 0;e+=100;if(e>=0)w<<=e;else{int s=-e;w=(w+((cpp_int(1)<<s)-1))>>s;}req(w<(cpp_int(1)<<54),"width range");return w.convert_to<uint64_t>();}
std::vector<uint64_t> widths(const char*p){auto b=load(p,size_t(F)*N*16);std::vector<uint64_t>a(F*N);for(size_t i=0;i<a.size();i++)a[i]=width(le64(&b[16*i]),le64(&b[16*i+8]));return a;}
int main(){try{omp_set_num_threads(4);double t=omp_get_wtime();auto a=read("Feat_full_le64.bin"),b=read("V_REPAIRED_FULL_le64.bin"),aw=widths("Feat_full_le64.bin"),bw=widths("V_REPAIRED_FULL_le64.bin");req(width(std::bit_cast<uint64_t>(-1.0),std::bit_cast<uint64_t>(-1.0))==0&&width(0,1)==1&&width(0x8000000000000001ull,1)==1,"width controls");constexpr int count=F*(F+1)/2;auto mask=load("PAIR_OMIT_MASK.bin",(count+7)/8);std::vector<cpp_int> mass(F),p_err(F),v_err(F);std::vector<int> counts(F);
#pragma omp parallel for schedule(dynamic,4)
for(int u=0;u<F;u++){size_t off=size_t(u)*F-size_t(u)*(u-1)/2;for(int v=u;v<F;v++,off++){if(mask[off/8]>>(off%8)&1)continue;auto au=&a[u*N],av=&a[v*N],bu=&b[u*N],bv=&b[v*N];cpp_int A=big(dot(au,av)),B=big(dot(bu,bv)),D=big(dot(&aw[u*N],av))+big(dot(&aw[v*N],au)),E=big(dot(&bw[u*N],bv))+big(dot(&bw[v*N],bu));int m=u==v?1:2;cpp_int a3=A*A*A,a4=a3*A;mass[u]+=m*a4*B;p_err[u]+=m*4*a3*D*B;v_err[u]+=m*a4*E;counts[u]++;}}
cpp_int m=0,p=0,v=0;int n=0;for(int i=0;i<F;i++){m+=mass[i];p+=p_err[i];v+=v_err[i];n+=counts[i];}req(n==430135,"retained count");std::cout<<"{\"retained_pairs\":"<<n<<",\"exact_norm_dots\":"<<6*n<<",\"mass_num\":\""<<m<<"\",\"mass_den\":\""<<(cpp_int(10)<<520)<<"\",\"p_error_num\":\""<<p<<"\",\"v_error_num\":\""<<v<<"\",\"error_den\":\""<<(cpp_int(10)<<568)<<"\",\"seconds\":"<<omp_get_wtime()-t<<"}\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
