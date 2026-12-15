#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <gmpxx.h>
#include <immintrin.h>
#include <limits>
#include <omp.h>
#include <random>
#include "iv_excerpt.hpp"

static bool encloses(const Iv& x, const mpq_class& l, const mpq_class& h) {
    if (std::isnan(x.lo()) || std::isnan(x.hi) || x.lo() > x.hi) return false;
    bool lo=std::isinf(x.lo()) ? x.lo()<0 : mpq_class(x.lo())<=l;
    bool hi=std::isinf(x.hi) ? x.hi>0 : mpq_class(x.hi)>=h;
    return lo && hi;
}
static double draw(std::mt19937_64& g) {
    // Every finite IEEE-754 bit pattern eligible, including subnormal and signed zero.
    uint64_t v=g();
    if ((v>>52 & 2047)==2047) v^=uint64_t(1)<<52;
    return std::bit_cast<double>(v);
}
static Iv make(double x,double y) {return Iv(std::min(x,y),std::max(x,y));}
static unsigned check(const Iv& a,const Iv& b,double s) {
    mpq_class al(a.lo()),ah(a.hi),bl(b.lo()),bh(b.hi),sq(s);
    std::array<mpq_class,4> q{al*bl,al*bh,ah*bl,ah*bh};
    const auto [mn,mx]=std::minmax_element(q.begin(),q.end());
    mpq_class sl=al*sq,sh=ah*sq;
    if(sl>sh) std::swap(sl,sh);
    return unsigned(!encloses(a+b,al+bl,ah+bh)) + unsigned(!encloses(-a,-ah,-al)) + unsigned(!encloses(a*b,*mn,*mx)) + unsigned(!encloses(iv_mul_scalar(a,s),sl,sh));
}
__attribute__((noinline,noipa)) static Iv mode_add(const Iv& a,const Iv& b) {return a+b;}
__attribute__((noinline,noipa)) static Iv mode_mul(const Iv& a,const Iv& b) {return a*b;}
int main() {
    unsigned long long fails=0, trials=0;
    int threads=0;
    std::array<unsigned,8> mxcsr{};
    std::array<unsigned short,8> cw{};
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(8) reduction(+:fails,trials)
    {
        int tid=omp_get_thread_num();
        #pragma omp single
        threads=omp_get_num_threads();
        if(std::fesetround(FE_UPWARD)||std::fegetround()!=FE_UPWARD) std::abort();
        mxcsr[tid]=_mm_getcsr();
        asm volatile("fnstcw %0":"=m"(cw[tid]));
        std::mt19937_64 g(0x70a311c9ULL+tid);
        for(int i=0;i<25000;++i) {
            Iv a=make(draw(g),draw(g)),b=make(draw(g),draw(g)); double s=draw(g);
            fails+=check(a,b,s); ++trials;
        }
    }
    if(std::fesetround(FE_UPWARD)) return 2;
    std::vector<double> e{-std::numeric_limits<double>::max(),-2.0,-1.0,-0.5,-std::numeric_limits<double>::min(),-std::numeric_limits<double>::denorm_min(),-0.0,0.0,std::numeric_limits<double>::denorm_min(),std::numeric_limits<double>::min(),0.5,1.0,2.0,std::numeric_limits<double>::max()};
    unsigned long long edge=0,edge_fail=0;
    for(double a:e)for(double b:e)for(double c:e)for(double d:e) {
        // All interval endpoint orderings, including mixed signs and under/overflow.
        edge_fail+=check(make(a,b),make(c,d),c); ++edge;
    }
    // Known adverse rounding controls: upward mode must not be silently replaced by nearest or FTZ.
    volatile double one=1.0,tiny=0x1p-54,den=std::numeric_limits<double>::denorm_min(),half=0.5;
    Iv a=Iv::exact(one),b=Iv::exact(tiny),u=Iv::exact(den),v=Iv::exact(half);
    bool up_add=encloses(mode_add(a,b),mpq_class(double(one))+mpq_class(double(tiny)),mpq_class(double(one))+mpq_class(double(tiny)));
    bool up_mul=encloses(mode_mul(u,v),mpq_class(double(den))*mpq_class(double(half)),mpq_class(double(den))*mpq_class(double(half)));
    std::fesetround(FE_TONEAREST);
    bool nearest_rejected=!encloses(mode_add(a,b),mpq_class(double(one))+mpq_class(double(tiny)),mpq_class(double(one))+mpq_class(double(tiny)));
    std::fesetround(FE_UPWARD);
    unsigned saved=_mm_getcsr(); _mm_setcsr(saved|0x8000u);
    bool ftz_rejected=!encloses(mode_mul(u,v),mpq_class(double(den))*mpq_class(double(half)),mpq_class(double(den))*mpq_class(double(half)));
    _mm_setcsr(saved);
    std::printf("{\n  \"threads\":%d, \"random_cases\":%llu, \"random_failed_operations\":%llu,\n  \"edge_cases\":%llu, \"edge_failed_operations\":%llu,\n  \"up_add\":%s, \"up_mul\":%s, \"nearest_rejected\":%s, \"ftz_rejected\":%s,\n  \"profile\":[",threads,trials,fails,edge,edge_fail,up_add?"true":"false",up_mul?"true":"false",nearest_rejected?"true":"false",ftz_rejected?"true":"false");
    for(int i=0;i<threads;++i)std::printf("%s{\"mxcsr\":\"%04x\",\"x87\":\"%04x\"}",i?",":"",mxcsr[i],cw[i]);
    std::puts("]\n}");
    return (fails||edge_fail||!up_add||!up_mul||!nearest_rejected||!ftz_rejected)?1:0;
}
