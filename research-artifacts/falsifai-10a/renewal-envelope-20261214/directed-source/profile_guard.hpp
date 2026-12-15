// Independently authored optional diagnostic guard. Not part of Du's source.
// Include after hard_require is defined; call only where FE_UPWARD is required.
#include <cfloat>
#include <limits>
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif
static void require_upward_profile(int expected_threads) {
    hard_require(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53 && FLT_RADIX==2 && FLT_EVAL_METHOD==0,"Require ordinary binary64 evaluation");
    hard_require(std::fegetround()==FE_UPWARD,"FE_UPWARD missing");
    hard_require(omp_get_num_threads()==expected_threads,"Unexpected OpenMP team size");
#if defined(__x86_64__) || defined(__i386__)
    const unsigned csr=_mm_getcsr(); unsigned short cw=0; asm volatile("fnstcw %0":"=m"(cw));
    hard_require((csr&0x6000u)==0x4000u && (csr&0x8040u)==0 && (cw&0x0c00u)==0x0800u,"Unexpected MXCSR/x87 control or FTZ/DAZ");
#endif
    volatile double a=1.0,b=0x1p-54,s=std::numeric_limits<double>::denorm_min(),h=0.5;
    volatile double x=a+b,y=s*h;
    hard_require(x==std::nextafter(1.0,std::numeric_limits<double>::infinity()) && y==std::numeric_limits<double>::denorm_min(),"Hardware directed arithmetic probe failed");
}
