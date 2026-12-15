#include <algorithm>
#include <cmath>
#include <cfenv>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
static void hard_require(bool b,const char* m){if(!b){std::fprintf(stderr,"%s\n",m);std::exit(2);}}
#include "profile_guard.hpp"
int main(int argc,char**){
    if(argc>1){std::fesetround(FE_TONEAREST);require_upward_profile(1);return 3;}
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(8)
    {if(std::fesetround(FE_UPWARD))std::abort();require_upward_profile(8);}
    if(std::fesetround(FE_UPWARD))return 4;
    require_upward_profile(1);std::puts("PASS: eight workers and serial; no FTZ/DAZ; directed arithmetic probes");
}
