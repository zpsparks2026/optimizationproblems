// Exact staged binary splitting for positive atanh series.
#include <gmpxx.h>
#include <cassert>
#include <cstdio>
#include <string>
#include <iostream>
using Z=mpz_class;using I=unsigned long;
struct S{Z p,q,t;};
S join(const S&l,const S&r){return {l.p*r.p,l.q*r.q,l.t*r.q+l.p*r.t};}
S split(I a,I b,I base){assert(a<b);if(b-a==1){Z p=2*a+1,q=(2*a+3)*base*base;return {p,q,q};}I c=(a+b)/2;return join(split(a,c,base),split(c,b,base));}
std::string file(I base,I start,I width){return std::to_string(base)+"_"+std::to_string(start)+"_"+std::to_string(width)+".raw";}
void save(const std::string&fn,const S&v){FILE*f=fopen((fn+".tmp").c_str(),"wb");assert(f);assert(mpz_out_raw(f,v.p.get_mpz_t()));assert(mpz_out_raw(f,v.q.get_mpz_t()));assert(mpz_out_raw(f,v.t.get_mpz_t()));assert(fclose(f)==0);assert(rename((fn+".tmp").c_str(),fn.c_str())==0);}
S load(const std::string&fn){FILE*f=fopen(fn.c_str(),"rb");assert(f);S v;assert(mpz_inp_raw(v.p.get_mpz_t(),f));assert(mpz_inp_raw(v.q.get_mpz_t(),f));assert(mpz_inp_raw(v.t.get_mpz_t(),f));assert(fgetc(f)==EOF);assert(fclose(f)==0);assert(v.p>0&&v.q>0&&v.t>0);return v;}
int main(int argc,char**argv){assert(argc>=4);I U=std::stoul(argv[1]),base=std::stoul(argv[2]);std::string mode=argv[3];assert(base==7||base==17);I B=2*(U+2048),N=base==7?(5*(B+8)+27)/28:(B+15)/8;constexpr I chunks=16;assert(N>=chunks);assert(Z(16807)>(Z(1)<<14)&&Z(17)>(Z(1)<<4));
 if(mode=="split"){assert(argc==5);I k=std::stoul(argv[4]);assert(k<chunks);I a=N*k/chunks,b=N*(k+1)/chunks;save(file(base,k,1),split(a,b,base));std::cout<<"split "<<base<<" "<<k<<" "<<a<<" "<<b<<" PASS\n";}
 else if(mode=="merge"){assert(argc==6);I k=std::stoul(argv[4]),w=std::stoul(argv[5]);assert(w>=2&&w<=chunks&&(w&(w-1))==0&&k%w==0&&k+w<=chunks);save(file(base,k,w),join(load(file(base,k,w/2)),load(file(base,k+w/2,w/2))));std::cout<<"merge "<<base<<" "<<k<<" "<<w<<" PASS\n";}
 else if(mode=="finish"){assert(argc==4);auto s=load(file(base,0,chunks));Z num=s.t;num<<=B+1;Z v=num/(s.q*base);std::string fn=base==7?"a.hex":"c.hex";FILE*f=fopen((fn+".tmp").c_str(),"w");assert(f);assert(mpz_out_str(f,16,v.get_mpz_t()));assert(fputc('\n',f)!=EOF);assert(fclose(f)==0);assert(rename((fn+".tmp").c_str(),fn.c_str())==0);std::cout<<"finish "<<base<<" B="<<B<<" N="<<N<<" bits="<<mpz_sizeinbase(v.get_mpz_t(),2)<<" PASS\n";}
 else assert(false);
}
