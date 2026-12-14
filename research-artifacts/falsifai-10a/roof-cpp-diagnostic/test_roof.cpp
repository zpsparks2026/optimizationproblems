// Independent diagnostics. Build beside the lawful pinned upstream exact_graph.cpp.
#include "exact_graph.cpp"
#include <iostream>
#include <array>
#include <random>
#include <cassert>
#include <cstdlib>
#include <numeric>
using std::vector;
static void need(bool b,const char* why){if(!b)throw std::runtime_error(why);}
struct Counts {uint64_t systems=0,cuts=0,signs=0,labels=0,labelled_systems=0,nonexact_roofs=0,optimal_cut_ties=0,large=0;};
// Oracle uses exhaustive Boolean membership, not max flow, residuals or branching.
static void trial(const vector<L>& B,const vector<L>& a,L c,Counts& C,bool large=false){
 int n=a.size(); L bd=0,f=0;vector<int> labels(n);char err[1024]={};
 need(exact_roof(n,B.data(),a.data(),c,&bd,&f,labels.data(),err,sizeof(err))==0,err);
 I base=c;for(int i=0;i<n;i++){base+=ab(a[i]);for(int j=i+1;j<n;j++)base+=ab(B[i*n+j]);}
 I mincut=I(1)<<125;unsigned intersection=0;uint64_t ties=0;
 for(unsigned m=0;m<(1u<<(2*n));m++){
  auto x=[&](int j){return int((m>>j)&1);};I cap=0;
  for(int i=0;i<n;i++){
   if(a[i]>=0)cap+=I(a[i])*(1-x(i)+x(n+i));else cap+=I(-a[i])*(x(i)+1-x(n+i));
   for(int j=i+1;j<n;j++){
    L z=B[i*n+j];if(z>=0)cap+=I(z)*(std::abs(x(i)-x(j))+std::abs(x(n+i)-x(n+j)));
    else cap+=I(-z)*(std::abs(x(i)-x(n+j))+std::abs(x(n+i)-x(j)));
   }
  }
  if(cap<mincut){mincut=cap;intersection=m;ties=1;}else if(cap==mincut){intersection&=m;ties++;}
  C.cuts++;
 }
 need(I(f)==mincut,"mincut disagreement");need(I(bd)==base-mincut,"roof arithmetic disagreement");
 bool any=false;for(int i=0;i<n;i++){int expected=int((intersection>>i)&1)-int((intersection>>(n+i))&1);need(labels[i]==expected,"minimal source cut label disagreement");C.labels+=expected!=0;any|=expected!=0;}
 I optimum=-(I(1)<<125),restricted=optimum;
 for(unsigned m=0;m<(1u<<n);m++){
  auto s=[&](int j){return ((m>>j)&1)?1:-1;};I v=c;bool ok=true;
  for(int i=0;i<n;i++){v+=I(a[i])*s(i);if(labels[i]&&labels[i]!=s(i))ok=false;for(int j=i+1;j<n;j++)v+=I(B[i*n+j])*s(i)*s(j);}
  optimum=std::max(optimum,v);if(ok)restricted=std::max(restricted,v);C.signs++;
 }
 need(optimum<=I(bd),"unsafe roof upper");need(optimum==restricted,"simultaneous weak persistency violation");
 C.systems++;C.labelled_systems+=any;C.nonexact_roofs+=optimum<I(bd);C.optimal_cut_ties+=ties>1;C.large+=large;
}
int main(){
 Counts C;for(int n=0;n<=4;n++){
  int k=n+n*(n-1)/2;unsigned count=1;for(int i=0;i<k;i++)count*=3;
  for(unsigned code=0;code<count;code++){unsigned z=code;vector<L>a(n),B(n*n);for(int i=0;i<n;i++){a[i]=int(z%3)-1;z/=3;for(int j=i+1;j<n;j++){B[i*n+j]=B[j*n+i]=int(z%3)-1;z/=3;}}trial(B,a,L(code%7)-3,C);}
 }
 uint64_t exhaustive=C.systems;std::mt19937_64 rng(0x10a20261214ULL);
 for(int n=5;n<=7;n++)for(int t=0;t<100;t++){
  vector<L>a(n),B(n*n);L scale=(t%2)?(L(1)<<49):1;for(int i=0;i<n;i++){a[i]=(int(rng()%19)-9)*scale;for(int j=i+1;j<n;j++)B[i*n+j]=B[j*n+i]=(int(rng()%19)-9)*scale;}trial(B,a,(int(rng()%19)-9)*scale,C,scale!=1);
 }
 // Boundary tests immediately below the global budget; at and above must fail.
 L b=(L(1)<<60)-1;trial({0},{b},0,C,true);trial({0},{-b},0,C,true);trial({0},{0},-b,C,true);
 int rejected=0;auto reject=[&](int n,vector<L>B,vector<L>a,L c){L bound=0,f=0;vector<int> l(std::max(n,0));char e[1024]={};need(exact_roof(n,B.data(),a.data(),c,&bound,&f,l.data(),e,sizeof(e))!=0 && e[0],"invalid graph accepted");rejected++;};
 reject(1,{1},{0},0);reject(2,{0,1,0,0},{0,0},0);reject(1,{0},{L(1)<<60},0);reject(1,{0},{-(L(1)<<60)},0);reject(1,{0},{0},L(1)<<60);reject(1,{0},{0},std::numeric_limits<L>::min());reject(-1,{}, {},0);reject(20001,{}, {},0);
 // Direct adversarial residual checks on a small network. Fresh solved state per mutation.
 for(int mode=0;mode<6;mode++){Flow g(4,4);g.add(2,0,3);g.add(0,1,2,true);g.add(1,3,3);L v=g.solve(2,3);need(v==2,"fixture flow");
  if(mode==0)g.g[0][0].cap=-1; // negative residual
  if(mode==1)g.g[0][0].rev=999; // invalid reverse link
  if(mode==2)g.g[0][0].cap++; // pair sum broken
  if(mode==3){auto &e=g.g[0][0];auto &r=g.g[e.to][e.rev];e.cap--;r.cap++;} // conservation broken
  if(mode==4)g.level[3]=0; // sink in source side
  if(mode==5)v++; // forged flow value
  bool fail=false;try{g.check(2,3,v);}catch(const std::exception&){fail=true;}need(fail,"corrupt flow accepted");rejected++;
 }
 std::cout<<"{\"exhaustive_systems\":"<<exhaustive<<",\"total_systems\":"<<C.systems<<",\"cut_assignments\":"<<C.cuts<<",\"sign_assignments\":"<<C.signs<<",\"nonzero_labels\":"<<C.labels<<",\"labelled_systems\":"<<C.labelled_systems<<",\"nonexact_roofs\":"<<C.nonexact_roofs<<",\"optimal_cut_ties\":"<<C.optimal_cut_ties<<",\"large_budget_systems\":"<<C.large<<",\"negative_controls\":"<<rejected<<"}\n";
}
