#include <bits/stdc++.h>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;using Z=boost::multiprecision::cpp_int;using L=long long;
const L B=1000000000000000000LL;
using M=vector<vector<Z>>;
// Fraction-free Bareiss with row pivoting; exact and independent of coefficient expansion.
Z det(M a){int n=a.size();if(n==0)return 1;Z prev=1;int sign=1;for(int k=0;k<n-1;k++){int r=k;while(r<n&&a[r][k]==0)r++;if(r==n)return 0;if(r!=k){swap(a[r],a[k]);sign=-sign;}Z pivot=a[k][k];for(int i=k+1;i<n;i++)for(int j=k+1;j<n;j++){Z z=a[i][j]*pivot-a[i][k]*a[k][j];if(k){assert(z%prev==0);z/=prev;}a[i][j]=z;}for(int i=k+1;i<n;i++)a[i][k]=0;prev=pivot;}return a[n-1][n-1]*sign;}
M cut(const M&a,int r,int c){int n=a.size();M b;for(int i=0;i<n;i++)if(i!=r){vector<Z> v;for(int j=0;j<n;j++)if(j!=c)v.push_back(a[i][j]);b.push_back(v);}return b;}
bool bad(const M&a){if(det(a)>=0)return false;int n=a.size();for(int i=0;i<n;i++)for(int j=0;j<n;j++){Z z=det(cut(a,i,j));if((i+j)%2)z=-z;if(z<0)return false;}return true;}
using Box=array<array<int,2>,6>;
const int X[]={0,0,0,1,1,2},Y[]={1,2,3,2,3,3};
bool feasible(const Box&b,int opened){for(int s=0;s<8;s++){M a(4,vector<Z>(4));for(int i=0;i<4;i++)a[i][i]=Z(B)*10000;for(int e=0;e<6;e++){bool same=((s>>X[e]^s>>Y[e])&1)==0;int ep=same?1:0;int v=same?b[e][1]:-b[e][0];a[X[e]][Y[e]]=a[Y[e]][X[e]]=Z(B)*v-((opened>>(2*e+ep)&1)&&b[e][0]!=b[e][1]);}for(int i=0;i<4;i++)if(bad(cut(a,i,i)))return false;if(bad(a))return false;}return true;}
int main(){int k;long long count=0,nfalse=0,unique=false;set<Box> boxes;map<int,int> forced_hist;while(cin>>k){int m[6];for(int &x:m)cin>>x;Box b;for(auto &e:b)cin>>e[0]>>e[1];int expect;cin>>expect;bool actual=feasible(b,4095);assert(actual==bool(expect));count++;if(!actual){nfalse++;boxes.insert(b);int forced=0;for(int p=0;p<12;p++)if(!feasible(b,1<<p))forced|=1<<p;assert(forced);forced_hist[forced]++;cout<<k;for(auto x:m)cout<<' '<<x;for(auto e:b)cout<<' '<<e[0]<<' '<<e[1];cout<<' '<<forced<<'\n';// one explicit no-forced pattern control
assert(feasible(b,4095^forced));}}
cerr<<"verified "<<count<<" strict failures "<<nfalse<<" distinct interval boxes "<<boxes.size()<<'\n';for(auto [m,n]:forced_hist)cerr<<"forced mask "<<m<<" count "<<n<<'\n';}
