#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <stdexcept>
#include <cstdint>
using namespace std;
constexpr int Q=2187;
int main(int argc,char**argv){
 if(argc!=3) return 2;
 int k=stoi(argv[1]); if(k<0||k>2) return 2;
 ifstream in(argv[2]); if(!in) return 2;
 vector<pair<int,int>> V;
 if(k==0){string s;while(getline(in,s)){if(!s.empty()) return 2;V.emplace_back(0,0);}}
 else{string s;while(getline(in,s)){istringstream row(s);int a,b=0;string extra;if(!(row>>a)||(k==2&&!(row>>b))||(row>>extra))return 2;if(a<0||a>=Q||b<0||b>=Q)return 2;V.emplace_back(a,b);}}
 if(V.empty())return 2;
 vector<uint8_t> seen(Q*Q,0);
 for(auto [a,b]:V){if(seen[a*Q+b])return 3;seen[a*Q+b]=1;}
 vector<uint16_t> neg(Q*Q);
 for(int a=0;a<Q;a++)for(int b=0;b<Q;b++){int x=a,y=b,z=0,p=1;for(int j=0;j<7;j++){z+=((6-x%3-y%3)%3)*p;p*=3;x/=3;y/=3;}neg[a*Q+b]=z;}
 uint64_t checked=0;
 for(size_t i=0;i<V.size();i++)for(size_t j=0;j<i;j++){
   auto [a,b]=V[i];auto [c,d]=V[j];
   if(seen[neg[a*Q+c]*Q+neg[b*Q+d]]){cerr<<"nontrivial zero-sum triple\n";return 4;}checked++;
 }
 cout<<"{\"slots\":"<<k<<",\"points\":"<<V.size()<<",\"distinct_pairs\":"<<checked<<",\"cap\":true}\n";
}
