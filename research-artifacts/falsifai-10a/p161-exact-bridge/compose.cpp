// P161 normalized triangular-matrix composition. Category C; no native receipt.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using I=__int128_t; using W=int64_t;
constexpr W Q=W(1)<<62, D=1000000000000000000LL;
const W pnum[]={905584516072086912,-94307569650161744,-111168179293,13405989785,-2401055888,33012549106092,-38422310862276,1991584087118,4711195676549,-6083461719725,-1575636525505,3402657556713,779846481598,-2177471765919,-994401848068,1273549886305,1312720007133,-264260586618,-1157324181337,-564475665957,490394659680,816946402331,278529196072,-406973639947,-576551445385,-189865427162,307646692112,479793211415,245570799093,-143539011294,-368503818515,-289510461214,-6789097531,256600356633,327048605877,183331062136,-57778452236,-237355254001,-256294774267,-122801312368,69961827162,209123638591,226132831841,125879961313,-27276174698,-151083353426,-188618429003,-131845482337,-18017964360,94314082799,154952407531,143049414450,71829808285,-22043013226,-97207162716,-125246153822,-100264413104,-37993739039,33395103298,85807047215,101761073234,79368761590,30866470865,-23697694361,-64587310888,-79182618148,-65342086216,-30733312493,11005196101,45511534070,62435272567,58222212684,36365781552,5428761829,-24221800878,-43782097851,-48453801750,-38370129006,-17952879272,5887781332,26029151720};
static_assert(sizeof(pnum)/sizeof(*pnum)==81);
I ab(I x){return x<0?-x:x;}
void check(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
W narrow(I a){check(a>=std::numeric_limits<W>::min() && a<=std::numeric_limits<W>::max(),"narrow");return W(a);}
I rnd(I x,I den){check(den>0,"den");I a=x/den,r=x%den;if(2*ab(r)>=den)a+=(x<0?-1:1);return a;}
std::string dec(I v){bool neg=v<0;v=ab(v);std::string s;do{s.push_back(char('0'+v%10));v/=10;}while(v);if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
int main(){try{
  int n;int count;check(bool(std::cin>>n>>count),"header");check(n>=1&&n<=1401&&(n&1),"degree");
  int cap=(n+1)*(n+3)/4;check(count>=0&&count<=cap,"count");
  std::vector<std::vector<W>> a(n+1);std::vector<std::vector<bool>> seen(n+1);
  for(int j=0;j<=n;++j){a[j].resize(n-j+1);seen[j].resize(n-j+1);}
  I mass=0;for(int k=0;k<count;++k){int j,d;W v;check(bool(std::cin>>j>>d>>v),"row");check(j>=0&&j<=n&&d>=0&&d<=n-j&&((j+d)&1),"triangle/parity");check(!seen[j][d],"duplicate");seen[j][d]=true;mass+=ab(I(v));check(2*mass<=3*I(Q),"matrix mass");a[j][d]=v;}
  std::string extra;check(!(std::cin>>extra),"trailing");
  I pm=0,qm=0;std::vector<W> p(81);for(int k=0;k<81;++k){pm+=ab(I(pnum[k]));p[k]=narrow(rnd(I(pnum[k])*Q,D));qm+=ab(I(p[k]));}
  check(pm==999998991214846427LL&&pm<D&&qm<=Q,"P mass");
  std::vector<W> h;I peak=0;int rounds=0;
  for(int j=n;j>=0;--j){int lim=n-j, parity=1-(j&1);std::vector<W> out(lim+1);I norm=0;
    for(int d=parity;d<=lim;d+=2){I t=I(a[j][d])*Q;if(d&1)t=-t;
      for(int k=0;k<81&&2*k+1<=d;++k){int hidx=d-(2*k+1);if(hidx<int(h.size()))t+=I(p[k])*h[hidx];}
      out[d]=narrow(rnd(t,Q));norm+=ab(I(out[d]));++rounds;
    }
    check(4*norm<=7*I(Q),"Horner mass");peak=std::max(peak,norm);h.swap(out);
  }
  I head=h[1];for(int d=3;d<=n;d+=2)head-=ab(I(h[d]));
  // Conservative normalized error in Q units: (81/2)*(3/2)*n + rounds/2.
  I err=(243*I(n)+2*I(rounds)+3)/4;
  std::cout<<"n "<<n<<"\nQ "<<Q<<"\nmatrix_mass "<<dec(mass)<<"\nP_mass "<<dec(qm)<<"\npeak "<<dec(peak)<<"\nrounds "<<rounds<<"\nerror_Q "<<dec(err)<<"\nhead_Q "<<dec(head)<<"\nhead_lower_Q "<<dec(head-err)<<"\ncoefficients";for(int d=1;d<=n;d+=2)std::cout<<' '<<h[d];std::cout<<'\n';
 }catch(const std::exception& e){std::cerr<<"REJECT "<<e.what()<<'\n';return 2;}}
