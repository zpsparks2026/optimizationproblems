from fractions import Fraction as F
from math import floor,ceil
import csv,sys
# directed elementary logarithm; no external data
S=1<<160

def unit(x):
 assert 1<=x<=2
 y=(x-1)/(x+1);p=y;z=0
 for j in range(90):z+=floor(2*S*p/(2*j+1));p*=y*y
 assert 2*S*p/(181*(1-y*y))<1
 return F(z,S),F(z+91,S)
L,H=unit(F(2))
assert L*F(1442695040890,10**12)>1
assert 2*F(1,3)**65/(65*(1-F(1,9)))*2**60<1
assert 2*F(1,65537)**5/(5*(1-F(1,65537)**2))*2**60<1

def lg(x):
 assert x>0
 e=x.numerator.bit_length()-x.denominator.bit_length();y=x/F(2)**e
 if y<1:y*=2;e-=1
 l,h=unit(y);return e+l/H,e+h/L
# secular derivative strictly decreases after multiplying by 1225-t:
# (1225-t) * f'/f = 13*1225/t + 14*1200/(t-25) + 14*1176/(t-49) -14.
def s(t):return F(13*1225,t)+F(14*1200,t-25)+F(14*1176,t-49)-14
U=[]
for a,b in ((0,25),(25,49)):
 lo=F(a)+F(1,1<<20);hi=F(b)-F(1,1<<20);assert s(lo)>0>s(hi)
 for _ in range(96):
  mid=(lo+hi)/2
  if s(mid)>0:lo=mid
  else:hi=mid
 assert s(lo)>0>=s(hi)
 u=13*lg(hi)[1]+14*lg(max(abs(lo-25),abs(hi-25)))[1]+14*lg(49-lo)[1]-27*lg(1225-hi)[0]
 U.append(u)
# Bounds in units of 1e-9 per N, N=27n.
assert max(U)<-F(3880800484*27,10**9)
R=F(24486,1000);T=(35+R)**2
assert R**2<70*28 and (35+R)**4<2**24 and 5*49**2<2**14 and 70-R>1
v=13*lg(T)[1]+14*lg(T-25)[1]+14*lg(T-49)[1]-27*lg(R*(70+R))[0]
assert v<F(6710100019*27,10**9)
# Exact negative fractional-part chambers. Check every break point and affine zero.
fr=lambda x:x-floor(x)
def E(t):return fr(13*t-F(1,2))+2*fr(14*t)-fr(27*t)
cuts={F(0),F(1)}|{F(i,14) for i in range(15)}|{F(i,27) for i in range(28)}|{F(2*i+1,26) for i in range(13)}
neg=[]
for l,r in zip(sorted(cuts),sorted(cuts)[1:]):
 t=(l+r)/2;z=t-E(t)/14
 if z>l:neg.append((l,min(z,r)))
expected=[(F(j,14),F(2*j,27)) for j in range(1,8)]+[(F(2*j-1,26),F(2*j,27)) for j in range(8,14)]
# Split at harmless discontinuity coincidences; verify union exactly.
merged=[]
for l,r in neg:
 if merged and merged[-1][1]==l:merged[-1]=(merged[-1][0],r)
 else:merged.append((l,r))
assert merged==expected,(merged,expected)
for l,r in expected:
 for a,b in zip(sorted(cuts),sorted(cuts)[1:]):
  if l<=a<b<=r:
   t=(a+b)/2;assert E(t)<=14*(t-r)
 for t in cuts:
  if l<t<r:assert E(t)<=14*(t-r)
# Direct independent p-deletion sufficient guard: exact residues and degree ranges.
from math import isqrt
def primerange(a,b):
 return (p for p in range(a,b) if all(p%d for d in range(2,isqrt(p)+1)))
checks=0
for p in primerange(11,2000):
 for n in range(p):
  t=F(n,p)
  if 2*p*E(t)>=-3:continue
  rA,rB,rN=(13*n)%p,(14*n)%p,(27*n)%p
  for j in range(3):
   h=(p-1)//2;end=rA+j+2*rB+p-1-rN
   assert rA+(h-rA)%p>end
   checks+=1
# all rows exact, independent arithmetic and seam detection
rows=list(csv.DictReader(open(sys.argv[1])));front=50_000_000;nu=4054330000;mn=None;drop=0;begins=[]
for r in rows:
 b,n,nat,e,g=[int(r[k]) for k in ('begin','n','nat','E','G')]
 c=F(7+10*n)+F(nat*1442695040890,10**12)
 assert e==floor(F(3880800484*27*n,10**9)-c)-18
 assert g==ceil(F(6710100019*27*n,10**9)+c)+25
 assert b==front and e-1>b and nu*b>=10**9*g
 if begins and nu*begins[-1]<10**9*g:drop+=1
 begins.append(b);front=e-1;z=nu*b-10**9*g;mn=z if mn is None else min(mn,z)
assert len(rows)==5405 and front==200037104 and mn==2800000
assert front*4**4>50914550631
print('PASS rates and 13 negative bands;',checks,'exact deletion controls;',len(rows),'row joins;',drop,'dropped-row seam failures; conditional cap four')
