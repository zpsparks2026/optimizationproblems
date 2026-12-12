from fractions import Fraction as F
from math import prod
import json
J=32768; D=1024; eta=1-F(1,2**30); beta=F(53,125); A=F(503,125)
# exact positive atanh series and directed remainder (argument <1/2)
def logs(x):
 z=(x-1)/(x+1); assert 0<=z<=F(1,2)
 s=2*sum(z**(2*i+1)/(2*i+1) for i in range(60))
 return s,s+2*z**121/(121*(1-z*z))
l2,u2=logs(F(2)); lA,uA=logs(A/3)
# count words avoiding 000,1111 by final run lengths
c={(0,1):1,(1,1):1}
for i in range(1,68):
 d={}
 for (b,k),v in c.items():
  for bb in [0,1]:
   kk=k+1 if b==bb else 1
   if kk<=(2 if bb==0 else 3):d[bb,kk]=d.get((bb,kk),0)+v
 c=d
C=sum(c.values()); assert C==24589469950191200
assert uA/l2+A*C/2**69<beta
assert (2**178)**1 < 3**125 # 1+beta =178/125
# inherited charges from G073: 1, 91/50, 123/50,29/10; exact independent bound below
kappa=[F(1),2*F(D,D-1),4*F(D,D-1)**2,6*F(D**2,(D-1)*(D-2))]
charges=[F(1),F(91,50),F(123,50),F(29,10)]
for r,t,a in [(2,F(87169,100000),1),(3,F(93265,100000),3),(4,F(96232,100000),6)]:
 Z=sum(t**((2*w-1)**2) for w in range(-a,a+2)); assert 1<Z
 # split Z into 2^k times residual in [1,2); use directed logs
 k=0
 while Z>=2:Z/=2;k+=1
 _,lz=logs(Z); _,lt=logs(1/t)
 assert k+(lz+sum(kappa[:r])*lt)/l2<charges[r-1]
# slabs: tighter height 1+817/200 = 1017/200; shift r3/r4 boundary from 4.5 to 4.536
slabs=[(F(1),F(5,2)),(F(5,2),F(19,5)),(F(19,5),F(567,125)),(F(567,125),F(1017,200))]
# check lower height guard, cell count and trimming at J, monotonic for larger j
for r,(lo,hi) in enumerate(slabs,1):
 if r>=2: assert (lo-r)*J>=2*r+1
ell_hi=(slabs[-1][1]*(J+1)+6)*F(12,19)+1
assert 3*(ell_hi+1)<128*J
assert 3*D*128*J*2**30<2**J
margins=[]
for r,(lo,hi) in enumerate(slabs,1):
 F_r=prod(1+2**(s+6)*D**(s+1) for s in range(r-1)); ceil_log=(F_r-1).bit_length()
 for p in sorted({lo,hi}|({F(r+1)} if lo<=r+1<=hi else set())):
  L=J-24 if r==1 else min(r,p-1)*J-r*24-ceil_log-(2*r+1) # one extra bit vs exact 1+log2(128J)=23
  U=beta/eta*charges[r-1]*((p*(J+1)+6)*F(12,19)+1)
  assert L>U
  margins.append((r,str(p),str((L-U).numerator//(L-U).denominator)))
print(json.dumps({'A':str(A),'beta':str(beta),'odd_period_cut':J,'height_exponent':str(slabs[-1][1]),'parity_count':C,'checks':len(margins),'margins':margins,'minimum_margin':min(int(x[2]) for x in margins)},indent=2))
