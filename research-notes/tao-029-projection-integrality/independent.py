from fractions import Fraction as F
import json
T=F(667,2000); A=F(25,72); B=F(56,5); U=F(6,7); C=F(3,8)*T-F(1,3); R=F(27,14); Z=F(36,5)
assert A*(Z-F(9,2))**2>R and U+C*F(9,2)<0
stack=[(k,max(F(9,2),k*T),(k+1)*T,0) for k in range(18) if (k+1)*T>F(9,2)]
leaves=nodes=0;minmargin=F(100);depth=0
while stack:
 k,l,h,d=stack.pop();nodes+=1
 r,s=l-k*T,h-k*T
 h_upper=U+C*l-F(3,8)*min(r*(T-r),s*(T-s))
 assert h_upper<0 and h<Z
 lower=A*(Z-h)**2+B*h_upper*h_upper-R
 if lower>0:
  leaves+=1;minmargin=min(minmargin,lower);depth=max(depth,d)
 else:
  assert d<30; m=(l+h)/2;stack.extend([(k,l,m,d+1),(k,m,h,d+1)])
print(json.dumps({'nodes':nodes,'leaves':leaves,'minimum_margin':str(minmargin),'max_depth':depth},indent=2))
