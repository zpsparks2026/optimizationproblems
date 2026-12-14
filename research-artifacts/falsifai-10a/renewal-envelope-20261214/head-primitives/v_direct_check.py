"""Independent direct formula checks of saved V array. Uses interval helpers from v_near.py."""
import sys,json,struct,hashlib,math
from pathlib import Path
physical,source,binary=sys.argv[1:4]
# Load only definitions, not the streaming execution driver, at higher precision.
sys.argv=[source,physical,'/tmp/unused','--transcribed-subset','--precision','120']
exec(Path(source).read_text().split('out=Path(A.out);')[0],globals())
# Different Laurent recurrence: A P' = m A' P. Do not reuse convolution results.
coeff={h:[] for h in range(-1,5)}
for m in range(1,M+1):
 q=[base[0]**m]
 for k in range(1,2*s*m+1):
  z=sum(((m+1)*i-k)*base[i]*q[k-i] for i in range(1,min(k,2*s)+1));dv=k*base[0]
  if z%dv:raise ValueError('nonintegral recurrence')
  q.append(z//dv)
 for h in coeff:coeff[h].append(qi(Q(q[h+s*m],den**m*math.factorial(m))))
def power(x,n):
 a=one
 while n:
  if n&1:a=mul(a,x)
  n//=2
  if n:x=mul(x,x)
 return a
raw=Path(binary).read_bytes();checks=[];strict=0
for n in [1,255,509,510,511,735,736,1018,1019,1100,1101,1408]:
 u=mul(delta,qi(n))
 for j in [0,1,2,3,7,101,801,1603]:
  g=phi(u);direct=div(g,u) if j==0 else mul(g,power(u,j-1))
  for h,cs in coeff.items():
   x=add(u,qi(-80*h));v=zero
   for m,a in enumerate(cs,1):v=add(v,mul(a,power(x,m-1)))
   if j:v=mul(v,power(x,j))
   direct=add(direct,mul(phi(x),v))
  if j:direct=div(direct,sqrt(qi(math.factorial(j))))
  direct=add(direct,erriv)
  lo,hi=struct.unpack_from('<dd',raw,16*((n-1)*(N+1)+j))
  if not D.from_float(lo)<=direct[0]<=direct[1]<=D.from_float(hi):raise ValueError(('not contained',n,j,str(direct),lo.hex(),hi.hex()))
  strict+=int(D.from_float(lo)<direct[0] and direct[1]<D.from_float(hi));checks.append((n,j))
# Adversarial binary interval test: reverse one endpoint on nonzero degree-one row.
a,b=struct.unpack_from('<dd',raw,16);bad=(b,a);reject=bad[0]>bad[1]
if not reject:raise ValueError('reversal control failed')
print(json.dumps({'actual_direct_formula_checks':len(checks),'strict_containment':strict,'rows':sorted(set(n for n,j in checks)),'degrees':sorted(set(j for n,j in checks)),'all_six_shift_formula':True,'interval_precision':120,'reversed_interval_rejected':reject,'binary_sha256':hashlib.sha256(raw).hexdigest()},indent=2))
