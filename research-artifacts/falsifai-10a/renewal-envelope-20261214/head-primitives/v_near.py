"""Fresh source-linked positive-frequency V primitive; not complete head replay."""
import argparse, decimal as d, hashlib, json, math, struct, time
from fractions import Fraction as Q
from pathlib import Path
P=argparse.ArgumentParser();P.add_argument('physical');P.add_argument('out');P.add_argument('--transcribed-subset',action='store_true');P.add_argument('--first',type=int,default=1);P.add_argument('--last',type=int,default=1408);P.add_argument('--precision',type=int,default=80);A=P.parse_args()
N,F,L,M=1603,1408,40,60
if not(1<=A.first<=A.last<=F and 64<=A.precision<=180):raise ValueError('range')
raw=Path(A.physical).read_bytes();blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
if not A.transcribed_subset and blob!='047483ec8440c8ce7e9f420874a43bdddf065df3':raise ValueError('source blob')
p=json.loads(raw);outer=p['outer_profile'];source_projection=[(z['amplitude'],z['frequency']) for z in outer]
D=d.Decimal;C=d.Context(prec=A.precision,Emin=-999999,Emax=999999);Dn=C.copy();Dn.rounding=d.ROUND_FLOOR;Up=C.copy();Up.rounding=d.ROUND_CEILING
zero=(D(0),D(0));one=(D(1),D(1))
def qi(q):
 q=Q(q);return Dn.divide(D(q.numerator),D(q.denominator)),Up.divide(D(q.numerator),D(q.denominator))
def add(a,b):return Dn.add(a[0],b[0]),Up.add(a[1],b[1])
def neg(a):return a[1].copy_negate(),a[0].copy_negate()
def mul(a,b):
 if a[0]>=0:
  if b[0]>=0:return Dn.multiply(a[0],b[0]),Up.multiply(a[1],b[1])
  if b[1]<=0:return Dn.multiply(a[1],b[0]),Up.multiply(a[0],b[1])
  return Dn.multiply(a[1],b[0]),Up.multiply(a[1],b[1])
 if a[1]<=0:return mul(neg(a),neg(b))
 if b[0]>=0:return Dn.multiply(a[0],b[1]),Up.multiply(a[1],b[1])
 if b[1]<=0:return mul(neg(a),neg(b))
 return min(Dn.multiply(a[0],b[1]),Dn.multiply(a[1],b[0])),max(Up.multiply(a[0],b[0]),Up.multiply(a[1],b[1]))
def div(a,b):
 if b[0]<=0:raise ValueError('nonpositive divisor')
 return Dn.divide(a[0],b[1] if a[0]>=0 else b[0]),Up.divide(a[1],b[0] if a[1]>=0 else b[1])
def sqr(a):
 if a[0]>=0:return Dn.multiply(a[0],a[0]),Up.multiply(a[1],a[1])
 if a[1]<=0:return sqr(neg(a))
 return D(0),max(Up.multiply(a[0],a[0]),Up.multiply(a[1],a[1]))
def sqrt(a):
 if a[0]<0:raise ValueError('sqrt')
 return C.next_minus(C.sqrt(a[0])),C.next_plus(C.sqrt(a[1]))
def exp(a):return C.next_minus(C.exp(a[0])),C.next_plus(C.exp(a[1]))
def at(q):
 a=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(180)),Q(0));return a,a+Q(1,361*q**361)
a,b=at(5);c,e=at(239);pi=(qi(16*a-4*e)[0],qi(16*b-4*c)[1]);delta=div(mul(qi(2),pi),qi(L));phi0=div(one,sqrt(mul(qi(2),pi)));half=qi(Q(1,2));sqrtj=[zero]+[sqrt(qi(j)) for j in range(1,N+1)]
def phi(x):return mul(phi0,exp(neg(mul(sqr(x),half))))
terms={};B=Q(0)
for z in outer:
 f=Q(z['frequency'])/2;c=Q(z['amplitude'])/2
 if f.denominator!=1 or f<=0 or int(f) in terms:raise ValueError('outer terms')
 k=int(f);terms[k]=c;terms[-k]=-c;B+=2*abs(c)
s=max(terms);den=math.lcm(*(x.denominator for x in terms.values()));base=[int(den*terms.get(k-s,Q(0))) for k in range(2*s+1)]
if not (B<1 and s==10 and den==20000000000):raise ValueError('unexpected profile')
# Independently check the uniform discarded-shift bound using integer arithmetic.
E=1744;bc=math.ceil(80*B);num=3**6400*80**(2*(N-1))*3**(2*bc);denom=8**6400*math.factorial(N)
if not (num << (2*E)) < denom:raise ValueError('far-shift guard')
err=qi(Q(1,1<<E))[1];erriv=(err.copy_negate(),err)
# Every near shift is in {0,1,2,3}; this follows from 0<u<=221.2.
if not mul(delta,qi(F))[1]<D('221.2'):raise ValueError('frequency range')
near=range(4);coef={h:[] for h in near};cur=[1]
for m in range(1,M+1):
 nxt=[0]*(len(cur)+2*s)
 for i,x in enumerate(cur):
  if x:
   for j,y in enumerate(base):nxt[i+j]+=x*y
 cur=nxt;denm=den**m*math.factorial(m)
 for h in near:coef[h].append(qi(Q(cur[h+s*m],denm)))

def pair64(a):
 lo,hi=map(float,a)
 if not math.isfinite(lo) or not math.isfinite(hi):raise ValueError('nonfinite')
 if D.from_float(lo)>a[0]:lo=math.nextafter(lo,-math.inf)
 if D.from_float(hi)<a[1]:hi=math.nextafter(hi,math.inf)
 if not D.from_float(lo)<=a[0]<=a[1]<=D.from_float(hi):raise ValueError('conversion')
 # Canonicalize signed zeros for cross-host byte identity.
 return (lo if lo else 0.0),(hi if hi else 0.0)

def row(n):
 u=mul(delta,qi(n));g=phi(u);v0=div(g,u);zs=[u];vs=[g];included=[]
 for h in near:
  x=add(u,qi(-80*h))
  if x[0]>=80 or x[1]<=-80:continue
  pol=zero
  for q in reversed(coef[h]):pol=add(mul(pol,x),q)
  w=mul(phi(x),pol);v0=add(v0,w);zs.append(x);vs.append(mul(w,x));included.append(h)
 out=[pair64(add(v0,erriv))]
 for j in range(1,N+1):
  total=zero
  for a in vs:total=add(total,a)
  out.append(pair64(add(total,erriv)))
  if j<N:vs=[div(mul(v,x),sqrtj[j+1]) for v,x in zip(vs,zs)]
 return out,included
out=Path(A.out);out.mkdir(parents=True,exist_ok=True);t0=time.monotonic();manifest=[];h=hashlib.sha256();sh=hashlib.sha256();start=A.first;counts={};samples={};max_width=0.;fpath=out/'V_intervals_le64.bin';f=fpath.open('wb')
for n in range(A.first,A.last+1):
 vals,inc=row(n);counts[str(len(inc))]=counts.get(str(len(inc)),0)+1
 if n in [1,255,509,510,511,1018,1019,1408]:samples[str(n)]={'near':inc,'values':{str(j):[x.hex() for x in vals[j]] for j in [0,1,2,3,7,101,801,1603]}}
 data=struct.pack('<'+'d'*(2*(N+1)),*(x for ab in vals for x in ab));f.write(data);h.update(data);sh.update(data);max_width=max(max_width,max(b-a for a,b in vals))
 if (n-start+1)>=64 or n==A.last:
  f.flush();manifest.append({'first':start,'last':n,'sha256':sh.hexdigest()});print(json.dumps({'completed':n,'sha256':sh.hexdigest(),'elapsed':round(time.monotonic()-t0,2)}),flush=True);start=n+1;sh=hashlib.sha256()
f.close();result={'status':'completed','range':[A.first,A.last],'N':N,'F':F,'precision':A.precision,'source_blob':blob,'source_projection':source_projection,'transcribed_subset':A.transcribed_subset,'far_exponent':E,'near_count':counts,'interval_count':(A.last-A.first+1)*(N+1),'binary_bytes':fpath.stat().st_size,'binary_sha256':h.hexdigest(),'max_width_binary64':max_width.hex(),'shards':manifest,'samples':samples,'wall_seconds':time.monotonic()-t0};(out/'manifest.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('shards','samples','source_projection')},indent=2),flush=True)
