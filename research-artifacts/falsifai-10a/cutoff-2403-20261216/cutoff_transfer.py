"""Conditional exact transfer; no third-party data included.
Usage: python cutoff_transfer.py PATH_TO_PINNED_NIGHTFALL_ZIP
       python cutoff_transfer.py --derived-summary (arithmetic only)
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import json,sys,re
ZIP_SHA='612db00aed706e072c4dd32fa3c6731468e685a0fdc9923a73c277e260e751c2'
HEAD_SHA='0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203'
E=Q(1,10**15); SCALE=10**18
DERIVED=(882635364578688691,882668270481156368,882668270535483025,(114778703155,38789597740,14178872345,5039526542,31602808272111,731093334),101675028)
def require(cond,msg):
 if not cond:raise ValueError(msg)
def dy(s):
 m=re.fullmatch(r'(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-]?\d+)',s,re.I);require(m is not None,'dyadic')
 f=m[3] or '';return (-1 if m[1] else 1)*int(m[2]+f,16)*Q(2)**(int(m[4])-4*len(f))
def ceil(q):return -((-q.numerator)//q.denominator)
def floor(q):return q.numerator//q.denominator
def summarize(obj):
 require(obj['N']==2403 and obj['F']==1792,'cutoffs')
 a=[tuple(map(dy,z)) for z in obj['coefficients_hex']];require(len(a)==2404,'length')
 require(all(l<=u and (i%2 or l==u==0) for i,(l,u) in enumerate(a)),'interval/parity')
 h=a[1][0]-sum(max(abs(l),abs(u)) for l,u in a[3::2])-E
 neg=tuple(floor((-a[k][1]-E)*SCALE) for k in range(3,14,2))
 require(min(neg)>0,'cancellation sign')
 return floor(h*SCALE),floor((a[1][0]-E)*SCALE),ceil((a[1][1]+E)*SCALE),neg,ceil(sum(u-l for l,u in a[1::2])*SCALE)
def archive_summary(path):
 require(sha256(Path(path).read_bytes()).hexdigest()==ZIP_SHA,'archive SHA256')
 with ZipFile(path) as z:
  names=[n for n in z.namelist() if not n.endswith('/')];mapping={Path(n).name:n for n in names};require(len(mapping)==len(names),'duplicate names')
  require(z.testzip() is None,'ZIP CRC')
  for line in z.read(mapping['SHA256SUMS.txt']).decode().splitlines():
   h,f=line.split();require(sha256(z.read(mapping[f])).hexdigest()==h,'manifest '+f)
  raw=z.read(mapping['head_2403.json']);require(sha256(raw).hexdigest()==HEAD_SHA,'head SHA256')
  return summarize(json.loads(raw))
def atan_bounds(x,n=64):
 require(0<x<1 and n%2==0,'atan domain')
 a=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0));return a,a+x**(2*n+1)/Q(2*n+1)
def arc_bounds(r,n=192):
 require(0<r<1,'arcsin domain')
 def term(j):return Q(comb(2*j,j),4**j*(2*j+1))*r**(2*j+1)
 a=sum((term(j) for j in range(n)),Q(0));return a,a+term(n)/(1-r*r)
def fmt(q,direction):
 with localcontext() as c:
  c.prec=32;c.rounding=direction;return str(Decimal(q.numerator)/Decimal(q.denominator))
def tail_upper(C,N=2403,scale=SCALE):
 require(C>0 and N>0 and N%2==1,'tail domain')
 q=C*C*scale*scale/(14*(N+1)**7);z=isqrt(q.numerator//q.denominator)+1
 require(z*z>q and (z-1)**2<=q,'tail rounding');return Q(z,scale)
def calculate(summary,C,s=Q(159,50),p=Q(8183,10**10),cancellations=True):
 head,linear_l,linear_u,A,_=summary;g=Q(head,SCALE)-tail_upper(C)
 require(s>1 and 0<=p<1 and g>0 and 0<linear_l<=linear_u and min(A)>=0,'domain')
 al,au=atan_bounds(Q(1,5));bl,bu=atan_bounds(Q(1,239));pil,piu=16*al-4*bu,16*au-4*bl
 r=s*s/(1+s*s);lam=(1+s*s)/2;ll,lu=arc_bounds(r);al,au=atan_bounds(1/s)
 b_l,b_u=2*al/piu,2*au/pil;c0l,c0u=b_l*b_l,b_u*b_u;cl,cu=2*ll/piu+2*b_l-1,2*lu/pil+2*b_u-1
 require(0<c0l<=c0u<cl<=cu<1,'continuation')
 xl=((1-p)*Q(linear_l,SCALE)+p*r)/(1-p*c0l);xu=((1-p)*Q(linear_u,SCALE)+p*r)/(1-p*c0u)
 require(0<xl<=xu,'linear')
 M=Q(0)
 for j,a in enumerate(A,1):
  B=sum((Q((-1)**k*factorial(2*j-1)*factorial(j-1-k),2**k*factorial(k)*factorial(2*j-1-2*k))/lam**(j-1-k) for k in range(j)),Q(0))
  Cj=s*s*B*B/(piu*piu*lam*lam*factorial(2*j));Lj=Q(comb(2*j,j),4**j*(2*j+1))*r**(2*j+1)
  if cancellations:M+=min((1-p)*Q(a,SCALE),p*(Lj+xl*Cj))
 num=(1-p)*g+p*(2*r-lu-2*xu*(cu-c0l))+2*M;require(num>0,'numerator')
 w=num/(1-p*cl);return g,w,piu/(2*w)
def main():
 require(len(sys.argv)==2,'provide pinned ZIP or --derived-summary')
 mode=sys.argv[1];summary=DERIVED if mode=='--derived-summary' else archive_summary(mode);require(summary==DERIVED,'summary differs')
 c=Q(847012311,1024);h=Q(823827);g,w,k=calculate(summary,c);gh,wh,kh=calculate(summary,h);_,_,kb=calculate(summary,c,s=Q(3),p=Q(834,10**9))
 t=Q('1.7796665145');th=Q('1.779666512');require(k<t<kb and kh<th,'target')
 tests={'no_renewal':calculate(summary,c,p=Q(0))[2]>=t,'no_cancellation':calculate(summary,c,cancellations=False)[2]>=t,'overtight':k>=Q('1.779666514'),'hybrid_overtight':kh>=Q('1.779666511'),'original_cap_not_hybrid':k>=th,'gu_parameters_not_new_target':kb>=t,'head_decrease':calculate((summary[0]-10**10,*summary[1:]),c)[2]>=t}
 require(all(tests.values()),'controls')
 print(json.dumps({'scope':'conditional exact transfer; not physical regeneration','mode':mode if mode=='--derived-summary' else 'pinned_zip','original_cap':{'tail_upper':fmt(tail_upper(c),ROUND_CEILING),'g_lower':fmt(g,ROUND_FLOOR),'W_lower':fmt(w,ROUND_FLOOR),'K_upper':fmt(k,ROUND_CEILING),'target':str(t)},'hybrid_cap':{'tail_upper':fmt(tail_upper(h),ROUND_CEILING),'g_lower':fmt(gh,ROUND_FLOOR),'W_lower':fmt(wh,ROUND_FLOOR),'K_upper':fmt(kh,ROUND_CEILING),'target':str(th)},'same_arithmetic_Gu_params_K_upper':fmt(kb,ROUND_CEILING),'controls':tests},indent=2))
if __name__=='__main__':main()
