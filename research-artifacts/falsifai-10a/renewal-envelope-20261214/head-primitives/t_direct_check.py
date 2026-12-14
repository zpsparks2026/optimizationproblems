import decimal as d, math, json, sys, hashlib
from fractions import Fraction as Q
D=d.Decimal
C=d.Context(prec=120,Emin=-999999,Emax=999999)
L=C.copy(); L.rounding=d.ROUND_FLOOR
U=C.copy(); U.rounding=d.ROUND_CEILING
S=1<<180
zero=(D(0),D(0)); one=(D(1),D(1))
def qi(x):
 q=Q(x); return L.divide(D(q.numerator),D(q.denominator)),U.divide(D(q.numerator),D(q.denominator))
def add(a,b):return L.add(a[0],b[0]),U.add(a[1],b[1])
def mul(a,b):return min(L.multiply(x,y) for x in a for y in b),max(U.multiply(x,y) for x in a for y in b)
def div(a,b):
 if b[0]<=0:raise ValueError('divisor')
 return min(L.divide(x,y) for x in a for y in b),max(U.divide(x,y) for x in a for y in b)
def sqrt(a):
 if a[0]<0:raise ValueError('sqrt')
 return C.next_minus(C.sqrt(a[0])),C.next_plus(C.sqrt(a[1]))
def exp(a):return C.next_minus(C.exp(a[0])),C.next_plus(C.exp(a[1]))
def neg(a):return a[1].copy_negate(),a[0].copy_negate()
def power(a,k):
 # independent exponentiation by squaring, with interval operations
 z=one
 while k:
  if k&1:z=mul(z,a)
  k//=2
  if k:a=mul(a,a)
 return z
def at(q):
 s=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(180)),Q(0));return s,s+Q(1,361*q**361)
def quant(a):
 def roundq(x):
  y=Q(x)*S+Q(1,2);return y.numerator//y.denominator
 a,b=map(roundq,a)
 if a!=b:raise ValueError('ambiguous quantization')
 return a
p=json.load(open(sys.argv[1])); a,b=at(5); c,e=at(239); pi=(qi(16*a-4*e)[0],qi(16*b-4*c)[1]);delta=div(sqrt(mul(qi(2),pi)),qi(40));
ell=qi(p['linear']); ws=[qi(Q(p['frequency_step'])*(i+1)) for i in range(14)]; cs=[qi(x) for x in p['sine_coefficients']];es=[exp(neg(div(mul(w,w),qi(2)))) for w in ws];out=[]; maxw=D(0)
for k in range(1,1604,2):
 sf=sqrt(qi(math.factorial(k))); acc=zero
 for w,c,e in zip(ws,cs,es):acc=add(acc,mul(mul(c,power(w,k)),e))
 acc=div(acc,sf)
 if k==1:acc=add(acc,ell)
 t=mul(acc,delta);maxw=max(maxw,U.subtract(t[1],t[0]));out.append(quant(t))
# Canonical text is the exact integer sequence in degree order.
raw='\n'.join(map(str,out)).encode();
print(json.dumps({'count':len(out),'nonzero':sum(x!=0 for x in out),'max_width':str(maxw),'sha256':hashlib.sha256(raw).hexdigest(),'fingerprints':[str(sum((i+1)*x for i,x in enumerate(out))%((1<<127)-1)),str(sum((i+1)**3*x for i,x in enumerate(out))%((1<<89)-1))]},indent=2))
