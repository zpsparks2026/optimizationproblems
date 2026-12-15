"""Author-side interval geometry check of Gu §2.1–2.2 and §8.
No native receipt. Explicit half-turns in central disk; strips via standard chart.
"""
from mpmath import iv
iv.dps=45
R=iv.mpf; Z=iv.mpc; I=Z(0,1); pi=iv.pi
sqrt=iv.sqrt; exp=iv.exp; log=iv.log; sin=iv.sin; cos=iv.cos
conj=lambda z: Z(z.real,-z.imag)
acosh=lambda x:log(x+sqrt(x*x-1)); asinh=lambda x:log(x+sqrt(x*x+1)); atanh=lambda x:log((1+x)/(1-x))/2
sinh=lambda x:(exp(x)-exp(-x))/2; tanh=lambda x:(exp(2*x)-1)/(exp(2*x)+1)
acos=lambda x:iv.atan2(sqrt(1-x*x),x); asin=lambda x:iv.atan2(x,sqrt(1-x*x))
s3=sqrt(R(3)); sigma=1/sqrt(1+s3); C=3+2*s3; b=(1+s3)/2
ell=2*acosh(b); alpha=acos(sqrt((1+b)/(1+C))); de=asinh(2*sigma/(1-sigma**2)*sin(pi/12)); gamma=asin(tanh(atanh(sigma)-de)); re=tanh(de/2)
# Matrix coefficients a,b,c,d for Mobius transformations.
def mul(M,N):
 a,b,c,d=M;e,f,g,h=N
 return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def app(M,z):
 a,b,c,d=M;return (a*z+b)/(c*z+d)
def inv(M):
 a,b,c,d=M;return d,-b,-c,a
v=[sigma*exp(I*(pi/2+2*pi*j/3)) for j in range(3)]
G=[]
for j in range(3):
 m=-re*v[j]/sigma
 G.append((-(1+re**2),2*m,-2*conj(m),1+re**2))
def word(w):
 M=(1,0,0,1)
 for j in w:M=mul(M,G[j])
 return M
# z(s) in standard face disk; use right half-plane coordinate w=e^s.
center=exp(ell/2-I*gamma); D=(1,-center,1,conj(center))
V=[exp(ell/2+I*alpha),exp(-I*alpha),exp(ell-I*alpha)]
S=exp(ell)
def chart(w,j):
 phase=v[j]/app(D,V[0]);M=mul(word(w),mul((phase,0,0,1),D))
 # Check matching vertices; interval bounds around zero (algebraic identity checked separately).
 for i in range(3):
  e=app(M,V[i])-app(word(w),v[(i+j)%3]);assert abs(e)<R('1e-40'),(w,i,e)
 return M
M1=chart([1,2],2); M2=chart([1,2,0],0)
P=v[2];Q=app(G[1],v[1])
# For each row w=a x, x>0, sector sign after multiplying by positive denominator squared
# is a quadratic polynomial. For lower ray P: Im(z conj(P))>=0;
# for upper ray Q: -Im(z conj(Q))>=0.
# Compare mapped strip pole to Gu formula in chart coordinates e^s
reflect=lambda w:-I/sigma+(sigma**(-2)-1)/(conj(w)-I/sigma)
poles=[reflect(exp(ell/2+I*gamma))*exp(ell/2),reflect(exp(ell-I*gamma))*exp(ell/2)]
for M,p in zip([M1,M2],poles):
 z=app(inv(M),0);print('center residual',abs(z-p));assert abs(z-p)<R('1e-40')
# All rows and half-planes: monotone-in-tail proof on the discrete powers S^n.
# Base zeros are exact, by the face-label adjacency identities described in the note.
zeros={(1,0,-1,0),(1,0,1,1),(2,0,1,1)}
for k,M in enumerate([M1,M2],1):
 for row,a0 in enumerate([exp(-I*alpha),exp(ell/2+I*alpha)]):
  a,b,c,d=M; a=a*a0;c=c*a0
  for side,p in [(1,P),(-1,Q)]:
   h0,h1,h2=[side*(conj(p)*u).imag for u in [b*conj(d),a*conj(d)+b*conj(c),a*conj(c)]]
   assert h0>0 and h2>0
   assert h0+min(R(0),h1)/S>0
   assert h2+min(R(0),h1)/S**2>0
   for n in [0,1]:
    x=S**n;val=h0+h1*x+h2*x*x
    if (k,row,side,n) in zeros:
     assert abs(val)<R('1e-39') # exact identity separately proved by adjacency
    else: assert val>0,(k,row,side,n,val)
print('PASS: all infinitely many strip vertices inside their sector; exactly three listed boundary incidences by adjacency')
# Both T and T1 are below the supporting base geodesics. For each chart's
# normalized half-plane coordinate, interior of strip lies outside base circle.
for k,M in enumerate([M1,M2],1):
 for w in [[],[1]]:
  for j in range(3):
   p=app(word(w),v[j]);Z0=app(inv(M),p)/exp(ell/2)
   val=abs(Z0+I/sigma)**2-(1/sigma**2-1)
   # For U1 P,Q are shared; U2 shares only P with V.
   exact_zero=(k==1 and ((w==[] and j==2) or (w==[1] and j in [0,1]))) or (k==2 and ((w==[] and j==2) or (w==[1] and j==0)))
   if exact_zero: assert abs(val)<R('1e-39')
   else: assert val<0,(k,w,j,val)
print('PASS: T and T1 lie on inner side of both strip bases')
# Check local interval table using integer-angle propagation, not numerical phases.
# k is doubled direction in units pi/3; missing direction mod 3 is -k1-k2 mod 3.
# All angle ranges are in units pi/12. The direction exponent is mod 6.
def propagate(a,k,e,j):
 if j<a or j>a+6:return None
 if j==a:return (-6,0,k,e)
 if j==a+6:return (0,6,k,e)
 return (a-j,a-j+6,k,e)
def combine(segs):
 points=sorted(set(x for l,r,k,e in segs for x in [l,r]));out=[]
 for a,b in zip(points,points[1:]):
  live=[(k,e) for l,r,k,e in segs if l<=a and b<=r]
  if not live:continue
  if len(live)==1:k,e=live[0]
  else:
   assert len(live)==2 and live[0][1]==live[1][1]
   k=next(k for k in [1,3,5] if k not in [live[0][0]%6,live[1][0]%6]);e=-live[0][1]
  out.append((a,b,k%6,e))
 return out
Pstr=[(3,3,-1),(5,-1,-1)];Qstr=[(1,1,1)]
expected={5:[(-6,-2,-1,-1),(-2,0,1,1),(0,4,3,-1)],7:[(-4,-2,3,-1),(-2,2,1,1),(2,4,-1,-1)],9:[(-4,0,-1,-1),(0,2,1,1),(2,6,3,-1)],11:[(0,6,-1,-1)]}
for j,ex in expected.items():
 assert combine([t for a,k,e in Pstr if (t:=propagate(a,k,e,j)) is not None])==[(a,b,k%6,e) for a,b,k,e in ex]
for j,ex in [(5,[(-4,2,1,1)]),(7,[(0,6,1,1)])]:
 assert combine([t for a,k,e in Qstr if (t:=propagate(a,k,e,j)) is not None])==ex
assert combine([(a,a+6,k,e) for a,k,e in Pstr])==[(3,5,3,-1),(5,9,1,1),(9,11,5,-1)]
print('PASS: exact integer angular-label propagation for all 8 classes')
# Distinctness of the chosen vertices in the 6 symmetry images. Rotation by
# 120 degrees and reflection across the P median generate central D3.
mu=tanh(acosh(C)/2)
def neighbor(p,j):
 x=mu*exp(I*j*pi/12);return (p-p/abs(p)*x)/(1-abs(p)*x)
seeds=[P,Q]+[neighbor(P,j) for j in [5,7,9,11]]+[neighbor(Q,j) for j in [5,7]]
# Verify P,Q on the stated mirror lines, all other seeds have full 6 orbits.
rot=exp(2*pi*I/3);mirror=P/conj(P)
orb=[]
for i,p in enumerate(seeds):
 for k in range(3):
  orb.append((i,p*rot**k))
  if i>=2:orb.append((i,mirror*conj(p)*rot**k))
assert len(orb)==42
for a,(i,p) in enumerate(orb):
 for j,q in orb[:a]:
  assert abs(p-q)>R('1e-4'),(i,j,p,q)
print('PASS: 42 distinct disks by explicit neighbor coordinates and central dihedral action')
quad=[app(M2,w) for w in [exp(-I*alpha),exp(ell-I*alpha),exp(ell*R('1.5')+I*alpha),exp(ell/2+I*alpha)]]
qref=[mirror*conj(w) for w in quad]
# Three E vertices are exactly the three other vertices of the reflected
# quadrilateral by the face-adjacency argument. Check the proposed identification.
for j,p in zip([5,7,9],seeds[2:5]):
 assert sum(abs(p-w)<R('1e-39') for w in qref)==1
for p in [seeds[5]]:
 assert all(abs(p-w)>R('1e-4') for w in qref)
for p in [Q]+seeds[6:]:
 assert all(abs(p-w)>R('1e-4') for w in quad)
# All neighbor seeds are strictly inside their respective sectors; the two
# median seeds P,Q are the exceptions. This excludes additional symmetry images.
for p in seeds[2:6]:
 q=mirror*conj(p)
 assert (conj(P)*q).imag>0 and (conj(Q)*q).imag<0
for p in seeds[6:]: assert (conj(P)*p).imag>0 and (conj(Q)*p).imag<0
print('PASS: intersection incidence and no extra reflected strip for interior vertex seeds')
# Negative control: move a Q-neighbor into the opposite reflected sector.
wrong=mirror*conj(seeds[6]);assert not ((conj(P)*wrong).imag>0 and (conj(Q)*wrong).imag<0)
print('PASS: incorrect-sector negative control rejected')
