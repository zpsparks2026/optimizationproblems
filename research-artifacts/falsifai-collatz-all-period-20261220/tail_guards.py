from fractions import Fraction as F
from math import floor, ceil, isqrt, comb, prod
A,B=1024,729; D=A*A-B*B; N=16*3*D; Disc=-191
assert D==5*59*1753 and N==24822480 and N*Disc**2==905548892880
assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in (5,59,1753,191))
a2=-(A*A+B*B); a4=A*A*B*B
b2,b4=4*a2,2*a4;c4=b2*b2-24*b4;c6=-b2**3+36*b2*b4;delta=16*a4*a4*D*D
v2=lambda x:(abs(x)&-abs(x)).bit_length()-1
assert (v2(c4),v2(c6),v2(delta))==(4,6,44) and c6//64%4==1
assert (A*A+B*B-1)%4==0 and a4%16==0
triples=[(r,s,t) for r in range(8) for s in range(8) for t in range(8) if t%4==0 and (a2+3*r-s*s)%4==0 and (a4+2*r*a2+3*r*r-2*s*t)%4==0]
assert len(triples)==16 and all((r*a4+r*r*a2+r**3-t*t)%8 for r,s,t in triples)
assert pow(-A*A%3,1,3)==2 and all(pow(A*A%p,(p-1)//2,p)==1 for p in (5,59,1753))
assert Disc%8==1 and (95388097**2-Disc)%(4*N)==0
assert len({0,A*A%191,B*B%191})==3
forms=[(a,b,(b*b-Disc)//(4*a)) for a in range(1,isqrt(-Disc//3)+1) for b in range(-a,a+1) if (b*b-Disc)%(4*a)==0 and (b*b-Disc)//(4*a)>=a and not((abs(b)==a or (b*b-Disc)//(4*a)==a) and b<0)]
assert len(forms)==13
allowed=[{z for z in (1,2,3,6) if pow(z,(p-1)//2,p)==1} for p in (5,59)]
assert allowed[0]&allowed[1]=={1}
# Mazur list: witness Frobenius discriminant nonsquare, p good, p != ell.
checks=[(3,7),(5,7),(7,17),(11,13),(13,7),(17,7),(19,7),(37,19),(43,17),(67,17),(163,17)]
def ap(p):
 sq={i*i%p for i in range(1,p)}
 return -sum(0 if (z:=x*(x-A*A)*(x-B*B)%p)==0 else 1 if z in sq else -1 for x in range(p))
for ell,p in checks:
 assert p!=ell and N%p
 disc=(ap(p)**2-4*p)%ell
 assert pow(disc,(ell-1)//2,ell)==ell-1
# Full 2-torsion path. Other 2-neighbors have only their dual edge.
sq=lambda x:x>=0 and isqrt(x)**2==x
assert 4*A*B==1728**2 and A+B+1728==59**2 and A+B-1728==5**2
for roots,truth in [((0,-A*A,-B*B),[True,False,False]),((0,(A+B)**2,(A-B)**2),[True,True,False]),((0,59**4,5**4),[True,False,False])]:
 assert [sq(prod(r-s for s in roots if s!=r)) for r in roots]==truth
# Height from the original GZ K-height = 4 * absolute Neron-Tate convention.
mu=F(B*B,A*A)
k=lambda x:sum(F(comb(2*j,j)**2,16**j)*x**j for j in range(3))
area=F(157,50)**2/A**2*k(mu)*k(1-mu)
assert area>F(125,10**7)
assert F(13821,1000)**2>191
# Use only prior wider certified L bounds, not favorable new rounding.
habs=64*F(13821,1000)*F(12725,1000)*F(1205,1000)/(8*F(125,10**7))
assert 256*a4**4*D**4<2**256
assert F(B*B,A*A)<F(51,100) and (1-F(51,100))**2>F(1,5)
assert F(A*A,B*B)>F(19,10) and F(9,10)**2>F(1,5)
assert a4<2**40 and 4*A*A<=2**22
ln2lo=2*sum(F(1,3)**(2*j+1)/(2*j+1) for j in range(16))
assert ln2lo>F(69,100)
widthbits=2*habs/F(69,100)+149
assert widthbits<400000000
assert 6*400000000 < (5-F(102,25))*2700000000 < (5-F(102,25))*3200089197
assert 2700000000-400000000>7
print('curve guards PASS; height cap',ceil(habs),'width bits cap',ceil(widthbits),'tail seam',2700000000)
# G090 large-height separation. Direct independent interval algebra.
def der(t):return F(13)/t+F(14)/(t-25)+F(14)/(t-49)+F(27)/(1225-t)
assert F(27,1176**2)<F(13,49**2)
for a,b in [(F(1014945630,10**8),F(1014945631,10**8)),(F(3879887874,10**8),F(3879887875,10**8))]:
 assert der(a)>0>der(b)
 f=b**13*max(abs(a-25),abs(b-25))**14*max(abs(a-49),abs(b-49))**14/(1225-b)**27
 assert f**50*2**5239<1
r=F(49,2); g=(r+35)**26*prod((r+a)**14 for a in (28,30,40,42))/(r*(70+r))**27
assert g**500<2**90587 and r*r<70*28 and 140*(35+r)**4/(70-r)<2**26
assert F(5*49**2,1176)<11
# Weighted contents using the actual coefficients after x -> p^w x.
def vp(x,p):
 if x==0:return 10**6
 v=0
 while x%p==0:v+=1;x//=p
 return v
for p,w,target in [(2,3,98),(3,1,28),(5,1,54),(7,1,54)]:
 vals=[min(vp(z,p)+w*i for i,z in enumerate((1225-c,-70,1))) for c in (0,25,49)]
 V=13*vals[0]+14*vals[1]+14*vals[2]
 assert V==target and V+ (10 if p==2 else 0)>=27*(w+vp(70,p))
 assert max(vp(x,p) for x in (28,30,35,40,42))<=w
cuts=sorted({F(0),F(1)}|{(F(j)+h)/a for a,h in [(13,F(1,2)),(14,F(0)),(27,F(0))] for j in range(-1,a+2) if 0<(F(j)+h)/a<1})
frac=lambda x:x-floor(x)
bands=[]
for l,u in zip(cuts,cuts[1:]):
 t=(l+u)/2;E=frac(13*t-F(1,2))+2*frac(14*t)-frac(27*t)
 if E<0:
  assert E+14*(u-t)<=-F(1,54)
  bands.append((l,u))
assert len(bands)==13 and min(l for l,u in bands)>=F(1,14) and max(u for l,u in bands)<1
assert sum(1/l-1/u for l,u in bands)>F(14078,10000)
assert sum(1/l+1/u for l,u in bands)<88
sqrt_up=lambda x:F(isqrt((x.numerator*10**6)//x.denominator)+1,1000)
assert sum(F(23662,10000)*sqrt_up(1/l)+F(94,100)*sqrt_up(1/u) for l,u in bands)<73
assert F(14078,10000)-F(78325,1000)/1448-F(234,10**8)-F(2,10**6)>F(1353,1000)
assert F(26647,1000)/ln2lo<F(38445,1000)
assert 1448**2<2**21 and 14*2**21<2**25 and F(25*7,10)<F(1448,40)
assert F(94,100)**2*(28+F(3,2**21))<25
h0=(56335*(2**21-1))//1000-12
assert h0==118142989 and F(102,25)>F(229619,56335)
assert 26+F(229619,1000)*(F(h0+13)/F(56335,1000)+2)<F(102,25)*h0
assert F(770,2**11)<F(1,2)
print('separation guards PASS; 13 open bands; tail height',h0)
# Width filter and benchmark guard (exact directed log; no floating decision)
eta=F(A,B);beta=F(435618001,10**9)
assert 4*(1+eta)*2<720 and 6*eta<9 and 3-F(72,10000)>2
assert beta+F(1,100)<F(49,100) and F(496,1000)+beta+F(1,100)<1
x=F(4057470207,3*10**9);z=(x-1)/(x+1)
lx=2*sum(z**(2*j+1)/(2*j+1) for j in range(32))
ln2hi=ln2lo+2*F(1,3)**33/(33*(1-F(1,9)))
assert lx>F(435618,10**6)*ln2hi
print('filter/benchmark PASS; A > 3*2^0.435618 (direct Woods span-conversion limit)')
