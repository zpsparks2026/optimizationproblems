from fractions import Fraction as F
import json
# strict rational interval enclosure of the two maxima

def derivative(t):
 return F(13)/t+F(14)/(t-25)+F(14)/(t-49)+F(27)/(1225-t)
roots=[]
for a,b in [(F(0),F(25)),(F(25),F(49))]:
 for _ in range(45):
  c=(a+b)/2
  if derivative(c)>0:a=c
  else:b=c
 assert derivative(a)>0 and derivative(b)<0
 M=b**13*max(abs(a-25),abs(b-25))**14*max(abs(a-49),abs(b-49))**14/(1225-b)**27
 assert M**50*2**5239<1
 roots.append([str(a),str(b)])
r=F(49,2)
G=(r+35)**26*((r+28)*(r+30)*(r+40)*(r+42))**14/(r*(70+r))**27
assert G**500<2**90587
# Cauchy monotonic ratio when r^2<70*a for every root a
assert r*r<70*28
assert 140*(35+r)**4/(70-r)<2**26
# t=n/p. Verify complete exact intervals from fractional parts, with uniform slack.
from math import floor
cuts=sorted({F(0),F(1)}|{(F(j)+h)/a for a,h in [(13,F(1,2)),(14,F(0)),(27,F(0))] for j in range(-1,a+2) if 0<(F(j)+h)/a<1})
bands=[]
for l,u in zip(cuts,cuts[1:]):
 t=(l+u)/2
 E=13*t-F(1,2)-floor(13*t-F(1,2))+2*(14*t-floor(14*t))-(27*t-floor(27*t))
 c=E-14*t
 if E<0:
  assert 14*u+c<=-F(1,54)
  bands.append((l,u))
assert len(bands)==13
mass=sum(1/l-1/u for l,u in bands)
assert mass>F(14078,10000)
assert sum(1/l+1/u for l,u in bands)<88
# radical bounds in 1/1000 units via integer square-root and rounding up
from math import isqrt
s=F(0)
for l,u in bands:
 def sqrt_up(x):
  return F(isqrt((x.numerator*10**6)//x.denominator)+1,1000)
 s+=F(23662,10000)*sqrt_up(1/l)+F(94,100)*sqrt_up(1/u)
assert s<73
# theta estimates for open intervals need at most one excluded upper endpoint: log p <= log(14n), 13 endpoints.
# For n>=2^21, use ln(14n)<=sqrt(n)/40 (at threshold 17.2<36.2, derivative comparison).
# Include 13 endpoints with cost < 13/40 sqrt(n). psi bound .94sqrt(28n+3)<5 sqrt(n).
# psi upper and theta lower global: add 2e-8 times all endpoints and psi upper, sum<117n.
# d' ln upper <= 28n+3 -1.4078n +(73+13/40+5)sqrt(n)+117*2e-8*n.
# for n>=2^21, sqrt n>1448, 3/n<2e-6. net deletion >1.3536n, use 1.353.
assert F(14078,10000)-F(78325,1000)/1448-F(234,100000000)-F(2,1000000)>F(1353,1000)
# d' log2 <= 26.647/ln2 < 38.445 n. Check ln2 > 0.69314 from positive atanh.
ln2=sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(10))
assert ln2>F(69314,100000)
assert F(26647,1000)/ln2 < F(38445,1000)
# thus error h+12 <(94.78-38.445)n=56.335 n; size 26+(191.174+38.445)n < 4.08h
# choose n=ceil((h+13)/56.335), n>=2^21 once h>= floor(56.335*(2^21-1))-12
h0=(56335*((1<<21)-1))//1000-12
# if n=max(2^21,ceil(...)), n <= (h+13)/56.335+2 at h>=h0
assert F(102,25)>F(229619,56335)
assert 26+F(229619,1000)*(F(h0+13,1)/F(56335,1000)+2)<F(102,25)*h0
print(json.dumps({'roots':roots,'deletion_bands':[[str(l),str(u)] for l,u in bands],'mass_lower':'1.4078','tail_log2_lcm_upper':'38.445*n','tail_start_height':h0,'theta_radical_upper':'73','checked':True},indent=2))
