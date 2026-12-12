from fractions import Fraction as F
from collections import Counter

def capacity(t,a,b):
    if t == -1: return 0
    q=(a*a+b*b-2*t*a*b)/(1-t*t)
    if q>1: return 0
    if q==1: return 1
    s=(F(1,2)-q)/(1-q)
    if s < -1: return 1
    if s < F(-1,2): return 2
    if s < F(-1,3): return 3
    if s < 0: return 4
    if s >= F(1,3): return 9
    if (7*s+1)**2 >= 8: return 8
    if 3*s**3-9*s**2-3*s+1 <= 0: return 7
    return 6

counts=Counter(); strict=0
for ti in range(-100,51):
    for ai in range(40,51):
        for bi in range(40,51):
            t,a,b=F(ti,100),F(ai,100),F(bi,100)
            m=capacity(t,a,b); counts[m]+=1
            old=capacity(t,min(a,b),min(a,b))
            assert m<=old and m==capacity(t,b,a)
            strict+=m<old
assert [counts[i] for i in range(10)]==[4983,1637,817,491,1974,0,3582,1837,2701,249]
assert strict==5492
# Check all exact endpoint inequalities used in the continuous argument.
assert F(5,6)+F(1,100)<1
assert F(1,4)-2*F(2,5)**2<0
assert (F(1,4)-2*F(2,5)**2)/F(3,2)+3*F(1,10)**2/(4*F(1,2))==-F(19,600)
assert 2*F(2,5)-F(1,2)-F(1,2)*(1-F(2,5))==0
assert F(8,15)-F(1,280)>F(1,2)
assert F(2,5)**2*2/F(3,2)==F(16,75)
assert (F(1,2)-F(16,75))/(1-F(16,75))==F(43,118)<F(2,5)
print('independent Fraction grid:',sum(counts.values()),'strict asymmetric:',strict,'counts:',[counts[i] for i in range(10)])
print('seven continuous endpoint assertions passed')
