from fractions import Fraction as F
from math import comb
for m,p in [(F(135669,250000),F(67,133)),(F(279993,500000),F(101,199))]:
    q=1/(2*m); b=1/(2*p)
    x=[(m**r*p**s-F(1,2)**(r+s),r,s,u) for r in range(13) for s in range(13-r) for u in range(13-r-s)]
    print(q,b,b-q*q,max(x),p*p-F(1,4),sum(e<m**r*p**s*(1-q**(r+s+u)) for e,r,s,u in x))
print(comb(31,3),12*comb(31,2),4*comb(6,2)*31,8*comb(6,3),6*31,6*10,comb(43,3))
