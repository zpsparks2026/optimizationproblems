import sympy as s
from fractions import Fraction as F
c,b=s.symbols('c b',real=True)
A=-3*c; B=(12*c*c-1)/2
S=s.expand(A**3-3*A*B+3*c**3); K=s.expand((1-3*c*c)**2-2*B**2+3*c**4)
assert S==30*c**3-9*c/2 and K==s.Rational(1,2)+6*c**2-60*c**4
assert s.simplify(s.diff(K,c)/s.diff(S,c))==-8*c/3
A=-b/2;B=3*b*b/8-s.Rational(1,4)
assert s.expand(2*(A**3-3*A*B)+b**3)==15*b**3/8-3*b/4
for p in (1,2,3,4):
 r=[5-p]*p+[-p]*(5-p); q2,q3,q4=[sum(z**j for z in r) for j in (2,3,4)]; print('multiplicity',p,'s^2',F(q3*q3,q2**3),'k',F(q4,q2*q2))
U=F(9649499849332599,800000000000000)
print('skew cap squared gap',F(233,100)**2-F(9,20)*U)
print('q4 slope',F(13,20)*U)
print('synthetic determinant',5*F(41,100)-5*F(9,20)**2-1,'new joint gap',F(41,100)-F(17,20)*F(9,20)-F(39,500))
print('polynomial identities verified')
