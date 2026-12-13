from fractions import Fraction as F
Q=2**62; N=1401; D=Q+44
W=F(134344705889991557174209937956407343147,21267647932558653966460912964485513216)
a=F(D,Q)**2
old=F(17000*6918612,Q)
assert W<F(632,100)
for b in (39,40,44):
    e=F(N+1,2*2**b)
    bound=W*(4*e*(a+e)**3+F(N+1,2*Q))
    assert (bound<old)==(b>=40)
    assert (a+e)**4+F(N+1,2*Q)<F(101,100)
    print(b, bound, float(bound))
L=2591321182309559571; G=2591317930427582545; B=283065287
for o,h in [(461156986152,2791008056160),(283063826,3251881977025)]:
    assert L-h-max(0,o-B)>G
    assert L-(h+1)-max(0,o-B)<=G
    print(o,h)
print("conditional arithmetic only; no actual head or native receipt")
