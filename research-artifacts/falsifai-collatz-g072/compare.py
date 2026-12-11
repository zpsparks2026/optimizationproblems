from fractions import Fraction
import json
S=1<<128

def log(a,b):
    assert b<a<=3*b
    p,q=a-b,a+b
    low=S*p//q; high=(S*p+q-1)//q; L=U=0
    for j in range(1,2001,2):
        if high<=2:
            assert j>=3
            return L,U+4
        L+=2*low//j; U+=(2*high+j-1)//j
        low=low*p*p//(q*q); high=(high*p*p+q*q-1)//(q*q)
    raise ArithmeticError
l2=log(2,1); l43=log(4,3)
# ln(1/ln(4/3)) lower and upper from reciprocal endpoints, split factor 2.
lo=l2[0]+log(S,2*l43[1])[0]
hi=l2[1]+log(S,2*l43[0])[1]
D=Fraction(25,6)-Fraction('4.054323765')
assert D==Fraction(67405741,600000000)

def ln_int(n):
    k=n.bit_length()-1; m=1<<k
    if n==m:return k*l2[0],k*l2[1]
    a,b=log(n,m);return k*l2[0]+a,k*l2[1]+b
left=ln_int(65522);right=ln_int(65523)
margin_low=lo*D.denominator-left[1]*D.numerator
margin_high=right[0]*D.numerator-hi*D.denominator
assert margin_low>0 and margin_high>0
assert Fraction(2,17)>Fraction(1,9) and Fraction(1,9)>Fraction(1,16)
print(json.dumps(dict(scope='exact comparison of reported formulas, not validation of external theorem',difference=str(D),stronger_through=65522,competitor_stronger_from=65523,margin_low=str(margin_low),margin_high=str(margin_high),scale_bits=128)))
