"""Independent exact Fraction check using outward-rounded derived constants.
The source-linked BigInt replay establishes these constants conditional on the Du/Gu enclosures.
This is not a replay of those analytic enclosures."""
from fractions import Fraction as Q
from math import comb, factorial
A={3:114768006289620193,5:38785927419094585,7:14176674105660899,9:5037743812102125,11:31602806899452000064,13:730069941844071,15:299001421563962,17:130724383801720,19:54015895510089,21:19544495470568,23:7449762112311,25:3867147707847,27:556293787778,33:347327530086,35:544270889082,37:207372976231,43:267490427453,45:170081546418,55:398624565469,63:129452110868}
A={k:Q(v,10**24) for k,v in A.items()}
G=Q(882634026948418801933849,10**24)
G2=Q(882634031219754884911157,10**24)
dlo=Q('0.882668270428382');dhi=Q('0.882668270588516')
def at(z):
    a=sum((-1)**j*z**(2*j+1)/Q(2*j+1) for j in range(32));return a,a+z**65/65
al,au=at(Q(1,5));bl,bu=at(Q(1,239));pl,pu=16*al-4*bu,16*au-4*bl
s=Q(159,50);p=Q(8183,10**10);r=s*s/(1+s*s);lam=(1+s*s)/2
L=lambda j:Q(comb(2*j,j),4**j*(2*j+1))*r**(2*j+1)
ll=sum(L(j) for j in range(128));lu=ll+L(128)/(1-r*r)
ba,bb=at(1/s);b0,b1=2*ba/pu,2*bb/pl
c0l,c0u=b0*b0,b1*b1;cl,cu=2*ll/pu+2*b0-1,2*lu/pl+2*b1-1
xl=((1-p)*dlo+p*r)/(1-p*c0l);xu=((1-p)*dhi+p*r)/(1-p*c0u)
M=Q(0)
for k,a in A.items():
    j=(k-1)//2;n=2*j-1
    B=sum(Q((-1)**l*factorial(n)*factorial(j-1-l),2**l*factorial(l)*factorial(n-2*l))/lam**(j-1-l) for l in range(j))
    C=s*s*B*B/(pu*pu*lam*lam*factorial(2*j))
    M+=min((1-p)*a,p*(L(j)+xl*C))
def W(g):return ((1-p)*g+p*(2*r-lu-2*xu*(cu-c0l))+2*M)/(1-p*cl)
def up(x,places=18):return -(-x.numerator*10**places//x.denominator)
# Direct derivative RMS budget, independent rational arithmetic.
from math import isqrt
H=Q(882635364499790880545803,10**24)
D=10**30
root=isqrt(14*1604**7*D**2)
assert root*root<=14*1604**7*D**2<(root+1)**2
def K(c):
    w=W(H-Q(c*D,root))
    assert w>0
    return pu/(2*w)
for target in ('1.7796685552','1.7796685465','1.7796685580','1.7796685599'):
    t=Q(target);l,h=800000,900000
    assert K(l)<t<=K(h)
    while h-l>1:
        m=(l+h)//2
        if K(m)<t:l=m
        else:h=m
    assert K(l)<t<=K(h)
    print(target,l,h,up(K(l)),up(K(h)))

# Gu effective expression at d94d46aded5a78898a771ecf8aef09ceafa775fb, not printed rounded number.
gp=Q(834,10**9);gr=Q(9,10);gG=Q(882634026899790,10**15)
gJ=gp*(2*gr-Q('1.11977')-2*Q('0.88267')*(Q('0.1225330')-Q('0.0419564')))+2*Q(1831494310442,10**19)
gW=((1-gp)*gG+gJ)/(1-gp*Q('0.1225329'))
assert gW>0
glo,ghi=pl/(2*gW),pu/(2*gW)
assert Q('1.7796685552')<glo and Q('1.7796685465')<glo and Q('1.7796685580')<glo<ghi<Q('1.7796685599')
assert K(828056)<Q('1.7796685580')<=K(828057)
print('Gu effective expression enclosure x10^18',glo.numerator*10**18//glo.denominator,up(ghi))
print('competitive fallback cap 828056 passes, 828057 fails')
