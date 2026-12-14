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
for g,target in [(G,Q('1.7796685552')),(G2,Q('1.7796685466'))]:
    w=W(g);k=pu/(2*w);print('W floor x10^18',w.numerator*10**18//w.denominator,'K ceil x10^18',up(k),'target',target,'pass',k<target)
    if not k<target:raise ArithmeticError("endpoint")
print('cancellation floor x10^24',M.numerator*10**24//M.denominator)
