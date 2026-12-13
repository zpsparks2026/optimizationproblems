from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import floor, ceil, prod
S=10**9
q=F(4054795,10**6); a=F(191172700513,10**9); b=F(94781613068,10**9)
ln2=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(48))
assert ln2>F(6931471805599,10**13) and ln2+F(9,4*97*3**97)<F(7,10)
# Decimal proposes integer endpoints; exact integer inequalities alone certify them.
def rt(x,k,upper):
    x=F(x)
    with localcontext() as ctx:
        ctx.prec=60
        r=int((Decimal(x.numerator)/Decimal(x.denominator))**(Decimal(1)/k)*S)
    z=S**k*x.numerator; den=x.denominator
    while r**k*den>z:r-=1
    while (r+1)**k*den<=z:r+=1
    assert r**k*den<=z<(r+1)**k*den
    return F(r+int(upper),S)
def cover(N,c,finite):
    eps=F(1,50_000_000); ds=[]
    assert N//160>=10000
    for j in range(160):
        for i in range(1,14):
            l=j+(F(i,14) if i<=7 else F(2*i-1,26)); v=j+F(2*i,27)
            u=v*(1-F(1,4*N)); y,x=N/l,N/u
            assert 1<l.denominator<=26 and y>26 and 1/l<=14 and l<u<160 and (v-u)*N/u>F(3,28)
            if finite:
                err=F(181,100)*rt(y,2,True)-F(1,5)*rt(x,2,False)+F(4,5)*rt(y,4,True)+F(81,100)*rt(x,4,True)
                err+=F(103883,100000)*(rt(y,3,True)+rt(y,5,True)+48*rt(y,13,True))
                assert err>0
                s=1/l-1/u-err/N
            else:s=1/l-1/u-F(195,100)*rt(1/l,2,True)/rt(N,2,False)-eps*(1/l+1/u)
            if s>0:ds.append((l,u,s))
    assert all(x[1]<=y[0] for x,y in zip(ds,ds[1:]))
    U=28+F(3,N)-sum(s for _,_,s in ds)
    if finite:
        assert 28*901_000_000+3<=5*10**10 and 14*901_000_000<2**34
        U+=F(4,5)*rt(28*N+3,2,True)/N
    else:
        assert F(94,100)**2*(28+F(3,N))<25
        U+=5/rt(N,2,False)+eps*(28+F(3,N))
    assert U<c*ln2
    d=b-c; H=floor(d*(N-1)-27)+1
    margin=q*H-33-(a+c)*((H+27)/d+1)
    assert (a+c)/d<q and margin>0
    print('finite' if finite else 'global',len(ds),H,'margin floor',floor(margin))
    return H, floor(d*901_000_000-27) if finite else None
H,E=cover(470_000_000,F(38210700611,10**9),True)
G,_=cover(900_000_000,F(38208246839,10**9),False)
assert H==26588328772 and E==50970392096 and G==50916029523 and E>=G
# Separate conditional cycle application: frozen G091 five-group rate, not re-certified here.
charge=F(2565306878044710910757475127456,2045333331428468227386474609375)
beta=F(435618001,10**9);eta=1-F(1,2**30);gam=F(15849625,10**7)
ln3=2*sum(F(1,(2*i+1)*2**(2*i+1)) for i in range(48));assert ln3>gam*(ln2+F(9,4*97*3**97))
ms=[]
for r,ps in [(1,[F(1),F(5,2)]),(2,[F(5,2),F(3),F(19,5)]),(3,[F(19,5),F(4),F(22,5)]),(4,[F(22,5),F(5),1+q])]:
    D=1024 if r<4 else 32768
    f=prod(1+2**(s+6)*D**(s+1) for s in range(r-1))
    loss=r*(1+(128*H-1).bit_length())+(f-1).bit_length()+(2*r+1 if r<4 else (512*D).bit_length())
    rate=beta/eta*{1:F(1),2:F(1812,1000),3:F(2449,1000)}[r] if r<4 else charge
    for p in ps:
        lower=(1 if r==1 else min(r,p-1) if r<4 else min(4,(3*p+1)/4))*H-loss
        upper=rate*((p*(H+1)+6)/gam+1)
        ms.append(lower-upper)
assert len(ms)==11 and min(ms)>0 and 3200089197*4<H<=3200089197*16
print('conditional endpoint checks',len(ms),floor(min(ms)),'target',ceil(F(H,4)))
