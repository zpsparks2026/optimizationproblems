"""G093 rational specialization: exact constants and small nonexceptional controls.
Run from directory containing audit.py; no astronomy-size enumeration.
"""
from audit import F, log2, ent, collision2, collision3, D, G
from math import comb, floor, gcd
from collections import Counter
b=F(435618000,10**9); A=F(4057470207,10**9)
J=32768; q=F(40547972,10**7)
assert log2((A-F(1,10**9))/3)[0]>b
assert 19*F(1,2**40)<F(1,10**9)
assert b-F(2,5)-F(2,64)>F(1,256)
assert 15+15*(J+1)<2**J//256
assert F(1585,1000)*(4*(1+q-F(3,J))+1)/(5*(1+q-F(3,J)))<F(1331,1000)
# Fixed temporal displacement safety from directed irrational rotation bracket.
l,u=log2(F(3)); sl,su=2-u,2-l
assert F(41503,100000)<sl<su<F(41504,100000)
for a in range(1,70):
    v=floor(a*sl)
    assert v+F(1,1000)<a*sl<a*su<v+1-F(1,1000)
assert F(138,2**J)<F(1,2000)
assert 2**(J//2)>2000*2**19
print('amplitude, denominator exponent, peeling budget and 69 shift separations passed')
# All-horizon finite concentration and entropy-error estimates.
assert (25*G)**2<2**19 and (25*G)**3<2**30
assert 3**69*2**138<2**276
assert 2*G*13*2**276+1<2**287
assert D**14*2 < 2**256
assert 6*(20*(J+1)+8)*(2**20+4) < 2**28*(J+1)
assert 7*J//16>20
assert 2**(3*J//8-603)>4*J+1032
assert J+1<2**(J//8)
assert F(1,2**(J//16))<F(1,2**64)
assert F(353,2**64)<F(1,2**55)
# Use a uniform slack 1/100000: boundary groups, grid and discarded ranks, entropy continuity.
loss=F(3,40*J)+16*F(2**28*(J+1),2**(J//2))+F(100,2**J)+F(1,2**55)
assert loss<F(1,100000)
for N in (21,25):
    W=Counter({i-N//2:comb(N,i) for i in range(N+1)})
    mods=[]
    for g in (1,2,3):
        c=Counter()
        for x,w in W.items(): c[x%(3**g)]+=w
        mods.append(ent(c)[0])
    vals=[]
    for s in (F(41503,100000),F(41504,100000)):
        assert 0<b-s<1-2*s<b and b+s<1 and b+4*s>2
        vals.append(sum(x*y for x,y in zip((b-s,b-1+2*s,1-b-s),mods)))
    if N==21:
        good=1-collision2(D)-collision3(D)
        raw=good*(min(vals)+F(3,40)*b/G)
        assert raw-F(1,100000)>F(13312,10000)
    else:
        good=1-collision2(D)-2*collision3(D)-F(30,D-1)
        raw=good*min(vals)
        assert raw-F(1,100000)>F(1358,1000)
    print('N',N,'lower times 1e9 before finite loss',floor(raw*10**9),'after loss',floor((raw-F(1,100000))*10**9))
# Independent exact rational rank reconstruction controls on small primitive clocks.
# These clocks are not claimed to satisfy the exceptional window.
cycles=steps=0
for m,k in [(5,8),(17,27),(29,46),(41,65),(53,85),(94,149)]:
    assert gcd(m,k)==1 and 3**m<2**k and 3*m<2*k<4*m
    s=2*m-k; idx=[(t*s)%m for t in range(m)]
    d=[(k+((i+s)%m)-i)//m for i in range(m)]
    R=2**k-3**m; nbits=floor(b*m)
    assert R*m**4>=2**k # these small clocks fail the exceptional window
    for mask in range(1<<min(nbits,8)):
        e=[int(1<=i<=min(nbits,8) and ((mask>>(i-1))&1)) for i in range(m)]
        u0=0; S=0
        for t,i in enumerate(idx):
            u0+=3**(m-1-t)*2**S*(1+e[i]); S+=d[i]
        y=F(u0,R); y0=y; X=[]; vv=[]
        for i in idx:
            ni=(i+s)%m; ny=(3*y+1+e[i])/2**d[i]
            x=y/2**e[i]; nx=ny/2**e[ni]; v=d[i]+e[ni]-e[i]
            assert v>=1 and x.numerator%2==x.denominator%2==1
            assert 3*x+1==2**v*nx and nx.numerator%2==1 and nx.denominator%2==1
            X.append(x); vv.append(v); y=ny; steps+=1
        assert y==y0 and sum(vv)==k and len(set(X))==m
        assert len(set(x.denominator for x in X))==1
        cycles+=1
print('rational controls',cycles,'cycles',steps,'exact transitions; nonexceptional test clocks only')
