from fractions import Fraction as F
from math import comb, floor, ceil
from itertools import permutations,product
from collections import Counter
from functools import lru_cache
D=32768; G=24; beta=F(435618001,10**9)
S=1<<128
# Exact lower and upper bounds for binary logarithm, by directed atanh.
def core(x):
    assert 1<=x<=2
    z=(x-1)/(x+1); q=z; a=0
    for j in range(48):
        a+=floor(S*2*q/(2*j+1));q*=z*z
    return a,a+48+ceil(S*2*q/(97*(1-z*z)))
l2,u2=core(F(2))
@lru_cache(None)
def log2(x):
    e=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/(F(2)**e)
    if y<1:e-=1;y*=2
    l,u=core(y);return F(e)+F(l,u2),F(e)+F(u,l2)
def ent(c):
    n=sum(c.values());lo=hi=F(0)
    for v in c.values():
        a,b=log2(F(n,v));lo+=F(v,n)*a;hi+=F(v,n)*b
    return lo,hi
# Fourth-order 8-term signed stencil: exact power-sum test.
P=(0,4,7,11);N=(1,2,9,10)
assert len(set(P+N))==8
assert all(sum(x**d for x in P)==sum(x**d for x in N) for d in range(4))
assert sum(x**4 for x in P)!=sum(x**4 for x in N)
# Collision probabilities of independently sampled ordered distinct pairs/triples.
def collision2(d):return F(2*(2*d-1),3*d*(d-1))
def collision3(d):
    u=(d-1)//2
    return F(6*u*(d-u-1),d*(d-1)*(d-2))
for d in range(3,10):
    pairs=list(permutations(range(d),2)); triples=list(permutations(range(d),3));
    b2=sum(len({a+c,a+e,b+c,b+e})<4 for (a,b),(c,e) in product(pairs,repeat=2))
    b3=0
    for a,b,c in triples:
        actual=len({sum(x*y for x,y in zip((a,b,c),p)) for p in permutations(range(3))})<6
        ap=2*sorted((a,b,c))[1]==min(a,b,c)+max(a,b,c)
        assert actual==ap
        b3+=actual
    assert F(b2,len(pairs)**2)==collision2(d)
    assert F(b3,len(triples))==collision3(d)
print('collision formulas verified for D=3..9')
# independent random mark distributions with fixed shifts and distinct visited sites
for n in (21,25):
    W=Counter({j-n//2:comb(n,j) for j in range(n+1)})
    h=ent(W); mods=[]; pairs=[]
    for g,d in [(1,2),(2,3),(3,5)]:
        c=Counter();v=Counter()
        for x,a in W.items():
            c[x%(3**g)]+=a
            for y,b in W.items():v[3**g*x+2**d*y]+=a*b
        hm=ent(c);hp=ent(v);mods.append(hm);pairs.append(hp)
        print(n,g,'mod',floor(hm[0]*10**6),ceil(hm[1]*10**6),'pair',floor(hp[0]*10**6),ceil(hp[1]*10**6))
    rate=[]
    for s in (F(41503,100000),F(41504,100000)):
        assert 0<beta-s<1-2*s<beta<1 and beta+s<1 and beta+4*s>2 and s<beta
        f=(beta-s,beta-1+2*s,1-beta-s)
        assert sum(f)==beta
        rate.append(sum(a*b[0] for a,b in zip(f,mods)))
    r=min(rate)
    if n==21:
        # At first symbol preceding gap 1 or 2: excess over modular price.
        # If preceding gap 3 and group has >=2 symbols, its next gap is 2;
        # exact pair gives excess over first full entropy and second mod price.
        assert all(h[0]-mods[i][1]>F(15,100) for i in (0,1))
        assert all(pairs[i][0]-h[1]-mods[i][1]>F(15,100) for i in (0,1))
        good=1-collision2(D)-collision3(D)
        base=r+F(15,200)*beta/G
        net=good*base
        assert r>F(133,100) and r<F(1331,1000)
        assert net>F(13312,10000)>F(1331,1000)
        print('minimal eight-term stencil: modular lower',floor(r*10**9),'good-shift lower',floor(good*10**9),'with bounded grouping lower',floor(net*10**9),'group cap',G)
    else:
        # pair-product/Vandermonde/independent-pair-times-Vandermonde.
        # 30 nonzero ordered differences of the 6 Vandermonde exponents.
        good=1-collision2(D)-2*collision3(D)-F(30,D-1)
        net=good*r
        assert net>F(1358,1000)
        print('12-term stencil: good-shift lower',floor(good*10**9),'modular net lower',floor(net*10**9))
# exact phase gap controls, including discrete half-open endpoint convention
nchecks=0; nreturns=0
for m in range(2,1000):
    for s0 in range((414*m)//1000,(416*m)//1000+2):
        from math import gcd
        if not F(414,1000)<=F(s0,m)<=F(416,1000) or gcd(s0,m)!=1:continue
        hit=lambda i:0<=i<beta*m
        for i in range(m):
            if not hit(i):continue
            g=next(t for t in (1,2,3) if hit((i+t*s0)%m));nreturns+=1
            if g==3:
                j=(i+3*s0)%m
                assert not hit((j+s0)%m) and hit((j+2*s0)%m)
                nchecks+=1
print('phase returns',nreturns,'gap3->gap2 checks',nchecks)
