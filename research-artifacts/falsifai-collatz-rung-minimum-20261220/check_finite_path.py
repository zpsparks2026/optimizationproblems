from fractions import Fraction as F
from math import comb, gcd
from itertools import product
from hashlib import sha256

# Direct finite-width sparse-window certificate, including the noncyclic seam.
worst=(F(0),0)
for w in range(3,251):
    N=1<<max(36,((3**(2*(w-3))).bit_length()-1)//5)
    h=w//10+1
    A=4*(w+1)*sum((h-k)*comb(w+k,k) for k in range(h))
    r=F(10*(A+h*(w-1)),N*(10*h-w))
    assert r<1
    worst=max(worst,(r,w))
assert worst[1]==61 and worst[0]<F(481,1000)
# Universal tail with seam: 20(w+1)^3 (91/100)^w, w>=251.
assert 11**11*100**10<81*10**10*91**10
assert 3**6<4**5
assert 100**5<9*91**5  # 3^(-2/5)<91/100
assert 20*252**3*91**251*10<100**251
assert 91*253**3<100*252**3
# w<=n follows from 3^(2(n-3))>n^5 for n>=16 (stronger than needed).
assert 3**(2*(16-3))>16**5 and 9*16**5>17**5
# Phase discrepancy and one unmatched high at first departure.
def logbracket(q,N=40):
    z=F(1,q)
    L=2*sum(z**(2*k+1)/(2*k+1) for k in range(N))
    return L,L+2*z**(2*N+1)/((2*N+1)*(1-z*z))
l2,u2=logbracket(3);l3,u3=logbracket(2)
P,Q,M,N0=24727,15601,2**28,2**36
assert gcd(P,Q)==1
assert max(abs(l3/u2-F(P,Q)),abs(u3/l2-F(P,Q)))<F(1,500000000)
assert l2>F(693,1000) and u2<1
eps=F(1,Q)+2*Q*(F(1,500000000)+F(1,2*M))
assert eps<F(1,5000)
loss=F(1,32)-F(1,10000)-(Q+F(5,16))/N0
assert loss>0
ratio=1-F(1386,1000)*loss
assert ratio<F(957,1000)
# small m: R<=H_n/3, (1+ln n)/n decreasing; ln 2<1.
assert F(37,768)<F(957,6000) # <=957/(6000 ln2)
assert F(37,768)<F(1,6)-F(1,100)
# independent direct unary encoding of admissible positive-run lists
# root closure: zero read at depth zero marks slot boundary.
def encode(slots):
    out=[]
    for run in slots:
        prev=0
        for h in run:
            assert 1<=h<=prev+1
            out.extend([0]*(prev+1-h));out.append(1);prev=h
        out.extend([0]*(prev+1))
    return tuple(out)
def decode(bits,b):
    out=[];run=[];depth=0
    for bit in bits:
        if len(out)>=b: raise ValueError('trailing code')
        if bit==1: depth+=1;run.append(depth)
        elif bit==0:
            if depth==0:out.append(tuple(run));run=[]
            else:depth-=1
        else: raise ValueError('nonbinary')
    if len(out)!=b or depth or run:raise ValueError('unfinished')
    return tuple(out)
def runs(d,prev=0):
    if d==0: yield ();return
    for h in range(1,prev+2):
        for rest in runs(d-1,h):yield (h,)+rest
def forests(b,d):
    if b==0:
        if d==0:yield ()
        return
    for k in range(d+1):
        for run in runs(k):
            for tail in forests(b-1,d-k):yield (run,)+tail
counts=0; pairs=0
for b in range(1,6):
    for d in range(8):
        seen=set()
        for f in forests(b,d):
            code=encode(f)
            assert len(code)==b+2*d and sum(code)==d
            assert decode(code,b)==f and code not in seen
            seen.add(code);counts+=1
        assert len(seen)<=comb(b+2*d,d)
        assert len(seen)*(b+2*d)==b*comb(b+2*d,d)
        pairs+=1
negative=0
for code,b in [((1,),1),((0,0),1),((1,0),1),((2,),1),((0,),2)]:
    try:decode(code,b)
    except ValueError:negative+=1
    else:raise AssertionError('accepted malformed code')
# Noncyclic incidence: every high in <=w windows; explicit lost seam.
incidence=0
for n in range(1,11):
    for bits in product((0,1),repeat=n):
        H=sum(bits)
        for w in range(1,n+1):
            h=w//10+1
            highs=[sum(bits[j:j+w]) for j in range(n-w+1)]
            A=sum(max(0,h-v) for v in highs)
            assert w*H>=sum(highs)>=h*(n-w+1)-A
            incidence+=1
print('248 width+seam guards; worst',worst[1],float(worst[0]))
print('tail, w<=n, phase and small-m guards pass; rational upper factor',float(ratio))
print('encoding',counts,'forests over',pairs,'(b,d) pairs;',negative,'malformed controls rejected')
print('noncyclic incidence',incidence,'comparisons')
