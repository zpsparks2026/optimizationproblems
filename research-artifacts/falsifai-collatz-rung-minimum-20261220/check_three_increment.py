from fractions import Fraction as F
from math import comb, gcd
from functools import lru_cache
from itertools import product

x=F(21,200); t=x*(1-x); C=1/(1-x); E=1+t*C; B=1+(t+t*t)*C
p=F(1307,20000); p0=F(653,10000); a=F(128,25); z=F(781,4000)
assert (3+F(1,16))**3<32
assert C==1+t*C*C and C<2 and 0<t<F(1,4)
assert E<B<C
assert 3**200<2**317
# Certified interval: log(y) via atanh, y>=1.
def log_bounds(y,N=64):
    y=F(y); assert y>=1
    u=(y-1)/(y+1)
    s=2*sum((u**(2*k+1)/ (2*k+1) for k in range(N)),F(0))
    return s,s+2*u**(2*N+1)/((2*N+1)*(1-u*u))
l3,h3=log_bounds(3)
lE,hE=log_bounds(E); lB,hB=log_bounds(B); lt,ht=log_bounds(1/t)
assert F(83,200)*hE+F(17,100)*hB+p*ht < z*l3
assert a*z==1-F(1,3125)
assert 2*E**2*(B/E)**5/((1-3*t)**2*(1-t))<6
assert 4*14<3**6 and 4*15<3**6
# Exhaustively count abstract positive depth lists with and without prefix constraints.
def catalan(d): return comb(2*d,d)//(d+1)
@lru_cache(None)
def suffix(h,k):
    if not k:return 1
    return sum(suffix(j,k-1) for j in range(1,h+2))
rows=0
for d in range(1,41):
    assert suffix(1,d-1)==catalan(d)
    if d>=2: assert suffix(1,d-2)==catalan(d-1)
    if d>=3:
        count=sum(suffix(h3,d-3) for h2 in (1,2) for h3 in range(1,h2+1))
        assert count==catalan(d-1)+catalan(d-2)
    rows+=1
# Independent finite tests of actual slot encoding and both prefix constraints.
word_count=profile_count=0
for L in range(1,11):
    for js in product((1,2),repeat=L):
        w=''.join(map(str,js))
        if '11' in w or '222' in w:continue
        word_count+=1
        K=w.count('2'); b=sum(w[i:i+2]=='22' for i in range(L-1)); A=K-b
        assert b<=2*K-L+1
        seen=set()
        def visit(levels):
            global profile_count
            i=len(levels)-1
            if i==L:
                if levels[-1]!=0:return
                runs=[]; start=None
                for k,h in enumerate(levels):
                    if h and start is None:start=k
                    if not h and start is not None:
                        run=levels[start:k]; slot=start-1
                        assert js[slot]==2 and run[0]==1
                        if len(run)>=2 and js[slot+1]==1:assert run[1]==1
                        if len(run)>=3 and js[slot+1]==2:
                            assert js[slot+2]==1 and run[2]<=run[1]
                        runs.append((slot,run));start=None
                enc=tuple(runs); assert enc not in seen;seen.add(enc);profile_count+=1
                return
            for h in range(levels[-1]+js[i]):visit(levels+(h,))
        visit((0,))
# Explicit height-conditioned threshold. Phase controls carried from the frozen proof,
# repeated exactly at the larger q threshold to avoid extrapolation.
q=500000; P,Q=16785921,10590737; l2,h2=log_bounds(2)
assert a*(q+1)+6<6*(q+2)
assert a*z+6*z<3
assert F(q+3,q+2)**3 < 1+F(1,3125)
assert 1296*(q+2)**3*10**6<3**157
assert 6*(q+2)*10**6<3**q
assert p*(1-F(2,10**6))>p0
assert 3**12*10**6<3**q
assert gcd(P,Q)==1
assert F(P,Q)-F(1,Q**2)<l3/h2<=h3/l2<F(P,Q)+F(1,Q**2)
assert F(3,Q)<F(1,2*10**6)
assert 20*Q*(q+2)*10**6<3**q
assert 3**q>(6*10**6+1)*(2*q+3)
# Convex tangent and exact mechanical comparator.
assert 2**1307*245**40000<256**40000
assert 2**1307*6250**40000>6393**40000
assert 2**653*125000**20000>127861**20000
assert F(13,8*10**6)/(F(1,2)-F(1,2*10**6))<F(4,10**6)
assert (1+F(4,10**6))/(3*10**6)<F(1,10**6)
assert F(97139,100000)+F(5,10**6)<F(4857,5000)
assert p>F(13,200)>F(127,2000)
print('exact entropy, threshold, phase and comparator guards passed')
print('depth-count rows',rows,'increment words',word_count,'abstract profiles',profile_count)
print('t, C, E, B',t,C,E,B)
