"""Author-side exact controls for conditional structural occupation theorem.
No native execution, no full Collatz search, no source dependency.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

p,a,alpha_hi=F(13,200),F(128,25),F(317,200)
t,C,B=F(9,100),F(10,9),F(11,10)
assert C==1+t*C*C and B==1+t*C and 1<C<2 and 1<B<C and 3*t<1
assert 2**3<3**2 and 3**200<2**317
# 625*a*( (2*alpha_hi-3)ln C + (2-alpha_hi)ln B - p ln t ) < 625 ln 3
exps=[625*a*(2*alpha_hi-3),625*a*(2-alpha_hi),625*a*p]
assert exps==[544,1328,208]
assert (C**544)*(B**1328)/t**208 < 3**625
# Positive separation and comparison with the exact previous asymptotic endpoint.
assert 4*14<3**(14//2-1) and 4*15<3**(15//2-1)
# On w -> w+2, RHS triples while LHS grows by factor <=16/14.
assert 16<3*14
assert 1-F(5,8)*p*F(693,1000)<F(243,250)
assert 639**4000 > 2**127*625**4000
# Improved convex pairing endpoint: 1 - 5/4(2^(13/400)-1) < 2429/2500.
assert 2**13*3125**400 > 3196**400
# Tangent condition: (5/8) 2^(13/400) < 32/49.
assert 2**13*245**400 < 256**400
# ln2 > .693 using finite atanh sum, no floating-point guard.
assert 2*sum(F(1,3)**(2*k+1)/(2*k+1) for k in range(5))>F(693,1000)
# Catalan counts and restricted slot generating functions; enumerate actual level
# profiles for all no-adjacent-one increment words of length at most 10.
N=10
cat=[comb(2*d,d)//(d+1) for d in range(N+1)]
restricted=[1]+cat[:N]
def conv(u,v):
    return [sum(u[j]*v[d-j] for j in range(d+1)) for d in range(N+1)]
words=profiles=coefficient_checks=slot_checks=0
for L in range(1,N+1):
    for J in product((1,2), repeat=L):
        if any(x==y==1 for x,y in zip(J,J[1:])):continue
        K=J.count(2); b=sum(x==y==2 for x,y in zip(J,J[1:])); A=K-b
        assert A<=L-K+1 and b<=2*K-L+1
        full=[1]+[0]*N
        for i,j in enumerate(J):
            if j==2:full=conv(full,cat if i+1<L and J[i+1]==2 else restricted)
        counts=[0]*(N+1)
        def visit(i,e,k,levels):
            global profiles,slot_checks
            if i==L:
                if e!=0:return
                counts[k]+=1;profiles+=1
                # Encode positive runs at their actual start slots and decode.
                slots={}; j=1
                while j<=L:
                    if levels[j]==0:j+=1;continue
                    start=j; run=[]
                    assert J[start-1]==2 and levels[start]==1
                    while j<=L and levels[j]>0:run.append(levels[j]);j+=1
                    if len(run)>=2 and J[start]==1:assert run[1]==1
                    slots[start]=run;slot_checks+=1
                decoded=[0]*(L+1)
                for s,run in slots.items():decoded[s:s+len(run)]=run
                assert decoded==levels
                return
            for ep in range(e+J[i]):visit(i+1,ep,k+(ep>0),levels+[ep])
        visit(0,0,0,[0]);words+=1
        for d in range(L+1):
            assert counts[d]<=full[d];coefficient_checks+=1
# Negative control: treating a 2,2 start as restricted loses possible depth 1,2.
assert cat[2]==2 and restricted[2]==1
print('exact entropy, phase separation and algebraic comparator guards passed')
print('words',words,'profiles',profiles,'coefficient checks',coefficient_checks,'run slot checks',slot_checks)
print('rational upper limit',1-F(5,8)*p*F(693,1000),'less than',F(243,250))
