#!/usr/bin/env python3
from oracle import *
from itertools import combinations, permutations
from fractions import Fraction as F
import random,json
from pathlib import Path

def det(M):
    if len(M)==1:return M[0][0]
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)))

def physical(d,h,A,B,C,D):
    a=d/2;c=h/2;b=1-a;e=1-c
    G=[[a,0,A,B],[0,b,C,D],[A,C,c,0],[B,D,0,e]]
    return all(A+t*B+s*C+s*t*D<=F(1,2) for t in [-1,1] for s in [-1,1]) and all(det([[G[i][j] for j in I] for i in I])>=0 for k in range(1,5) for I in combinations(range(4),k))

def replay_witness(d,h,A,D,qB,qC,L,w):
    if w['kind']!='radial_witness': return False
    s=F(w['s']);t=F(w['t']);U,V=(F(1),t) if w['chart']=='B' else (t,F(1))
    a=d/2;c=h/2;b=1-a;e=1-c;W=F(1,2)-A
    # Direct principal-minor tests: every nonzero term of each principal determinant
    # contains an even total number of B,C factors. Evaluate via permutation expansion.
    G=[[a,0,A,U],[0,b,V,D],[A,V,c,0],[U,D,0,e]]
    special={(0,3),(3,0),(1,2),(2,1)}
    for k in range(1,5):
        for I in combinations(range(4),k):
            total=F(0)
            for perm in permutations(I):
                sign=(-1)**sum(perm[i]>perm[j] for i in range(k) for j in range(i+1,k))
                v=F(sign); power=0
                for i,j in zip(I,perm):v*=G[i][j];power+=((i,j) in special)
                if v: assert power%2==0;total+=v*s**(power//2)
            assert total>=0
    assert W>=abs(D) and s*(U+V)**2<=(W-D)**2 and s*(U-V)**2<=(W+D)**2
    assert s*(qB*U*U+qC*V*V)>L
    return True

def main():
    rng=random.Random(29121620);count={'known_exact':0,'strict_boundary_rejections':0,'singular':0,'exact_grid_implications':0,'radial_witness_replays':0,'symmetry':0,'interval_enclosures':0,'invalid_inputs':0,'root_isolation_controls':0}
    # Known exact price and strict tests, including angular saturation and sign cases.
    # a=c=.05, b=e=.95. At D=.5, B=-C and B²<=.0225. At D=0 independent PSD caps attain.
    cases=[('0.1','0.1',0,'0.5',3,2,'0.1125'),('0.1','0.1',0,'-0.5',3,2,'0.1125'),('0.1','0.1',0,'0.5',3,-2,'0.0225'),('0.1','0.1',0,'0.5',-3,2,0),('0.1','0.1',0,0,3,2,'0.2375'),('0.1','0.1',0,0,-3,2,'0.095'),('0.1','0.1','0.05',0,3,2,0),('0','0.1',0,0,3,2,'0.1'),('0.1','0',0,0,3,2,'0.15'),('0','0',0,0,3,2,0),('0.1','0.1',0,0,0,0,0)]
    for case in cases:
        d,h,A,D,qB,qC,L=map(F,case)
        ok,w=price_test(d,h,A,D,qB,qC,L);assert ok,(case,w);count['known_exact']+=1
        ok,w=price_test(d,h,A,D,qB,qC,L-F(1,1000000));assert not ok,(case,w);count['strict_boundary_rejections']+=1
        if replay_witness(d,h,A,D,qB,qC,L-F(1,1000000),w):count['radial_witness_replays']+=1
        if d*h/4==A*A:count['singular']+=1
    # Isolated roots are not strict witnesses; narrow open intervals are retained.
    e=F(1,10**8)
    for ps,exp in [([T-1,1-T],False),([-(T-F(1,3))**2],False),([(T-F(1,3))*(F(1,3)+e-T)],True),([T*T-1],False),([1-T*T],True),([T*(T-1),-T],True),([T*T],True)]:
        assert (strict_witness(ps) is not None)==exp;count['root_isolation_controls']+=1
    examples=[]
    for i in range(72):
        d=F(rng.choice([1,4,9,12]),100);h=F(rng.choice([1,4,9,12]),100)
        # A rational interior (or zero), D a rational angular fraction.
        A=F(rng.randrange(-10,11),1000)
        if A*A>d*h/4:A=F(0)
        D=(F(1,2)-A)*F(rng.choice([-10,-9,-5,0,5,9,10]),10)
        qB=F(rng.randrange(-20,21),3);qC=F(rng.randrange(-20,21),3)
        lo,hi=enclosure(d,h,A,D,qB,qC,bits=12)
        assert price_test(d,h,A,D,qB,qC,hi)[0]
        if lo>0:
            ok,w=price_test(d,h,A,D,qB,qC,lo);assert not ok
            if replay_witness(d,h,A,D,qB,qC,lo,w):count['radial_witness_replays']+=1
        count['interval_enclosures']+=1
        for d1,h1,A1,D1,u,v in [(d,h,A,-D,qB,qC),(h,d,A,D,qC,qB)]:
            assert price_test(d1,h1,A1,D1,u,v,hi)[0]
            if lo>0:assert not price_test(d1,h1,A1,D1,u,v,lo)[0]
            count['symmetry']+=1
        # Independent exact grid: any physical atom must satisfy oracle's upper bound.
        for B,C in [(F(rng.randrange(-26,27),100),F(rng.randrange(-26,27),100)) for _ in range(48)]+[(F(0),F(0))]:
            if physical(d,h,A,B,C,D):
                val=qB*B*B+qC*C*C;assert val<=hi;count['exact_grid_implications']+=1
                if val>0:
                    ok,w=price_test(d,h,A,D,qB,qC,val-F(1,100000));assert not ok
                    if replay_witness(d,h,A,D,qB,qC,val-F(1,100000),w):count['radial_witness_replays']+=1
        if i<6:examples.append(dict(d=str(d),h=str(h),A=str(A),D=str(D),qB=str(qB),qC=str(qC),lo=str(lo),hi=str(hi)))
    for args in [(F(14,100),F(1,10),0,0,1,1,1),(F(1,10),F(1,10),F(1,10),0,1,1,1),(F(1,10),F(1,10),0,F(3,5),1,1,1),(0.1,F(1,10),0,0,1,1,1)]:
        try:price_test(*args);raise AssertionError('invalid input accepted')
        except (ValueError,TypeError):count['invalid_inputs']+=1
    out={'scope':'exact rational fixed-(d,h,A,D) arbitrary-sign mixed quadratic price decision and enclosures; not full cone or unrestricted kissing bound','checks':count,'examples':examples}
    Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
