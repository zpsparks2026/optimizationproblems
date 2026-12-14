#!/usr/bin/env python3
"""Exact polynomial binding of the actual four forest step topologies.
No price search, source tables, native receipts, or external code.
Variables A,C are beta times the two simultaneous acceptance floors.
X,Y are marked and ordinary *normalized zero* weights.
I,J are initial nonzero/zero masses, used to bind matrix orientation.
"""
from collections import Counter
from itertools import product
import json
assert __debug__
N=6; zero=(0,)*N

def const(n): return {zero:n} if n else {}
def var(i): return {tuple(int(j==i) for j in range(N)):1}
def add(*ps):
    q=Counter()
    for p in ps:q.update(p)
    return dict(+q)
def mul(p,q):
    r=Counter()
    for e,a in p.items():
        for f,b in q.items():r[tuple(i+j for i,j in zip(e,f))]+=a*b
    return dict(+r)
def times(n,p):return mul(const(n),p)
def power(p,n):
    q=const(1)
    for _ in range(n):q=mul(q,p)
    return q
A,C,X,Y,I,J=map(var,range(N));one=const(1);nil={}

# Independent truncated generating function [t^0],[t^1] of
# product_i (nonzero_mass_i + t * zero_mass_i), no divisions.
def node(inputs):
    h0,h1=one,nil
    for u,v in inputs:h0,h1=mul(h0,u),add(mul(h1,u),mul(h0,v))
    return mul(A,h1),mul(C,h0)

def topology(kind,steps):
    nodes=[];leaves={'init':('initial',0)};prev='init'
    def fresh(k,t,l):
        out=[]
        for _ in range(k):
            name=f'leaf{len(leaves)}';leaves[name]=(t,l);out.append(name)
        return out
    for step in range(steps):
        if kind=='s':ins=[prev]+fresh(251,'x',step);arity=252;layer=step
        elif kind=='v':ins=[prev]+fresh(640,'x',step);arity=641;layer=step
        elif kind=='ray1':ins=[prev]+fresh(137,'x',2*step+1)+fresh(6,'y',2*step+1);arity=144;layer=2*step+1
        elif kind=='ray2':
            bottoms=[]
            for j in range(3):
                name=f'node{len(nodes)}'; nodes.append((name,2*step,183,fresh(3,'x',2*step)+fresh(180,'y',2*step)));bottoms.append(name)
            ins=[prev]+bottoms+fresh(178,'y',2*step+1);arity=182;layer=2*step+1
        else:raise ValueError(kind)
        prev=f'node{len(nodes)}';nodes.append((prev,layer,arity,ins))
    return leaves,nodes,prev

def validate_eval(leaves,nodes,root):
    mass={name:(I,J) if t=='initial' else (one,X if t=='x' else Y) for name,(t,_) in leaves.items()}
    lay={name:-1 for name in leaves};used=Counter()
    for name,layer,b,children in nodes:
        assert name not in mass and len(children)==b and b in (144,182,183,252,641)
        assert all(ch in mass and lay[ch]<layer for ch in children)
        used.update(children); assert max(used.values())==1
        mass[name]=node([mass[ch] for ch in children]);lay[name]=layer
    assert set(mass)==set(used)|{root} and root not in used
    return mass[root]

def formula(kind):
    if kind=='s': return times(251,mul(A,X)),A,C
    if kind=='v': return times(640,mul(A,X)),A,C
    if kind=='ray1':return mul(A,add(times(137,X),times(6,Y))),A,C
    u=mul(A,add(times(3,X),times(180,Y)));v=C
    return mul(A,add(times(3,mul(v,power(u,2))),times(178,mul(Y,power(u,3))))),mul(A,power(u,3)),mul(C,power(u,3))

def matrix_apply(m,uv):
    a,b,c=m;u,v=uv;return add(mul(a,u),mul(b,v)),mul(c,u)

counts={};equations=0;controls=0
expected={'s':(251,0,1),'v':(640,0,1),'ray1':(137,6,1),'ray2':(9,718,4)}
for k,(nx,ny,nn) in expected.items():
    for d in (1,2,3):
        leaves,nodes,root=topology(k,d)
        assert Counter(t for t,_ in leaves.values())==Counter({t:n for t,n in [('initial',1),('x',nx*d),('y',ny*d)] if n})
        assert len(nodes)==nn*d
        got=validate_eval(leaves,nodes,root)
        want=(I,J)
        for _ in range(d):want=matrix_apply(formula(k),want)
        assert got==want;equations+=2
    counts[k]={'fresh_marked_or_inner':nx,'fresh_ordinary':ny,'nodes_per_step':nn,'steps_checked':[1,2,3],'symbolic_terms_at_step_3':list(map(len,got))}
    leaves,nodes,root=topology(k,1)
    # Duplicate input creates a reused physical coordinate; preserve arity.
    bad=list(nodes);name,layer,b,children=bad[0];bad[0]=(name,layer,b,[children[0]]+children[:-1])
    try:validate_eval(leaves,bad,root)
    except AssertionError:controls+=1
    else:raise AssertionError('aliased physical leaf accepted')
    # Wrong arity must fail independent of any numerical price.
    bad=list(nodes);bad[0]=(name,layer,b,children[:-1])
    try:validate_eval(leaves,bad,root)
    except AssertionError:controls+=1
    else:raise AssertionError('missing physical leaf accepted')
    # Exchange input zero/nonzero matrix columns: generic symbolic states differ.
    assert matrix_apply(formula(k),(I,J))!=matrix_apply(formula(k),(J,I));controls+=1
# Independent exact count-pair partition: determinant and fractional remainder.
D=131072;det=137*718-6*9;assert det==98312
# Integer numerator Euclidean division proves remainder bounds for every
# in-cone pair; test actual boundary, mixed, and huge count pairs as controls.
cone_checks=0
for u,w,ru,rw in product((0,1,17,10**20),(0,1,13,10**21),(0,D-1),(0,D-1)):
    a=137*(u*D+ru)+9*(w*D+rw);b=6*(u*D+ru)+718*(w*D+rw)
    i=(718*a-9*b)//(det*D);j=(137*b-6*a)//(det*D)
    ra=a-D*(137*i+9*j);rb=b-D*(6*i+718*j)
    assert (i,j)==(u,w) and 0<=ra<146*D and 0<=rb<724*D;cone_checks+=1
# Loss contributions from actual physical fiber lift and cone leftovers.
loss={'seed_translate_exponent_per_d':2+4+2,'seed_zero_fiber_extra':1,'s_exponent_per_d':4*251,'v_exponent_per_d':2*640,'p_exponent_per_d':146,'q_exponent_per_d':724}
assert sum(loss[k] for k in ('s_exponent_per_d','v_exponent_per_d','p_exponent_per_d','q_exponent_per_d'))==3154
# These are full source arities, not toy probabilistic examples.
print(json.dumps({'scope':'actual four production forest step topology, exact symbolic lower transfer; not a native receipt or proof of the source node law','counts':counts,'symbolic_matrix_equalities':equations,'malformed_topology_and_orientation_controls':controls,'cone_partition_examples':cone_checks,'cone_determinant':det,'loss':loss},indent=2))
