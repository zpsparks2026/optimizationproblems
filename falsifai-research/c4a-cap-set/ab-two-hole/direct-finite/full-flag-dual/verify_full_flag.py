#!/usr/bin/env python3
"""Exact structural controls for the full-flag lift, not a source-table replay.
Enumerate binary subspaces in F2^5. Partition bits into blocks (1,1,2,1),
with middle two blocks selected as the toy window. Check the new implication:
cyclic rank-one edges all confined to the window force all types to be in
window unless all three types agree. No claim about rate or cap size.
"""
from itertools import combinations
import json
N=5
B=(1,1,2,1)
WIN=frozenset((1,2))

def ck(x,msg):
    if not x: raise RuntimeError(msg)

def plus(H,v): return frozenset(H|{x^v for x in H})

def profile(H):
    k=0; out=[]
    for w in B:
        out.append(frozenset((x>>k)&((1<<w)-1) for x in H if x&((1<<k)-1)==0));k+=w
    return tuple(out)

def change(P,Q):
    diff=[i for i in range(len(B)) if P[i]!=Q[i]]
    if len(diff)!=1: raise RuntimeError(('not rank one',P,Q))
    return diff[0]

def rank(H):return len(H).bit_length()-1

def quotient_reps(H):return [x for x in range(1,1<<N) if x==min(x^h for h in H)]

def blocks_rank(P,idx):return sum(rank(P[i]) for i in idx)

levels=[{frozenset((0,))}]
for r in range(N):
    levels.append({plus(H,v) for H in levels[-1] for v in range(1,1<<N) if v not in H})
profiles={H:profile(H) for level in levels for H in level}
ck([len(l) for l in levels]==[1,31,155,155,31,1],'subspace count')
summary=dict(subspaces=len(profiles),rank_one_pairs=0,distinct_type_pairs=0,same_type_pairs=0,ordered_triples=0,confined_cycles=0,confined_distinct=0,confined_two_equal=0,confined_all_equal=0,all_equal_outside=0,all_equal_inside=0,rank_trigger_checks=0,cyclic_rotation_checks=0)
# Two distinct cosets suffice to build a genuine rank-two extension of H.
# Check every directed cyclic order up to rotation, not just unordered triples.
for level in levels[:4]:
  for H in level:
    reps=quotient_reps(H); P=profiles[H]
    V={a:plus(H,a) for a in reps}; p={a:profiles[V[a]] for a in reps}
    d={a:change(P,p[a]) for a in reps}
    C={}
    for a,b in combinations(reps,2):
        Q=profiles[plus(V[a],b)]
        ca,cb=change(p[a],Q),change(p[b],Q)
        C[a,b],C[b,a]=ca,cb
        summary['rank_one_pairs']+=1
        if p[a]!=p[b]:
            summary['distinct_type_pairs']+=1
            ck(ca==d[b] and cb==d[a],'different-type target block')
        else:
            summary['same_type_pairs']+=1
            ck(ca==cb and ca>d[a],'same-type later block')
    for a,b,c in combinations(reps,3):
      for x,y,z in ((a,b,c),(a,c,b)):
        summary['ordered_triples']+=3
        if not all(C[i,j] in WIN for i,j in ((x,y),(y,z),(z,x))):continue
        summary['confined_cycles']+=1
        types={p[x],p[y],p[z]}
        ds={d[x],d[y],d[z]}
        if len(types)>1:
            summary['confined_distinct' if len(types)==3 else 'confined_two_equal']+=1
            ck(ds<=WIN,'nonconstant types must lead in window')
            # The toy analogue of h-3: the prefix of V equals that of H.
            # In the actual law this implies dim ker(prefix|H)=2.
            for i in (x,y,z):
                ck(p[i][0]==P[0],'prefix equality')
                ck(blocks_rank(p[i],(0,))==blocks_rank(P,(0,)),'prefix rank')
                ck(blocks_rank(P,WIN)<=rank(H)-blocks_rank(p[i],(0,)),'window rank bound')
                summary['rank_trigger_checks']+=1
        else:
            summary['confined_all_equal']+=1
            summary['all_equal_inside' if ds<=WIN else 'all_equal_outside']+=1
        for i,j,k in ((x,y,z),(y,z,x),(z,x,y)):
            ck(C[i,j] in WIN and C[j,k] in WIN and C[k,i] in WIN,'rotation')
            summary['cyclic_rotation_checks']+=1
# Negative controls: removing an edge-window requirement permits outside types;
# omitting the actual rank-trigger prefix equality can overstate the rank bound.
# H=0, distinct cosets 1,2,4 with types in blocks 0,1,2.
H=frozenset((0,)); vs=[plus(H,a) for a in (1,2,4)]
cc=[change(profiles[vs[i]],profiles[plus(vs[i],(1,2,4)[(i+1)%3])]) for i in range(3)]
ck(sum(i not in WIN for i in cc)==1,'outside control')
# A single common type can genuinely lead outside while all changes are inside.
# V=span(1), span(3), span(5); quotient directions later, first pivot outside.
vs=[plus(H,a) for a in (1,3,5)]
cc=[change(profiles[vs[i]],profiles[plus(vs[i],(1,3,5)[(i+1)%3])]) for i in range(3)]
ck(all(i in WIN for i in cc) and all(change(profiles[H],profiles[V])==0 for V in vs),'all equal outside control')
summary['controls']=2
print(json.dumps(summary,sort_keys=True,indent=2))
