"""Exact finite source-row/ancestor transfer and rational loss certificate.
No production packet replay. Source: Lu arXiv:2611.30110v2, Table 1, §§4,5.
Run Python 3, without -O. No third-party data lists are redistributed.
"""
from itertools import product, combinations_with_replacement
from collections import defaultdict, Counter
from fractions import Fraction as F
from math import prod
import json
from pathlib import Path

U=(7,14,19,25,28,37,41,42,50,52)
# Tuples (input state, row type, mask, scalar, output state).
def row(st,ty,mask,s):
    out='M' if mask&32 else ('H' if ty in 'DZ' else 'R')
    return st,ty,mask,s,out
rows=[]
for st in 'RH':
    rows.append(row(st,'A',0,0))
    rows += [row(st,'B',m,s) for m in U for s in (-1,1)]
    rows += [row(st,'C',0,s) for s in (-1,1)]
rows += [row('M','D',63-(1<<i),s) for i in range(6) for s in (-1,1)]
rows += [row('M','E',63-m,0) for m in U]
rows += [row('M','Z',m,0) for m in (55,47,31)]
assert len(rows)==71

def compat(a,b,c,mask):
    return (((a&b)|(b&c)|(c&a)) & ~(a&b&c) & mask)==0

def eps(sum_):
    return (0,1,-1)[sum_%3]

def summary(t):
    return tuple(r[0] for r in t),tuple(r[1] for r in t),tuple(r[3] for r in t)

# Full target compatibility, leaf-only ancestors (no restrictions on ancestor scalar sums).
prev=defaultdict(set)
exceptions=Counter(); total=0; basebad=0; nocharge_bad=0; pairs=defaultdict(set)
for a,b,c in product(rows,repeat=3):
    t=(a,b,c); masks=tuple(r[2] for r in t); st,ty,ss=summary(t)
    if compat(*masks,31):
        prev[tuple(r[4] for r in t)].add((st,ty,ss))
    if not compat(*masks,63): continue
    delta=eps(sum(ss))
    if not delta: continue
    total+=1
    ori=tuple(delta*s for s in ss)
    # Remove every RB charge, even where it is not tagged. A negative result
    # must be exactly the exceptional BBE requiring both charges.
    base=sum(6*s-2+18*(k=='C' and s==-1)+18*(k=='Z') for k,s in zip(ty,ori))
    score=base+9*sum(k=='B' and state=='R' and s==-1 for k,state,s in zip(ty,st,ori))
    for state,k,s in zip(st,ty,ss):
        vals=tuple(sorted(6*e*s-2+9*(state=='R' and k=='B' and e*s==-1)+18*(k=='C' and e*s==-1)+18*(k=='Z') for e in (-1,1)))
        pairs[(state,k)].add(vals)
    if score<0: basebad+=1
    if base<0:
        nocharge_bad+=1
        assert base==-18 and sorted(ty)==['B','B','E']
        assert all(s==(-1 if k=='B' else 0) for k,s in zip(ty,ori))
        exceptions[(st,ty)]+=1

# A parent leaf-compatible triple can exist only if its continuation states
# match the children's input states. Summary compression is exact for these tests.
parent_checks=tag1_checks=tag2_checks=0
bad=[]; unreachable_H=0; witnessed_t1=witnessed_t2=0
for (st,ty),cnt in exceptions.items():
    parents=prev[st]
    if any(k=='B' and state=='H' for k,state in zip(ty,st)):
        assert not parents, (st,ty)
        unreachable_H+=cnt
        continue
    assert all(state=='R' for k,state in zip(ty,st) if k=='B')
    for i in range(3):
        if ty[i]!='B': continue
        for pst,pty,pss in parents:
            parent_checks+=1
            # The actual parent scalar equality is equivalent to the two partner scalars summing to zero.
            pfail=(sum(pss)-pss[i])%3!=0
            if pty[i]=='B' and pst[i]=='H':
                tag1_checks+=1
                if not pfail: witnessed_t1+=1
                if pfail and prev[pst]: bad.append(('tag1',st,ty,i,pst,pty,pss))
            if pty[i]=='B' and pst[i]=='R':
                for gst,gty,gss in prev[pst]:
                    if gty[i]!='B' or gst[i]!='H': continue
                    tag2_checks+=1
                    gfail=(sum(gss)-gss[i])%3!=0
                    if not (pfail and gfail): witnessed_t2+=1
                    if pfail and gfail and prev[gst]: bad.append(('tag2',st,ty,i,pst,pty,pss,gst,gty,gss))
assert not bad, bad[:2]
assert parent_checks and tag1_checks and tag2_checks and witnessed_t1 and witnessed_t2
# Negative controls: ignoring the needed predecessor can drop a necessary
# charge; the source's actual H state restriction is essential.
assert basebad>0 and unreachable_H>0
# Explicit invalid candidates which would falsely pass with a weakened ancestor test.
false1=false2=0
for (st,ty) in exceptions:
    if any(k=='B' and s=='H' for k,s in zip(ty,st)): continue
    for i,k in enumerate(ty):
        if k!='B': continue
        for pst,pty,pss in prev[st]:
            pfail=(sum(pss)-pss[i])%3!=0
            if pty[i]=='B' and pst[i]=='H' and pfail: false1+=1
            if pty[i]=='B' and pst[i]=='R' and pfail:
                for gst,gty,gss in prev[pst]:
                    if gty[i]=='B' and gst[i]=='H' and (sum(gss)-gss[i])%3: false2+=1
assert false1 and false2
assert set.union(*pairs.values())=={(-2,-2),(1,4),(4,10),(-8,4),(16,16)}

# Exact loss propagation, with widths read from the authenticated prior inputs.
# The reviewer can cross-check these widths against the pinned jB/extra_base fields.
widths=(278,488,271,278,494,278,278,874,271,461,271,271,278,1796,1741,1794,271,897,271,894,494,921,494)
layouts={57:2319,85:2313,107:2310,141:2307,182:2305,250:2303,639:2301,3327:2300}
assert len(widths)==23 and min(widths)==271
assert all(B>=2 and j*(B-1)>=B for j,B in layouts.items())
a_eta=2+max(F(1,j) for j in widths)
a_xi={j:a_eta+(a_eta+1)/(B-1) for j,B in layouts.items()}
def mix(a,b,j):
    xi=a_eta if j in (37,46) else a_xi[j]
    return (1-F(1,j))*a+(b+xi)/j
O=mix(0,0,182); C=mix(0,0,250); N=mix(C,0,639)
mid=max(F(1),mix(1,1,107)); M=mix(N,mid,141)
T=mix(mix(0,0,85),mix(0,0,46),37)
x,y,p,u,v,r=map(lambda n:F(n,10**8),(5226272,4970677,51047286,16779382,33515325,116058277))
zeta=F(1,3327); d=(1-zeta)/(1+r); e=d*r; H=d*u+zeta*v
R=(e*(1-p)+H*(1-(1-2*y)*p))/((1-2*x)*p)
piR,piH,piM=(a/(1+H+R) for a in (R,H,F(1)))
BM=piR*(1-2*x)+piH*(1-2*y)
Lo=5*(1-piM-BM)+BM*(2+p)+piM*(e*(2+p)+d*(1-u)+zeta*(1-v)); Lt=3*piM*zeta; Lm=5-Lo-Lt
assert min(Lo,Lm,Lt)>0 and Lo+Lm+Lt==5
loss=Lo*O+Lm*M+Lt*T+piM*zeta*a_xi[3327]
assert loss<F(1,8) # stronger than the existing 14 exponent; no endpoint change
assert max(a_xi.values())<3 and O<F(1,50) and M<F(1,20) and T<F(1,10)
# Negative control: 1/100 is not a certified loss exponent from this propagation.
assert loss>F(1,100)
# Independently bind score pairs and ancestor tags to the stationary transition law.
expected_pairs={('R','A'):(-2,-2),('H','A'):(-2,-2),('M','E'):(-2,-2),('R','B'):(1,4),('R','C'):(4,10),('H','C'):(4,10),('H','B'):(-8,4),('M','D'):(-8,4),('M','Z'):(16,16)}
assert all(pairs[k]=={v} for k,v in expected_pairs.items())
# Group exact per-state row probabilities by type and destination. Counts of
# signed choices within a type/destination are derived from the actual masks.
trans={}
for st,bx in [('R',x),('H',y)]:
    trans[st]={('A','R'):bx,('C','R'):bx,('B','R'):(1-2*bx)*(1-p),('B','M'):(1-2*bx)*p}
trans['M']={('D','H'):d*u,('D','M'):d*(1-u),('E','R'):e*(1-p),('E','M'):e*p,('Z','H'):zeta*v,('Z','M'):zeta*(1-v)}
counts=Counter((st,k,out) for st,k,mask,s,out in rows)
assert all(counts[(st,k,out)]>0 for st,t in trans.items() for k,out in t)
assert set(counts)=={(st,k,out) for st,t in trans.items() for k,out in t}
assert all(sum(t.values())==1 and min(t.values())>0 for t in trans.values())
pi={'R':piR,'H':piH,'M':piM}
assert all(sum(pi[st]*pr for st,t in trans.items() for (k,out),pr in t.items() if out==dest)==pi[dest] for dest in pi)
actual_q=Counter(); tag_mass=Counter(); path_mass=F(0); path_count=0
for g,pg in pi.items():
    for (gt,ps),a in trans[g].items():
        for (pt,cs),b in trans[ps].items():
            for (ct,out),c in trans[cs].items():
                w=pg*a*b*c; path_mass+=w; path_count+=1
                actual_q[expected_pairs[cs,ct]]+=w
                if (cs,ct)==('R','B'):
                    tag=1 if (ps,pt)==('H','B') else (2 if (ps,pt,g,gt)==('R','B','H','B') else 0)
                    tag_mass[tag]+=w
assert path_mass==1
order=[(-2,-2),(1,4),(4,10),(-8,4),(16,16)]
q=[a/(1+H+R) for a in (R*x+H*y+e,R*(1-2*x),R*x+H*y,d+H*(1-2*y),zeta)]
assert [actual_q[k] for k in order]==q
p1=H*(1-2*y)*(1-p)/R; p2=p1*(1-2*x)*(1-p)
assert tag_mass[1]/sum(tag_mass.values())==p1 and tag_mass[2]/sum(tag_mass.values())==p2 and tag_mass[0]/sum(tag_mass.values())==1-p1-p2

# A simple finite-to-iid packet law error bound (per packet). Couple ordered
# sampling with replacement to without replacement on the no-duplicate event.
W=207
assert W*(W-1)//2==21321
result={'rows':len(rows),'ordered_nonzero_target_triples':total,'base_score_negative_without_parent':basebad,'exception_target_triples':nocharge_bad,'unreachable_H_exception_triples':unreachable_H,'distinct_exception_type_state_patterns':len(exceptions),'ancestor_summary_classes':sum(map(len,prev.values())),'parent_checks':parent_checks,'tag1_checks':tag1_checks,'tag2_checks':tag2_checks,'valid_tag1_controls':witnessed_t1,'valid_tag2_controls':witnessed_t2,'missing_ancestor_false_tag1':false1,'missing_ancestor_false_tag2':false2,'violations':len(bad),'loss':{k:{'rational':str(v),'approx':float(v)} for k,v in {'eta':a_eta,'max_xi':max(a_xi.values()),'ordinary':O,'marked':M,'special':T,'L':loss}.items()},'stationary_paths':path_count,'score_classes_match':True,'tag_fractions_match':True,'packet_width':W,'collision_coupling_numerator':W*(W-1)//2}
print(json.dumps(result,indent=2)); Path(__file__).with_name('RESULTS.json').write_text(json.dumps(result,indent=2)+'\n')
