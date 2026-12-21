#!/usr/bin/env python3
"""Exact interface check for Lu v2 fixed-history and score laws.
Original implementation; no third-party tables are embedded. Parameter values
are from the pinned public Tiruviluamala certificate; source row formula is Lu
arXiv:2611.30110v2 Table 1, (3.1)--(3.4), (4.1)--(4.2).
Not a native falsIF.ai execution or an independent human replay.
"""
from fractions import Fraction as F
from collections import Counter, defaultdict
from math import lcm
import json

P = dict(zip(('x','y','p','u','v','r'), map(lambda a: F(a,10**8),
       (5226272,4970677,51047286,16779382,33515325,116058277))))
J=3327; B=2300; W=207

def check(params=P, J=J, B=B, W=W):
    x,y,p,u,v,r = [params[k] for k in ('x','y','p','u','v','r')]
    assert 0<x<F(1,2) and 0<y<F(1,2) and 0<p<1 and 0<u<1 and 0<v<1 and r>0
    assert isinstance(J,int) and J>1 and isinstance(B,int) and B>1 and isinstance(W,int) and W>1
    z=F(1,J); d=(1-z)/(1+r); e=r*d
    # Reconstruct actual row grammar, independent of rate/packet routines.
    U=(7,14,19,25,28,37,41,42,50,52)
    rows={s:[] for s in 'RHM'}
    for s in 'RH':
        rows[s]=[('A',0,0)]+[('B',m,a) for m in U for a in (-1,1)]+[('C',0,a) for a in (-1,1)]
    rows['M']=[('D',63-(1<<i),a) for i in range(6) for a in (-1,1)]+[('E',63-m,0) for m in U]+[('Z',m,0) for m in (55,47,31)]
    def dest(row):
        t,m,a=row
        if m&32:return 'M'
        return 'H' if t in 'DZ' else 'R'
    by=Counter((s,row[0],dest(row)) for s,rr in rows.items() for row in rr)
    expected={'R':{'A:R':1,'B:M':10,'B:R':10,'C:R':2},'H':{'A:R':1,'B:M':10,'B:R':10,'C:R':2},'M':{'D:H':2,'D:M':10,'E:M':5,'E:R':5,'Z:H':1,'Z:M':2}}
    assert all({t+':'+j:n for (i,t,j),n in by.items() if i==s}==expected[s] for s in rows)
    type_mass={s:{('A','R'):a,('C','R'):a,('B','M'):(1-2*a)*p,('B','R'):(1-2*a)*(1-p)} for s,a in [('R',x),('H',y)]}
    type_mass['M']={('D','H'):d*u,('D','M'):d*(1-u),('E','R'):e*(1-p),('E','M'):e*p,('Z','H'):z*v,('Z','M'):z*(1-v)}
    assert all(sum(g.values())==1 and min(g.values())>0 for g in type_mass.values())
    # Stationary distribution from exact balance, then check every coordinate.
    h0=d*u+z*v
    r0=(e*(1-p)+h0*(1-(1-2*y)*p))/((1-2*x)*p)
    pi={'R':r0/(1+h0+r0),'H':h0/(1+h0+r0),'M':1/(1+h0+r0)}
    assert sum(pi.values())==1 and min(pi.values())>0
    assert all(sum(pi[s]*m for s,g in type_mass.items() for (_,j),m in g.items() if j==dst)==pi[dst] for dst in pi)
    # Three R strata, with tags at levels >=4. Their counts are forced by
    # H->B->R, then by the tag-1 stratum's B->R continuation quota.
    hbr=pi['H']*type_mass['H']['B','R']; rbr=type_mass['R']['B','R']
    strata=(hbr,hbr*rbr,pi['R']-hbr-hbr*rbr)
    assert min(strata)>0 and sum(strata)==pi['R']
    # A single denominator makes all quotas integral at arbitrary height;
    # first two boundary strata are merged/split without new denominators.
    counts=list(pi.values())+list(strata)
    for a in (*strata,pi['R'],pi['R']-hbr):
        counts += [a*m for m in type_mass['R'].values()]
    for s in 'HM':counts += [pi[s]*m for m in type_mass[s].values()]
    N=lcm(W,*(a.denominator for a in counts),pi['M'].denominator*J*(B-1))
    assert N%W==0 and all((N*a).denominator==1 for a in counts)
    assert int(N*pi['M'])%(J*(B-1))==0
    # Independent exact score-pair and leaf count by summing physical rows.
    q=defaultdict(F); leaf=defaultdict(F)
    for s,rr in rows.items():
        for t,m,a in rr:
            n=by[s,t,dest((t,m,a))]
            w=pi[s]*type_mass[s][t,dest((t,m,a))]/n
            def Y(delta):
                b=delta*a
                return 6*b-2+9*(s=='R' and t=='B' and b==-1)+18*(t=='C' and b==-1)+18*(t=='Z')
            q[tuple(sorted((Y(-1),Y(1))))]+=w
            for i in range(5):
                kind='O' if not (m>>i)&1 else ('T' if t=='Z' and i<3 else 'M')
                leaf[kind]+=w
    q_order=[(-2,-2),(1,4),(4,10),(-8,4),(16,16)]
    q_direct=[q[x] for x in q_order]
    assert sum(q_direct)==1 and min(q_direct)>0
    q_formula=[pi['R']*x+pi['H']*y+pi['M']*e,pi['R']*(1-2*x),pi['R']*x+pi['H']*y,pi['M']*d+pi['H']*(1-2*y),pi['M']*z]
    assert q_direct==q_formula
    bm=pi['R']*(1-2*x)+pi['H']*(1-2*y)
    lo=5*(1-pi['M']-bm)+bm*(2+p)+pi['M']*(e*(2+p)+d*(1-u)+z*(1-v))
    lt=3*pi['M']*z
    assert leaf=={'O':lo,'T':lt,'M':5-lo-lt} and sum(leaf.values())==5
    p1,p2=strata[0]/pi['R'],strata[1]/pi['R']
    # RB is assigned the same conditional fraction in every stratum.
    assert p1==h0*(1-2*y)*(1-p)/r0 and p2==p1*(1-2*x)*(1-p)
    assert p1>0 and p2>0 and p1+p2<1
    # A 7-category sampling population; the RB tags split one score class.
    cats=[q_direct[0],q_direct[1]*p1,q_direct[1]*p2,q_direct[1]*(1-p1-p2),*q_direct[2:]]
    assert sum(cats)==1 and all(c>0 for c in cats)
    N=lcm(N,*(a.denominator for a in cats)); assert N%W==0
    assert all((N*a).denominator==1 for a in cats)
    # Ordered packet sample type probabilities converge to the product law:
    # exact ratio formula tested on finite sample prefixes with common quotas.
    prefix=(1,2,3,1,0,4,5,6)
    prod=F(1); seen=Counter()
    for j,i in enumerate(prefix):
        prod*=F(int(N*cats[i])-seen[i],N-j); seen[i]+=1
    iid=F(1)
    for i in prefix:iid*=cats[i]
    # For N sufficiently large, |conditional probability - c_i|<=j/(N-j).
    # Telescoping products in [0,1] yields this bound for any ordered prefix.
    assert abs(prod-iid)<=sum(F(j,N-j) for j in range(len(prefix)))
    return {'row_counts':{s:len(rr) for s,rr in rows.items()},'row_destinations':expected,'stationary':{k:str(a) for k,a in pi.items()},'R_strata':list(map(str,strata)),'tag_probabilities':list(map(str,(p1,p2))),'score_probabilities':list(map(str,q_direct)),'leaf_means':{k:str(a) for k,a in leaf.items()},'common_N':str(N),'common_N_digits':len(str(N)),'marked_blocks':str(int(N*pi['M'])//(J*(B-1))),'N_multiple_packet_width':N%W==0,'packet_prefix_error_bound_verified':True}

if __name__=='__main__':
    result=check(); controls=[]
    for name,kw in [('zero-probability transition',{'params':dict(P,p=F(0))}),('invalid layout',{'B':1}),('empty packet',{'W':0})]:
        try:check(**kw)
        except AssertionError:controls.append(name)
        else:raise AssertionError('negative control accepted: '+name)
    result['rejected_controls']=controls
    print(json.dumps(result,indent=2))
