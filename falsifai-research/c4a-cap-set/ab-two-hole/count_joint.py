"""Independent exact integer joint-score counting and small brute-force checks.
No source datasets. Row masks as printed in Tao 4a; proof parameters pinned in HANDOFF.
This is an unweighted count / scalar-choice check, not the physical capacity proof.
"""
from collections import defaultdict
from itertools import product
import json, sys
ROWS=(209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78)
BLOCK=236
H1=(1,1,1,2,2,2); H2=(2,2,2,1,1,1)
REAL7=(2,3,5,6,7)
def bit(r,j): return r>>j&1
def atom(r,l):
    i,j=bit(r,0),1-bit(r,1)
    h=1-bit(r,4); m=sum(bit(r,k) for k in REAL7)
    p=3*(i+j)-2; q=abs(i-j)-2*h*(i+j-1); d=i-j
    a,c=(bit(r,1),1-bit(r,0)) if l else (i,j)
    return a,c,(3*q if l else 4*p-2*d),(4*p if l else 3*q-4*d),(i,j,m,h)
T=tuple(sorted({atom(r,0)[4] for r in ROWS if r!=BLOCK}))
assert T==((0,0,0,0),(0,0,3,1),(0,1,3,0),(1,0,2,1),(1,1,2,0),(1,1,4,1))
def edges(layout,s,t,holes,p,mode):
    g=defaultdict(int)
    for r in ROWS:
        if p==holes[0][0] and bit(r,holes[0][1])!=s: continue
        if p==holes[1][0] and 1-bit(r,holes[1][1])!=t: continue
        a,c,lo,hi,ty=atom(r,layout[p]); h=-1 if r==BLOCK else T.index(ty)
        if mode=='count': w=1
        elif mode=='scalar': w=2-bit(r,4)
        elif mode=='rational':
            omit=holes[0][1] if p==holes[0][0] else holes[1][1] if p==holes[1][0] else -1
            bs=[bit(r,j) for j in REAL7 if j!=omit]; m=sum(bs)
            # normalized weights 3/5 and 7/6, scalar 5*(2-b4)/11;
            # common denominator 30^len(bs)*11 at this position.
            w=18**m*35**(len(bs)-m)*5*(2-bit(r,4))
        elif callable(mode): w=mode(p,r)
        else: raise ValueError(mode)
        g[a,c,lo,hi,h,r==BLOCK]+=w
    return tuple((*key,w) for key,w in g.items())
def exact_joint(layout,s,t,holes,mode='count',reverse=False,mutant=None):
    # state: (initial, current, first physical row type, score1, score2, blocked)
    # A blocked state needs no head/scores; exact aggregation uses -1,0,0.
    dp={(a,a,-1,0,0,False):1 for a in (0,1)}
    pseq=range(len(layout)-1,-1,-1) if reverse else range(len(layout))
    max_states=0
    for p in pseq:
        es=edges(layout,s,t,holes,p,mode); nd=defaultdict(int)
        by=[[],[]]
        for a,c,lo,hi,h,b,w in es:
            if reverse:a,c=c,a
            by[a].append((c,lo,hi,h,b,w))
        for (initial,current,head,lo0,hi0,blocked),z in dp.items():
            for c,lo,hi,h,b,w in by[current]:
                if blocked or b: key=(initial,c,-1,0,0,True)
                else: key=(initial,c,h if p==0 or mutant=='last_head' else head,lo0+lo,hi0+hi,False)
                nd[key]+=z*w
        dp=nd; max_states=max(max_states,len(dp))
    out=[0]*5 # unrestricted, fail1 (unblocked), fail2, both, accepted
    for (a,c,h,lo,hi,b),z in dp.items():
        if a!=c and mutant!='open':continue
        out[0]+=z
        if b: out[4]+=z; continue
        x=lo<H1[h]; y=hi<H2[h]
        out[1]+=z*x;out[2]+=z*y;out[3]+=z*(x and y)
        if not x and not y: out[4]+=z
    assert out[4]==out[0]-out[1]-out[2]+out[3]
    return out,max_states

def brute(layout,s,t,holes,mode):
    out=[0]*5; n=len(layout)
    for rs in product(ROWS,repeat=n):
        if bit(rs[holes[0][0]],holes[0][1])!=s or 1-bit(rs[holes[1][0]],holes[1][1])!=t:continue
        at=[atom(r,l) for r,l in zip(rs,layout)]
        if any(at[k][1]!=at[(k+1)%n][0] for k in range(n)):continue
        w=1
        for p,r in enumerate(rs):
            if mode=='scalar': w*=2-bit(r,4)
            elif mode=='rational':
                omit=holes[0][1] if p==holes[0][0] else holes[1][1] if p==holes[1][0] else -1
                bs=[bit(r,j) for j in REAL7 if j!=omit]; m=sum(bs)
                w*=18**m*35**(len(bs)-m)*5*(2-bit(r,4))
        out[0]+=w
        if BLOCK in rs:out[4]+=w;continue
        h=T.index(at[0][4]);x=sum(a[2] for a in at)<H1[h];y=sum(a[3] for a in at)<H2[h]
        out[1]+=w*x;out[2]+=w*y;out[3]+=w*(x and y);out[4]+=w*(not x and not y)
    return out

def main():
    small=[]; controls=set()
    for layout in [(0,1),(0,0,1),(1,0,1)]:
        holes=((0,2),(len(layout)-1,5))
        for mode in ('count','scalar','rational'):
            for s,t in product((0,1),repeat=2):
                b=brute(layout,s,t,holes,mode)
                f,_=exact_joint(layout,s,t,holes,mode)
                r,_=exact_joint(layout,s,t,holes,mode,True)
                assert b==f==r,(layout,mode,s,t,b,f,r)
                for mutant in ('open','last_head'):
                    if exact_joint(layout,s,t,holes,mode,mutant=mutant)[0]!=b:controls.add(mutant)
                small.append([layout,mode,s,t,b])
    assert controls=={'open','last_head'}
    full=[]
    for mode in ('count','scalar'):
        for s,t in product((0,1),repeat=2):
            l=(0,)*14+(1,)*14; h=((14,2),(27,5))
            f,m=exact_joint(l,s,t,h,mode); r,k=exact_joint(l,s,t,h,mode,True)
            assert f==r
            full.append(dict(mode=mode,s=s,t=t,totals=f,peak_states=[m,k]))
            print('PASS',mode,s,t,f,'peak',m,k,flush=True)
    result={'scope':'exact combinatorial count, no physical or native certification','small_bruteforce_cases':len(small),'small':small,'negative_controls':sorted(controls),'full':full}
    json.dump(result,open(sys.argv[1] if len(sys.argv)>1 else 'joint_counts.json','w'),indent=2)
if __name__=='__main__':main()
