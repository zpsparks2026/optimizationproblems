"""Exact head-free recurrence for a nonempty layout beginning with A.
Own code, derived from the pinned public count_joint and weighted_joint sources.
No physical-filling or kernel claim. Python stdlib only.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import hashlib, json, sys, time
from count_joint import ROWS, BLOCK, H1, H2, T, REAL7, bit, atom, brute
from weighted_joint import ROUNDS, prices, rowgrid

def thresholds(i): return 1+i,2-i

def compressed(layout,s,t,holes,mode='count',reverse=False,mutant=None):
    if not layout or layout[0]!=0:
        if mutant!='force_B': raise ValueError('head elimination requires first layout A')
    n=len(layout); dp={(a,a,0,0,False):1 for a in (0,1)}; peak=0
    for p in (range(n-1,-1,-1) if reverse else range(n)):
        es=[defaultdict(int),defaultdict(int)]
        for r in ROWS:
            if p==holes[0][0] and bit(r,holes[0][1])!=s:continue
            if p==holes[1][0] and 1-bit(r,holes[1][1])!=t:continue
            a,c,lo,hi,_=atom(r,layout[p])
            if reverse:a,c=c,a
            if mode=='count':w=1
            elif mode=='scalar':w=2-bit(r,4)
            elif mode=='rational':
                omit=holes[0][1] if p==holes[0][0] else holes[1][1] if p==holes[1][0] else -1
                b=[bit(r,k) for k in REAL7 if k!=omit];m=sum(b)
                w=18**m*35**(len(b)-m)*5*(2-bit(r,4))
            else:w=mode(p,r)
            es[a][(c,lo,hi,r==BLOCK)]+=w
        nd=defaultdict(int)
        for (start,cur,lo,hi,blocked),mass in dp.items():
            for (c,u,v,b),w in es[cur].items():
                key=(start,c,0,0,True) if blocked or b else (start,c,lo+u,hi+v,False)
                nd[key]+=mass*w
        dp=nd;peak=max(peak,len(dp))
    out=[0]*5
    for (start,cur,lo,hi,blocked),mass in dp.items():
        if start!=cur and mutant!='omit_closedness':continue
        out[0]+=mass
        if blocked:out[4]+=mass;continue
        h1,h2=thresholds(1-start if mutant=='flip_head' else start)
        a,b=lo<h1,hi<h2
        out[1]+=a*mass;out[2]+=b*mass;out[3]+=(a and b)*mass;out[4]+=(not a and not b)*mass
    assert out[4]==out[0]-out[1]-out[2]+out[3]
    return out,peak

def main():
    start=time.monotonic()
    for r in ROWS:
        if r!=BLOCK:
            h=T.index(atom(r,0)[4]); assert thresholds(bit(r,0))==(H1[h],H2[h])
    # Source-bound baseline integrity (not independent external review).
    expected={'joint_counts.json':'5ef49b535260ce9ebdead45ee6a71cce066d839a11deb5494bea18211de5f247','weighted_joint.json':'041b677a36889a9499977b17ca5ba45ddc7b18d7946e9c0ba55411bc809433ca','count_joint.py':'bf874a1b8c1850e3eb38470b53cc86fee949565d92a4ed10298ecb266da88862','weighted_joint.py':'78e42391137a7dd5b24ad513f60faa179f88c3b0ac40ffc3c34e09e96b8af49c'}
    for p,h in expected.items(): assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
    old=json.loads(Path('joint_counts.json').read_text());oldw=json.loads(Path('weighted_joint.json').read_text())
    small=[]; controls={}
    for layout in [(0,1),(0,0,1),(0,1,0),(0,1,1)]:
      holes=((0,2),(len(layout)-1,5))
      for mode in ('count','scalar','rational'):
       for s,t in product((0,1),repeat=2):
        ref=brute(layout,s,t,holes,mode)
        f,m=compressed(layout,s,t,holes,mode);r,k=compressed(layout,s,t,holes,mode,True)
        assert f==r==ref,(layout,mode,s,t,f,r,ref)
        small.append([layout,mode,s,t,f])
        for mutant in ('flip_head','omit_closedness'):
            if mutant not in controls:
                got=compressed(layout,s,t,holes,mode,mutant=mutant)[0]
                if got!=ref:controls[mutant]=[layout,mode,s,t,ref,got]
    for layout in [(1,0),(1,0,1),(1,1,0)]:
        for s,t in product((0,1),repeat=2):
            holes=((0,2),(len(layout)-1,5));ref=brute(layout,s,t,holes,'count')
            got=compressed(layout,s,t,holes,'count',mutant='force_B')[0]
            if got!=ref and 'force_B' not in controls: controls['force_B']=[layout,s,t,ref,got]
    # Short aggregate tests did not expose the forbidden first-B case.
    # A concrete four-step counterexample does; preserve it directly.
    bad_layout=(1,0,0,1); bad_rows=(209,226,120,99)
    ats=[atom(r,l) for r,l in zip(bad_rows,bad_layout)]
    assert all(ats[j][1]==ats[(j+1)%4][0] for j in range(4)) and BLOCK not in bad_rows
    initial=ats[0][0]; head=bit(bad_rows[0],0); lo=sum(a[2] for a in ats); hi=sum(a[3] for a in ats)
    actual=lo>=1+head and hi>=2-head; mutant=lo>=1+initial and hi>=2-initial
    assert actual!=mutant
    controls['force_B']=[bad_layout,bad_rows,initial,head,lo,hi,actual,mutant]
    assert set(controls)=={'flip_head','omit_closedness','force_B'}
    layout=(0,)*14+(1,)*14;holes=((14,2),(27,5));full=[];weighted=[]
    for v in old['full']:
        mode,s,t=v['mode'],v['s'],v['t'];f,m=compressed(layout,s,t,holes,mode);r,k=compressed(layout,s,t,holes,mode,True)
        assert f==r==v['totals'];full.append(dict(mode=mode,s=s,t=t,totals=f,old_peak=v['peak_states'],new_peak=[m,k]));print('full',mode,s,t,'old',v['peak_states'],'new',[m,k],flush=True)
    for (seed,params,target),v in zip(ROUNDS,oldw['rounds']):
        assert seed==v['seed'] and target==v['target'];X,Y,_=prices(seed,params);grid=rowgrid(X,Y,False)
        for idx,(s,t) in enumerate(product((0,1),repeat=2)):
            f,m=compressed(layout,s,t,holes,lambda p,r:grid[p,r]);r,k=compressed(layout,s,t,holes,lambda p,r:grid[p,r],True)
            assert f==r and f[4]==v['lower'][idx] and f[3]==v['intersection'][idx] and f[4]-f[3]==v['bonferroni_lower'][idx]
            weighted.append(dict(target=target,s=s,t=t,totals=f,old_peak=v['peak_states'][idx],new_peak=[m,k]));print('weighted',target,s,t,'old',v['peak_states'][idx],'new',[m,k],flush=True)
    result=dict(scope='head-elimination exact count equivalence only; no native receipt',threshold_rows_checked=len(ROWS)-1,small_cases=len(small),small=small,negative_controls=controls,full=full,weighted=weighted,old_peak=max(max(x['old_peak']) for x in full+weighted),new_peak=max(max(x['new_peak']) for x in full+weighted))
    Path(sys.argv[1] if len(sys.argv)>1 else 'compressed_walk.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(small),'small cases',len(full)+len(weighted),'full entries each direction; peak',result['old_peak'],'->',result['new_peak'],'seconds',round(time.monotonic()-start,3))
if __name__=='__main__':main()
