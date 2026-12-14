#!/usr/bin/env python3
"""Direct admitted-walk lower matrix, avoiding failure subtraction entirely.
Uses both integer scores, fixed head threshold, and separate blocking paths.
No claim to a new capacity digit, native execution or source-law verification.
"""
from reverse_check import *

def direct_count(X,Y,s,t):
    # Build fully labelled row transitions. A blocked path is tracked as a separate
    # scalar count, because once 236 occurs all scores are irrelevant.
    layers=[]
    for j in range(N):
        agg=defaultdict(int)
        for r in ROWS:
            b,a,e,m,sc,th=decode(r,j)
            if j==14 and b[2]!=s:continue
            if j==27 and 1-b[5]!=t:continue
            omit=2 if j==14 else 5 if j==27 else None
            if omit is not None:m-=b[omit]
            w=rowweight(X,Y,m,5-(omit is not None)-m,b[4],False)
            agg[(a,e,r==236,*sc,*th)]+=w
        layers.append(agg)
    total=0; states=0
    for root in (0,1):
        # Score tuples for suffixes not containing blocker; separate total for
        # suffixes containing blocker. No head threshold is in these states.
        plain=[defaultdict(int),defaultdict(int)];plain[root][(0,0)]=1
        blocked=[0,0]
        for pos in range(27,0,-1):
            nxt=[defaultdict(int),defaultdict(int)]; nb=[0,0]
            sums=[sum(d.values()) for d in plain]
            for (a,b,block,g,h,_,_),w in layers[pos].items():
                nb[a]+=w*blocked[b]
                if block:nb[a]+=w*sums[b]
                else:
                    for (u,v),q in plain[b].items():nxt[a][(u+g,v+h)]+=w*q
            plain,blocked=nxt,nb
            states=max(states,sum(map(len,plain)))
        for (a,b,block,g,h,l,u),w in layers[0].items():
            if a!=root:continue
            total+=w*blocked[b]
            total+=w*sum(q for (x,y),q in plain[b].items() if block or (x+g>=l and y+h>=u))
    return total,states

def main():
    if not __debug__:raise SystemExit('assertions required')
    raw=Path(sys.argv[1] if len(sys.argv)>1 else 'prior_results.json').read_bytes();assert sha256(raw).hexdigest()==PIN
    old=json.loads(raw);out=[]
    for i,(seed,pars,target) in enumerate(ROUNDS):
        s,v,p,q=map(F,pars);X=(48+2*(12+44*s)*v)*p;Y=128*q
        vals=[direct_count(X,Y,a,b) for a,b in product((0,1),repeat=2)]; M=[x for x,_ in vals]
        L,U,V=[list(map(int,old['rounds'][i][k])) for k in ('main_lower','tail1_upper','tail2_upper')]
        assert all(m>l for m,l in zip(M,L));assert margins(M,U,V,target)==[1,-1,-1]
        assert all(m<=u for m,u in zip(M,mat(X,Y,False)))
        out.append({'seed':seed,'target':target,'direct_lower':list(map(str,M)),'strictly_above_old_lower':4,'max_score_states':max(s for _,s in vals),'spectral_signs':[1,-1,-1]})
    print(json.dumps({'source_sha256':PIN,'rounds':out},indent=2))
if __name__=='__main__':main()
