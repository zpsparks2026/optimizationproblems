#!/usr/bin/env python3
"""Exact asymmetric norm-multiplier graph refinement, final extension orbit."""
import verify_final_mask as v, extensions as ex
import numpy as np, json, hashlib, time, sys

def intervals(cells):
    S=2**20;lo=[];hi=[];offsets=[0]
    for _,(vs,_) in cells:
        for n,d in vs:
            lo.append(tuple(x*S//d for x in n));hi.append(tuple(-((-x*S)//d) for x in n))
        offsets.append(len(lo))
    L=np.array(lo,dtype=np.int64);U=np.array(hi,dtype=np.int64)
    assert np.all(L<=U) and np.all(U-L<=1) and np.all(L>=-2*S) and np.all(U<=2*S)
    return S,L,U,offsets

def refine(cells,prior,parents):
    # Each child has at most one point; parent incompatibilities persist.
    # For lambda,mu<=1 the polynomial F=(1-lambda)||x||²+
    # (1-mu)||y||²-2x*y+2(lambda+mu) is separately convex and equals
    # distance² for sphere points. Use exact upper bounds on vertex pairs.
    S,L,U,off=intervals(cells);normhi=np.sum(np.maximum(L*L,U*U),axis=1)
    n=len(cells);adj=[0]*n;removed=0;checks=0
    # Integer numerators of lambda and mu with common denominator 4.
    vals=(-4,-2,0,1,2,3,4)
    assert 2*8*5*(2*S)**2+8*5*(2*S)**2+16*S*S < 2**63
    for i in range(n):
        p=parents[i];allowed=[j for j in range(i) if (prior[p]>>parents[j])&1]
        if not allowed:continue
        indices=np.concatenate([np.arange(off[j],off[j+1]) for j in allowed]);bounds=np.cumsum([0]+[off[j+1]-off[j] for j in allowed])[:-1]
        l=L[off[i]:off[i+1],None,:];u=U[off[i]:off[i+1],None,:];ll=L[None,indices,:];uu=U[None,indices,:]
        dotlo=np.sum(np.minimum(np.minimum(l*ll,l*uu),np.minimum(u*ll,u*uu)),axis=2)
        nx=normhi[off[i]:off[i+1],None];ny=normhi[None,indices]
        possible=np.ones(len(allowed),dtype=bool)
        for a in vals:
            for b in vals:
                q=np.max((4-a)*nx+(4-b)*ny-8*dotlo+2*(a+b)*S*S,axis=0)
                mx=np.maximum.reduceat(q,bounds);possible&=mx>=8*S*S
                if not np.any(possible):break
            if not np.any(possible):break
        removed+=int(np.count_nonzero(~possible));checks+=len(allowed)
        for k in np.flatnonzero(possible):
            j=allowed[int(k)];adj[i]|=1<<j;adj[j]|=1<<i
    return adj,checks,removed

def main(depth):
    index=10;r,size=ex.ORBITS[index];v.D=tuple(sorted(ex.BASE|{r}));v.ROWS=tuple((z,1) for z in v.ROOTS if z not in v.D)
    t=time.monotonic();cells=ex.partition_all(v.initial())
    for it in range(8):
        cells=[z for c in cells for z in v.split(c,it>4)]
    assert len(cells)==546 and all(v.maxdist_lt2(c[1][0],c[1][0]) for c in cells)
    prior=json.load(open('mixed_10_7_graph.json'));assert hashlib.sha256(json.dumps(prior,separators=(',',':')).encode()).hexdigest()=='568cc6b86d5d860a9cd6fae920cec9c3f583371f79b1772bb2871ae9866c907d'
    parents=list(range(len(cells)))
    if depth==8:
        new=[];parents=[]
        for i,c in enumerate(cells):
            cc=v.split(c,True);new+=cc;parents.extend([i]*len(cc))
        cells=new
        assert all(v.maxdist_lt2(c[1][0],c[1][0]) for c in cells)
    print('prepared',depth,len(cells),round(time.monotonic()-t,2),flush=True)
    adj,checks,removed=refine(cells,prior,parents)
    print('graph',len(adj),sum(x.bit_count() for x in adj)//2,'checks',checks,'removed',removed,'seconds',round(time.monotonic()-t,2),flush=True)
    with open(f'asymmetric_{depth}_graph.json','w') as f:json.dump(adj,f,separators=(',',':'));f.write('\n')
    result,calls=v.independent_no_clique(adj,13);print('independent',result,calls,round(time.monotonic()-t,2),flush=True)
    if result:
        r2,c2=v.no_clique(adj,13);assert r2
    else:c2=None
    result={'depth':depth,'cells':len(adj),'edges':sum(x.bit_count() for x in adj)//2,'checks':checks,'removed':removed,'no_K13':result,'independent_calls':calls,'primary':c2,'graph_sha256':hashlib.sha256(json.dumps(adj,separators=(',',':')).encode()).hexdigest()}
    open(f'asymmetric_{depth}.json','w').write(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
