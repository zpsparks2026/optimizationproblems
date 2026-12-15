#!/usr/bin/env python3
"""Mixed convex distance and bilinear dot bounds for conservative cell graph."""
import verify_final_mask as v, extensions as ex
import numpy as np, json, hashlib, sys, time

def mixed_graph(cells):
    scale=2**20;lo=[];hi=[];offsets=[0]
    for _,(vs,_) in cells:
        assert v.maxdist_lt2(vs,vs)
        for n,d in vs:
            lo.append(tuple(x*scale//d for x in n));hi.append(tuple(-((-x*scale)//d) for x in n))
        offsets.append(len(lo))
    L=np.array(lo,dtype=np.int64);U=np.array(hi,dtype=np.int64)
    assert np.all(L<=U) and np.all(U-L<=1) and np.all(L>=-2*scale) and np.all(U<=2*scale)
    # All mixed quantities are below 4*max(5*(4S)^2,4S^2+2*5*(2S)^2) <2^63.
    assert 4*max(5*(4*scale)**2,4*scale**2+2*5*(2*scale)**2)<2**63
    n=len(cells);adj=[0]*n;cuts=[0]*5
    for i in range(n):
        end=offsets[i+1];l=L[offsets[i]:end,None,:];u=U[offsets[i]:end,None,:];ll=L[None,:end,:];uu=U[None,:end,:]
        delta=np.maximum(np.abs(l-uu),np.abs(u-ll));ds=np.sum(delta*delta,axis=2)
        dotlo=np.sum(np.minimum(np.minimum(l*ll,l*uu),np.minimum(u*ll,u*uu)),axis=2)
        bs=4*scale*scale-2*dotlo
        possible=np.ones(i,dtype=bool)
        for j in range(5):
            q=np.max((4-j)*ds+j*bs,axis=0);mx=np.maximum.reduceat(q,offsets[:i+1]);now=mx[:i]>=8*scale*scale
            cuts[j]+=int(np.count_nonzero(possible&~now));possible&=now
        for j in np.flatnonzero(possible):
            j=int(j);adj[i]|=1<<j;adj[j]|=1<<i
    return adj,cuts

def run(index,depth):
    r,size=ex.ORBITS[index];v.D=tuple(sorted(ex.BASE|{r}));v.ROWS=tuple((z,1) for z in v.ROOTS if z not in v.D)
    v.stats.update({k:0 for k in v.stats});v.rank4.cache_clear();t=time.monotonic();cells=ex.partition_all(v.initial());hist=[]
    for it in range(depth+1):
        cells=[z for c in cells for z in v.split(c,it>4)]
        bad=sum(not v.maxdist_lt2(z[0],z[0]) for _,z in cells);hist.append([it,len(cells),bad]);print(index,it,len(cells),bad,round(time.monotonic()-t,2),flush=True)
    assert not bad
    adj,cuts=mixed_graph(cells);print('mixed_graph',index,len(adj),sum(x.bit_count() for x in adj)//2,'cuts',cuts,'seconds',round(time.monotonic()-t,2),flush=True)
    with open(f'mixed_{index}_{depth}_graph.json','w') as f:json.dump(adj,f,separators=(',',':'));f.write('\n')
    result,calls=v.independent_no_clique(adj,13);print('independent search',result,calls,'seconds',round(time.monotonic()-t,2),flush=True)
    if result:
        r2,c2=v.no_clique(adj,13);assert r2
    else:c2=None
    data={'index':index,'depth':depth,'cells':len(adj),'edges':sum(x.bit_count() for x in adj)//2,'cuts':cuts,'independent':result,'independent_calls':calls,'primary':c2,'graph_sha256':hashlib.sha256(json.dumps(adj,separators=(',',':')).encode()).hexdigest(),'history':hist}
    open(f'mixed_{index}_{depth}.json','w').write(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
