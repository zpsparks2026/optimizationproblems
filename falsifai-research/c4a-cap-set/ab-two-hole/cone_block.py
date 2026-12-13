"""Exact finite returning-block certificate, using previously pinned matrix enclosures.
No external libraries; Python 3 assertions enabled. This tests only the matrix-to-block transfer.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json
D=994; f=F('2.2292')
SOURCES={
 'alternating_exact.json':'42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2',
 'alternate_node.json':'df84afe38e5b8a3b6c32526eb74b65e7fc83f61a61fc1ba63a436bf2c3f8a154',
}
def ceil(a,b):return -(-a//b)
def scale_mats(mats,Q,tau):
    h=(F(tau)/f)**D; T=ceil(h.numerator*Q,h.denominator)
    assert F(T,Q)>=h
    return T, [[(x*Q//T if i==0 else ceil(x*Q,T)) for x in M] for i,M in enumerate(mats)]
def mul(A,B,Q,upper):
    z=[sum(A[2*i+k]*B[2*k+j] for k in (0,1)) for i in (0,1) for j in (0,1)]
    return [ceil(x,Q) if upper else x//Q for x in z]
def power(M,Q,n,upper):
    A=[Q,0,0,Q]
    while n:
        if n&1:A=mul(A,M,Q,upper)
        n//=2
        if n:M=mul(M,M,Q,upper)
    return A
def block(mats,Q,tau):
    assert len(mats)==3 and all(len(M)==4 and min(M)>=0 for M in mats)
    T,P=scale_mats(mats,Q,tau)
    score=lambda A:A[0][0]-A[1][0]-A[2][0]
    assert score(P)<=Q # short-block negative control
    n=1
    while score(P)<=Q:
        assert n<2**20
        P=[mul(M,M,Q,i!=0) for i,M in enumerate(P)]; n*=2
    T2,M2=scale_mats(mats,Q,tau)
    assert P==[power(M,Q,n,i!=0) for i,M in enumerate(M2)]
    # Stronger target negative control, at precisely the certified block length.
    _,higher=scale_mats(mats,Q,F(tau)+F('0.0001'))
    assert score([power(M,Q,n,i!=0) for i,M in enumerate(higher)])<=Q
    return dict(macros=n,dimension=D*n,threshold_grid=T,scale=Q,return_lower=P[0][0],tail_upper=[P[1][0],P[2][0]],mass_lower=score(P))
def main():
    data={}
    for path,h in SOURCES.items():
        raw=Path(path).read_bytes();assert hashlib.sha256(raw).hexdigest()==h;data[path]=json.loads(raw)
    out=[]
    j=data['alternating_exact.json']
    for r in j['rounds']:
        out.append(dict(source='primary',seed=r['seed'],target=r['target'],method='reverse' if r['reverse'] else 'forward',**block([r[k] for k in ('main_lower','tail1_upper','tail2_upper')],j['scale'],r['target'])))
    for r in data['alternate_node.json']['rounds']:
        for m in r['methods']:
            out.append(dict(source='alternate',seed=r['seed'],target=r['target'],method=m['method'],**block(m['matrices'],m['scale'],r['target'])))
    for r in out:print(r['source'],r['seed'],r['target'],r['method'],r['macros'],'margin_ppm',(r['mass_lower']-r['scale'])*10**6//r['scale'])
    Path('cone_block.json').write_text(json.dumps(dict(scope='finite block transfer only; cited physical filling and prior exact enclosures remain dependencies',sources=SOURCES,checks=len(out),negative_controls=2*len(out),rounds=out),indent=2)+'\n')
if __name__=='__main__':main()
