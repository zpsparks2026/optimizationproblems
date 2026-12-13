"""New independent coarse-grid certificate, no floating-point or spectral tests.
Uses pinned, earlier matrix enclosures, not a physical filling proof.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib, json
Q=10**9
D=994
EXPECTED={'alternating_exact.json':'42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2','alternate_node.json':'df84afe38e5b8a3b6c32526eb74b65e7fc83f61a61fc1ba63a436bf2c3f8a154'}

def load(p):
    raw=Path(p).read_bytes(); assert hashlib.sha256(raw).hexdigest()==EXPECTED[p]
    return json.loads(raw)

def check_round(seed,tau,S,matrices):
    # Independent exact rational reference for the threshold; no need to compute powers in Lean.
    r=F(tau)/F('2.2292'); checks=0; controls=0; max_square=0
    def directed(n,d,up):
        nonlocal checks,controls
        assert n>=0 and d>0
        x=(n+d-1)//d if up else n//d
        def valid(v):return (n<=v*d<n+d) if up else (v*d<=n<(v+1)*d)
        assert valid(x); checks+=1
        assert not valid(x-1 if up else x+1); controls+=1
        return x
    b=directed(Q*r.numerator,r.denominator,True); t=Q; m=0
    for bit in bin(D)[2:]:
        t=directed(t*t,Q,True); m*=2
        if bit=='1':t=directed(t*b,Q,True);m+=1
        assert F(t,Q)>=r**m
    assert m==D
    P=[[directed(x*Q*Q,S*t,i!=0) for x in M] for i,M in enumerate(matrices)]
    # Compare using the entire normalized mass, not each rounded tail separately as exact.
    n=1
    while P[0][0]<=Q+P[1][0]+P[2][0]:
        assert n<2**18
        nxt=[]
        for i,M in enumerate(P):
            C=[]
            for a in (0,1):
                for b in (0,1):
                    z=M[2*a]*M[b]+M[2*a+1]*M[2+b];max_square=max(max_square,z)
                    C.append(directed(z,Q,i!=0))
            nxt.append(C)
        P=nxt;n*=2
    assert P[0][0]>Q+P[1][0]+P[2][0]
    # Exact independent unrounded reference for target only; all dyadic powers
    # checked with explicit multiplication inequalities to avoid giant rationals.
    assert max_square<2**64
    return dict(seed=seed,target=tau,macros=n,threshold_grid=t,main=P[0][0],tails=[P[1][0],P[2][0]],margin_ppm=(P[0][0]-P[1][0]-P[2][0]-Q)*10**6//Q,rounding_checks=checks,mutation_controls=controls,max_square_bits=max_square.bit_length())

def main():
    j=load('alternating_exact.json');out=[]
    for r in j['rounds']:
        if not r['reverse']:out.append(dict(route='primary',**check_round(r['seed'],r['target'],j['scale'],[r[k] for k in ('main_lower','tail1_upper','tail2_upper')])))
    for r in load('alternate_node.json')['rounds']:
        m=next(m for m in r['methods'] if m['method']=='forward')
        out.append(dict(route='alternate',**check_round(r['seed'],r['target'],m['scale'],m['matrices'])))
    print(json.dumps(out,indent=2))
    Path('integer_grid.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
