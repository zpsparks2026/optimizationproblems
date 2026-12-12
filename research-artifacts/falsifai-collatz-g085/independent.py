import json, math, hashlib

CLOCKS = [(865,1371,5),(1277,2024,13),(1424,2257,7),(2301,3647,25),(2966,4701,17),(4296,6809,31)]

def check(m,k,q,h,sample):
    D = 2**k-3**m
    assert math.gcd(m,k)==1 and 3*m<2*k<4*m and D>0 and D%q==0 and 64*q<=m
    assert 100*D<3**m
    # Independent proof that these controls are outside the exceptional-rate regime:
    # Lambda > D/2**k >= m**(-7/5).
    assert D**5*m**7 >= 2**(5*k)
    rank = [(j*(2*m-k))%m for j in range(m)]
    assert len(set(rank))==m
    d = [(k+rank[(j+1)%m]-rank[j])//m for j in range(m)]
    t=m//2
    e=[0]*m
    for i in range(q,t+1):
        a=i-q
        e[i]=a%2 if sample==0 else ((a+1)//2)%2 if sample==1 else 1-a%2
    # Direct temporal affine coefficients modulo q; no Bezout-root calculation.
    coeff=[0]*m
    clock=0
    for j,i in enumerate(rank):
        coeff[i]=pow(3,m-1-j,q)*pow(2,clock,q)%q
        clock+=d[j]
    assert clock==k
    target=pow(3,m-1,q)*h%q
    base=sum(c*(1+b) for c,b in zip(coeff,e))%q
    table={0:0}
    for i in range(1,q):
        new=dict(table)
        for u,v in table.items():
            r=(u+coeff[i])%q
            w=v+(1<<(q-1-i))
            if r not in new or w<new[r]: new[r]=w
        table=new
    assert len(table)==q
    mask=table[(target-base)%q]
    for i in range(1,q): e[i]=(mask>>(q-1-i))&1
    assert 2*sum(e[i]!=e[i+1] for i in range(q,t))>=t-q
    # Construct x0 by the actual odd valuation return formula, not the y recurrence.
    v=[d[j]+e[rank[(j+1)%m]]-e[i] for j,i in enumerate(rank)]
    assert min(v)>=1 and sum(v)==k
    N=0; S=0
    for u in v:
        N=3*N+2**S
        S+=u
    assert N%q==target
    x=[0]*m; x[0]=N
    z=N
    for j,i in enumerate(rank):
        assert x[i]==z and z%2==1 and z>0
        w,r=divmod(3*z+D,2**v[j]); assert r==0 and w%2==1
        if j==m-1: assert w==N
        else: x[rank[j+1]]=w
        z=w
    assert len(set(x))==m
    y=[a*2**b for a,b in zip(x,e)]
    gaps=[(2 if i==m-1 else 1)*y[i]-y[(i+1)%m] for i in range(m)]
    delta=D//math.gcd(N,D)
    assert delta>1 and all(D//math.gcd(z,D)==delta for z in x[::97])
    assert 20*(3*max(x)+D)<194*min(x)
    signs=sum(g%2 for g in gaps)
    assert 14*signs>m
    return {'m':m,'k':k,'q':q,'target':h,'r':signs,'denominatorBits':delta.bit_length(),'positiveGaps':min(gaps)>0,'gapRatioBelow201over100':min(gaps)>0 and 100*max(gaps)<201*min(gaps),'exceptionalRateSufficientGuard':False}

if __name__=='__main__':
    rows=[check(m,k,q,h,s) for m,k,q in CLOCKS for s,h in enumerate((0,1,q-1))]
    print(json.dumps({'largeCases':rows,'literalOddTransitions':sum(r['m'] for r in rows),'nonexceptionalLowerGuards':len(rows)},indent=2))
