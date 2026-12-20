"""Exact polynomial path-count replay for public support family (no third-party data)."""
from collections import Counter
from math import comb
from itertools import product
import json
D=[95,111,119,123,125,126,159,175,183,187,189,190,203,205,213,214,218,227,230,236,241,248,267,269,277,278,282,291,294,300,305,312,448,583,590,595,601,604,613,617,618,626,628,647,654,659,665,668,677,681,682,690,692,832,896]
# Pinned prior MaskBridge.lean finite coefficients, independently used by formula.
COEFFICIENTS={0:([0,0,0,3,9,2,0,0,0],[0,0,0,3,2,6,0,0,0],[0,0,2,6,8,0,0,0,0]),6:([0,0,1,0,10,6,0,0,0],[0,0,0,0,10,0,0,0,0],[0,1,0,10,0,0,0,0,0])}
def mul(p,q):
    out=Counter()
    for i,u in p.items():
        for j,v in q.items(): out[i+j]+=u*v
    return +out
def scale(p,k): return Counter({i:k*v for i,v in p.items() if k*v})
def power(p,n):
    out=Counter({0:1})
    for _ in range(n): out=mul(out,p)
    return out
def bit(m,k): return (m>>k)&1
def edges(i):
    j=i+1
    return [(bit(m,i),1-bit(m,j),sum(bit(m,k) for k in range(10) if k not in (i,j)),m) for m in D]
def formula(i,n):
    a,b,c=(Counter({j:v for j,v in enumerate(p) if v}) for p in COEFFICIENTS[i])
    out=Counter()
    for k in range(n//2+1): out+=scale(mul(power(a,n-2*k),power(mul(b,c),k)),comb(n,2*k))
    return out
def emitted(i,m): return tuple(bit(m,k) for k in range(10) if k not in (i,i+1))
def check(i):
    dp=[Counter({0:1}),Counter()]; rows=[]; es=edges(i)
    for n in range(13):
        f=formula(i,n)
        assert dp[0]==f,(i,n,dp[0],f)
        # The injection bound: at most all binary words of a given weight.
        assert all(v<=comb(8*n,k) for k,v in f.items())
        rows.append({'rows':n,'length':8*n,'nonzero_coeffs':len(f),'closed_paths':sum(f.values())})
        nxt=[Counter(),Counter()]
        for s,t,k,_ in es:
            for m,v in dp[s].items(): nxt[t][m+k]+=v
        dp=nxt
    # Independent direct path emission enumeration at small lengths (not a universal proof).
    direct=[]
    for n in range(1,4):
        seen=set(); hist=Counter()
        def visit(s,remaining,word):
            if remaining==0:
                if s==0:
                    assert word not in seen
                    seen.add(word);hist[sum(word)]+=1
                return
            for a,b,_,m in es:
                if a==s:visit(b,remaining-1,word+emitted(i,m))
        visit(0,n,())
        assert hist==formula(i,n)
        direct.append({'rows':n,'distinct_emissions':len(seen)})
    return {'ports':[i,i+1],'polynomial_replay':rows,'direct_injection_controls':direct}
if __name__=='__main__':
    # For A=1,B=C=4 the odd-row half-Perron estimate fails at n=1.
    assert 2*1<1+4
    print(json.dumps({'method':'edge-level exact integer coefficient DP vs binomial formula; no old packet recomputation','families':[check(0),check(6)],'negative_control':{'A':1,'B':4,'C':4,'rows':1,'closed_paths':1,'twice_closed_paths':2,'perron_power':5,'odd_half_bound_rejected':True}},indent=2))
