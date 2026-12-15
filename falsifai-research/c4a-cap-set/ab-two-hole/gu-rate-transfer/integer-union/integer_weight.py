#!/usr/bin/env python3
"""Check the common integer denominator binding on actual frozen records.
No generation of macro coefficients or new prices. Python 3 standard library.
The symbolic identities in INTEGER_UNION.md justify arbitrary n; this checks n=1.
"""
import hashlib, json, math, sys
from fractions import Fraction as F
from pathlib import Path

assert __debug__

def read_pin(path, sha):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == sha
    return json.loads(data)

def digest_nat(x):
    assert x >= 0
    return hashlib.sha256(x.to_bytes(max(1,(x.bit_length()+7)//8),'big')).hexdigest()

def powers(x, n):
    out=[1]
    for _ in range(n): out.append(out[-1]*x)
    return out

def calc(N, coeff, X, Y):
    # Primitive common denominator L. Numerator of X^A Y^B is
    # U^A V^B L^(N-A-B) on denominator L^N.
    L=math.lcm(X.denominator,Y.denominator)
    U=int(X*L); V=int(Y*L)
    assert F(U,L)==X and F(V,L)==Y
    lp,up,vp,iso=(powers(x,N) for x in (L,U,V,64))
    # Independent evaluation on denominator (X.den*Y.den)^N.
    xp,xd,yp,yd=(powers(x,N) for x in (X.numerator,X.denominator,Y.numerator,Y.denominator))
    S=T=0; seen=0; record_count=0; rows=[]; controls=[False,False,False]
    for A,a in enumerate(coeff):
        a=int(a)
        assert 0<=A<=N and a>=0
        lo=(6*A+136)//137; hi=min(N-A,(718*A)//9)
        if not a or lo>hi: continue
        p=q=0
        for B in range(lo,hi+1):
            assert 9*B<=718*A and 6*A<=137*B
            r=math.comb(N-A,B)*iso[N-A-B]
            record_count += a*r
            p += r*vp[B]*lp[N-A-B]
            q += r*yp[B]*yd[N-B]
            seen+=1
        # compare each A-row, including its scalar-multiplicity coefficient
        first=a*up[A]*p; second=a*xp[A]*xd[N-A]*q
        # Let M=(xd*yd)/L, an integer. Then the second denominator
        # is M^N times the first. This avoids huge rational cross-products.
        M=X.denominator*Y.denominator//L
        assert second == first*M**N
        S+=first; T+=second
        rows.append([A,hi-lo+1,digest_nat(first)])
    assert seen>0 and S>0
    assert T == S*(X.denominator*Y.denominator//L)**N
    # On a real in-cone record with both open and isolated slots,
    # compare exact single-term identity, then reject three scaling mutations.
    A,B=next((a,b) for a in range(1,N) if int(coeff[a])>0
             for b in range(max(1,(6*a+136)//137),min(N-a-1,(718*a)//9)+1))
    assert int(coeff[A])>0 and 9*B<=718*A and 6*A<=137*B and A+B<N
    w=up[A]*vp[B]*lp[N-A-B]; D=lp[N]
    expected=X**A*Y**B
    assert F(w,D)==expected
    controls[0]=F(w,lp[N-1])!=expected
    controls[1]=F(w*L,D)!=expected
    multiplicity=math.comb(N-A,B)*iso[N-A-B]
    controls[2]=F(w*math.comb(N-A,B),D)!=multiplicity*expected
    assert all(controls)
    # For every actual m>=1 the uniform E is at least 8N here.
    # X,Y<256 imply the exact ceil-trim count is one per record at n=1.
    assert X<256 and Y<256 and 3154*131072>8*N
    return dict(trimmed_n1_cardinality=str(record_count),trimmed_n1_dimension=994,N=N,scale=str(L),X=str(X),Y=str(Y),composition_pairs=seen,
        nonzero_A_rows=len(rows),numerator_bits=S.bit_length(),denominator_bits=lp[N].bit_length(),
        sum_numerator_sha256=digest_nat(S),sum_denominator_sha256=digest_nat(lp[N]),
        per_A_hashes_sha256=hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest(),
        independent_product_denominator_numerator_sha256=digest_nat(T),
        independent_denominator_agreement=True,negative_controls_rejected=sum(controls))

def main():
    coeff=read_pin(sys.argv[1],'37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840')
    prices=read_pin(sys.argv[2],'b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc')
    cell=next(c for c in coeff['cells'] if c['in']==c['out']==0)
    assert len(cell['admitted'])==139
    out=[]
    for r in prices['rounds']:
        s,v,p,q=[F(x)*F(r['price_shrink']) for x in r['prices']]
        X=(48+2*(12+44*s)*v)*p; Y=128*q
        assert X>0 and Y>0
        out.append(dict(target=r['target'],**calc(138,cell['admitted'],X,Y)))
    print(json.dumps(dict(scope='actual n=1 integer common-denominator binding; no new endpoint, coefficient generation or spectral replay',rounds=out),indent=2,sort_keys=True))
if __name__=='__main__': main()
