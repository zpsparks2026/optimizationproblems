#!/usr/bin/env python3
"""Independent backward suffix recurrence for existing two-hole walk certificate.
No import or execution of previous checkers. Python standard library only.
Input is the original author-produced results.json (checked digest).
This verifies the count and spectral binding, not Lu's node-law or human review.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import json, sys

PIN='999f03e6523e99d35ca40830e2a2653599897467a90f60a919773ae943048089'
ROWS=(209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78)
ROUNDS=(('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884'))
N=28; S=1<<48; Q=S**N; f=F(5573,2500); tilt=F(100001,100000)

def decode(r,pos):
    # Explicit unpack, independent of previous checker helpers.
    b=[int(x) for x in format(r,'08b')[::-1]]
    left,right=b[0],1-b[1]
    if pos>=14: start,end=b[1],1-b[0]
    else: start,end=left,right
    nmarked=sum(b[k] for k in (2,3,5,6,7))
    P=3*(left+right)-2; R=abs(left-right)-2*(1-b[4])*(left+right-1); D=left-right
    score=(4*P-2*D,3*R-4*D) if pos<14 else (3*R,4*P)
    threshold=(1,2) if left==0 else (2,1)
    return b,start,end,nmarked,score,threshold

@lru_cache(None)
def rowweight(X,Y,marked,ordinary,scalar,up):
    w=S*X**marked*(64+Y)**ordinary*(2-scalar)/f**(7*(marked+ordinary)+1)
    return -((-w.numerator)//w.denominator) if up else w.numerator//w.denominator

def edges(X,Y,s,t,up,fail,mutate=None):
    layers=[]
    for j in range(N):
        layer=[]
        for r in ROWS:
            b,a,e,m,sc,threshold=decode(r,j)
            if fail is not None and r==236: continue
            omit=2 if j==14 else 5 if j==27 else None
            if j==14 and b[2]!=s:continue
            if j==27 and (b[5] if mutate=='outlet' else 1-b[5])!=t:continue
            if omit is not None:m-=b[omit]
            w=rowweight(X,Y,m,5-(omit is not None)-m,b[4],up)
            layer.append((a,e,w,0 if fail is None else sc[fail],0 if fail is None else threshold[fail]))
        layers.append(layer)
    return layers

def count(X,Y,s,t,up,fail=None,mutate=None):
    layers=edges(X,Y,s,t,up,fail,mutate)
    total=0
    # Fix final port (also first port). Build suffix distributions from 27 down to 1.
    # No head type in DP: score threshold is evaluated only on the first edge.
    for root in (0,1):
        suffix=[defaultdict(int),defaultdict(int)];suffix[root][0]=1
        for pos in range(27,0,-1):
            nxt=[defaultdict(int),defaultdict(int)]
            for a,b,w,score,_ in layers[pos]:
                for g,v in suffix[b].items():nxt[a][g+score]+=w*v
            suffix=nxt
        for a,b,w,score,threshold in layers[0]:
            if a!=root:continue
            for g,v in suffix[b].items():
                if fail is None or g+score<threshold+(mutate=='threshold'):
                    total+=w*v
    return total

def mat(X,Y,up,fail=None,mutate=None):return [count(X,Y,s,t,up,fail,mutate) for s,t in product((0,1),repeat=2)]

def margins(L,U,V,target):
    h=Q*(F(target)/f)**994
    def relation(M):
        a,b,c,d=M
        if h<=max(a,d):return 1
        z=(h-a)*(h-d)-b*c
        return (z<0)-(z>0)
    return [relation(M) for M in (L,U,V)]

def main():
    if not __debug__:raise SystemExit('assertions required')
    raw=Path(sys.argv[1] if len(sys.argv)>1 else 'prior_results.json').read_bytes(); assert sha256(raw).hexdigest()==PIN
    old=json.loads(raw); assert old['dimension']==994 and int(old['scale_per_macro'])==Q
    out=[]
    for i,(seed,pars,target) in enumerate(ROUNDS):
        s,v,p,q=map(F,pars); D=12+44*s; X=(48+2*D*v)*p; Y=128*q
        all_lower=mat(X,Y,False); f1=mat(X,Y,True,0); f2=mat(X,Y,True,1)
        L=[a-b-c for a,b,c in zip(all_lower,f1,f2)]
        U=mat(X*tilt**(-718),Y*tilt**9,True); V=mat(X*tilt**6,Y*tilt**(-137),True)
        assert min(L+U+V)>0
        expected=old['rounds'][i]; assert expected['seed']==seed and expected['target']==target
        comparisons=[M==list(map(int,expected[k])) for M,k in zip((L,U,V),('main_lower','tail1_upper','tail2_upper'))]
        assert all(comparisons)
        signs=margins(L,U,V,target);assert signs==[1,-1,-1]
        # Deliberate wrong outlet polarity and a >= threshold mistake: neither may reproduce the correct matrix.
        assert mat(X,Y,False,mutate='outlet')!=all_lower
        assert mat(X,Y,True,0,mutate='threshold')!=f1
        out.append({'seed':seed,'target':target,'entry_matches':12,'spectral_signs':signs,'negative_controls':['outlet polarity','threshold off by one'],'unrestricted_lower':list(map(str,all_lower)),'failure1_upper':list(map(str,f1)),'failure2_upper':list(map(str,f2))})
    print(json.dumps({'source_sha256':PIN,'algorithm':'backward suffix score distribution, head threshold at final combination','rounds':out},indent=2))
if __name__=='__main__':main()
