from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from collections import defaultdict
P={(1,):(962324,), (3,4):(975602,972928), (9,8):(962495,962495), (27,36,32):(975849,973202,963320), (81,72,64):(962652,962658,962661), (243,324,288,256):(976015,973385,963461,963415), (27,32):(962324,962324), (243,216,256):(962495,962495,962324), (2187,1944,1728,2048):(962652,962658,962661,962324), (243,288,256):(962324,962495,962495), (2187,1944,2304,2048):(962495,962495,962495,962495), (6561,7776,6912,8192):(962324,962495,962495,962324), (2187,2592,2304,2048):(962324,962652,962658,962661), (27,24,32):(964921,976088,973466), (243,216,192,256):(964848,965061,976570,974000), (243,216,288,256):(965034,976365,973774,963437)}
W=1<<48; SCALE=10**9; Q=10**18; S=415037499278843818
B=435618001*10**9; eta=1-F(1,2**30); D=32768; G=131072
K=1+(1+F(1,G))*(F(2*D,D-1)+F(4*D*D,(D-1)**2)+F(6*D*D,(D-1)*(D-2)))
def lnb(x):
    assert 1<=x<=2
    a=(x-1)/(x+1); z=2*sum(a**i/i for i in range(1,64,2))
    return z,z+2*a**65/(65*(1-a*a))
L2,U2=lnb(F(2))
@lru_cache(None)
def logb(x):
    x=F(x); e=x.numerator.bit_length()-x.denominator.bit_length(); u=x/F(2)**e
    if u<1:e-=1;u*=2
    lo,hi=lnb(u);return e+lo/U2,e+hi/L2
assert F(S,Q)<2-logb(3)[1]<=2-logb(3)[0]<F(S+1,Q)
@lru_cache(None)
def price(c):
    weights={0:W}
    for v,t in zip(c,P[c]):
        tab=[(v*x,ceil(W*F(t,10**6)**((2*x-1)**2))) for x in range(-6,8)]
        out={}
        for p,w in weights.items():
            for dx,u in tab:
                z=p+dx; a=(w*u+W-1)//W
                if a>out.get(z,0):out[z]=a
        weights=out
    H=logb(F(sum(weights.values()),W))[1]+K*sum(logb(F(10**6,t))[1] for t in P[c])
    return ceil(SCALE*H)
@lru_cache(None)
def coeff(group):
    end=group[-1][0]; start=group[0][1]
    return tuple(3**(end-t)*2**(d-start) for t,d in group)
def rate(L):
    cuts=sorted({0,Q}|{(a-t*S)%Q for a in (0,B) for t in range(L)})
    patterns=defaultdict(int)
    for left,right in zip(cuts,cuts[1:]):
        hits=[]
        for t in range(L):
            c,phase=divmod(left+t*S,Q)
            if phase<B:hits.append((t,2*t-c))
        key=tuple((t-hits[0][0],d-hits[0][1]) for t,d in hits) if hits else ()
        patterns[key]+=right-left
    assert sum(patterns.values())==Q
    result=0; used=set()
    for key,width in patterns.items():
        dp=[0]
        for i in range(len(key)):
            choices=[]
            for size in range(1,min(i+1,4)+1):
                raw=key[i+1-size:i+1];t0,d0=raw[0]
                c=coeff(tuple((t-t0,d-d0) for t,d in raw))
                assert c in P,(L,c)
                used.add(c);choices.append(dp[-size]+price(c))
            dp.append(min(choices))
        result+=width*dp[-1]
    ans=(F(result,Q*L*SCALE)+F(12*L*(L+1),Q)*F(price((1,)),SCALE))/eta
    assert ans<F(1254336,10**6)
    print('block',L,'cells',len(cuts)-1,'patterns',len(patterns),'prices',len(used),'rate',ans,flush=True)
    return ans
if __name__=='__main__':
    for L in (767,768):rate(L)
    print('PASS four-group charge')
