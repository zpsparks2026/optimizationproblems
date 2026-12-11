# Local supplementary exact arithmetic; no native receipt.
from pathlib import Path
exec(Path(__file__).with_name('cf.py').read_text().split('A,B=l3')[0])
from math import gcd
Q,P,N=24727,15601,32768
assert gcd(P,Q)==1
assert 68*10**12<3*2**68
assert Q*l2[0]>P*l3[1]
# Use 741/200=3.705, w=ln(247/200)/ln3 + eps.
W=Q*(ln(247,200)[1]+(S+10**12-1)//10**12+Q*l2[1]-P*l3[0])
c=W//l3[0]+1
assert W<c*l3[0] and 0<c<Q

def cap(q):
    r=sorted(P*i%Q for i in range(q)); rr=r+[v+Q for v in r]
    j=0; ans=0
    for i in range(q):
        j=max(i,j)
        while j<i+q and rr[j]-rr[i]<c: j+=1
        ans=max(ans,j-i)
    return ans

caps=[(q,cap(q)) for q in (Q,1054,485,84,19,8,3,2,1)]
def greedy(s):
    n=0
    for q,k in caps:
        a,s=divmod(s,q);n+=a*k
    return n
ex=max(Q*greedy(r)-c*r for r in range(Q)); E=(ex+Q-1)//Q
# 31/6 (20 + E + n/N + c(n+1)/Q) < n
slope=6*N*Q-31*(Q+N*c); intercept=31*N*((20+E)*Q+c)
print(dict(c=c,caps=caps,E=E,ex=ex,slope=slope,margin=slope*N-intercept))
assert slope>0 and slope*N>intercept
# Adjacent fractions checked from directed log intervals
A,B=l3[0],l2[1]; pm,pn,qm,qn=0,1,1,0; prev=None; ups=[]
while B:
    k,A,B=A//B,B,A%B
    p,q=k*pn+pm,k*qn+qm;pm,pn,qm,qn=pn,p,qn,q
    dl=p*l2[0]-q*l3[1];du=p*l2[1]-q*l3[0]
    assert dl>0 or du<0
    sig=1 if dl>0 else -1
    if prev:
        pp,qq,ss=prev
        assert ss==-sig and abs(pp*q-p*qq)==1
        ups.append(q if sig==1 else qq)
    prev=p,q,sig
    if q.bit_length()>7000: break
ups=sorted(set(ups)); j=0;old=0; slack=10**6
for n in range(68,N):
    M=cap(n+1) if n<512 else (c*(n+1)+E*Q)//Q
    assert M>=old;old=M
    C=6*(2*n+3)<<M
    while j<len(ups) and ups[j]<=C:j+=1
    assert j<len(ups)
    F=ups[j]
    assert C<F and C*F<=2**n,(n,C.bit_length(),F.bit_length())
    slack=min(slack,n-(C*F).bit_length()+1)
assert 2*541<1200
print(json.dumps(dict(scope='local supplementary',shortcut='741/200',ordinary='741/100',c=c,caps=caps,E=E,max_excess=ex,tail_slope=slope,tail_margin=slope*N-intercept,physical_heights=N-68,min_slack=slack)))
