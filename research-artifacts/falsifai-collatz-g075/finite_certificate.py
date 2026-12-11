"""Exact finite-period positive-cycle candidate. No G072 dependency or native receipt."""
import json,sys
from fractions import Fraction as F
J=32768; X=2**68; B=F(sys.argv[1] if len(sys.argv)>1 else '29/50'); A=F(sys.argv[2] if len(sys.argv)>2 else '112/25')
S=1<<(2*J+1024)
def ln_interval(a,b,S):
    assert b<=a<=3*b
    v,w=a-b,a+b;lo=S*v//w;hi=(S*v+w-1)//w;k=1;L=U=0
    while hi>2:
        L+=2*lo//k;U+=(2*hi+k-1)//k
        lo=lo*v*v//(w*w);hi=(hi*v*v+w*w-1)//(w*w);k+=2
    if not v:return 0,0
    assert k>=3
    return L,U+2
l2,l3=ln_interval(2,1,S),ln_interval(3,1,S)
assert l2[0]*3>2*S and 3**12>2**19
p,q=103768467013,65470613321; P,Q=10439860591,6586818670
assert P*q-p*Q==1 and p*l2[1]<q*l3[0] and P*l2[0]>Q*l3[1]
assert 3*X*(P*l2[0]-Q*l3[1])>Q*S
assert q+Q==72057431991>2**36
# Count length-68 words with neither 000 nor 1111, via disjoint final run.
a=[[0]*69 for _ in range(2)]
for n in range(1,69):
    for s,r in [(0,2),(1,3)]:a[s][n]=int(n<=r)+sum(a[1-s][n-k] for k in range(1,min(n-1,r)+1))
C=a[0][68]+a[1][68];assert C==24589469950191200
assert A<F(81,16) and A<8 and A<F(9,2)
ss=1<<256; a0=2*A/3; lnA=ln_interval(a0.numerator,a0.denominator,ss);ln2=ln_interval(2,1,ss)
assert F(lnA[1],ln2[0])+A*C/2**69<1+B
# For any q>0 and integer d>0, ceil log2(q/d), use exact shift comparisons.
def bits_ratio(q,d):
    assert q>d>0
    t=max(0,q.bit_length()-d.bit_length())
    if q>d<<t:t+=1
    assert q<=d<<t and (t==0 or q>d<<(t-1))
    return t
# m>=2^j, count <= T*2^(B*N+N/m), N=ell+1,T=2N.
# N/m<1/den(B), checked; contradict via exact integer powers.
def check(j,bits):
    ell=(12*(bits-1)+18)//19;N=ell+1;T=2*N
    d=B.denominator;num=B.numerator
    if d*N>=2**j:return None
    exponent=d*j-num*N-1
    if exponent<=0 or T**d>=2**exponent:return None
    return ell,exponent-(T**d).bit_length()
# Adjacent Farey endpoints generated on rational lower endpoint; verify signs for selected pairs.
a,b=l3[0],l2[1];p0,p1,q0,q1=0,1,1,0;prev=None;j=36;n=0;rows=[];bad=[]
while b and j<J:
    c,a,b=a//b,b,a%b
    p,q=c*p1+p0,c*q1+q0;p0,p1,q0,q1=p1,p,q1,q;n+=1
    if prev:
        pp,qq=prev
        if j>=256:
            # Once overhead is small, 10%-width bands and the symmetric Farey estimate suffice.
            u=min(J,max(j+1,11*j//10))
            if qq>2**(u+1):
                bits=u+qq.bit_length()+2
                v=check(j,bits)
                assert v is not None,(j,u,bits)
                ell,gap=v
                assert q>qq and abs(p*qq-pp*q)==1
                sign=lambda P,Q:1 if P*l2[0]>Q*l3[1] else -1 if P*l2[1]<Q*l3[0] else 0
                assert sign(p,q)*sign(pp,qq)==-1
                rows.append([j,u,qq.bit_length(),q.bit_length(),bits,ell,gap,'symmetric',n]);j=u
        elif max(q,qq).bit_length()>=j+1:
            # Determine lower/upper via alternating convergent signs, verify chosen rows directly.
            if (n-1)%2==0:loP,loQ,upP,upQ=p,q,pp,qq
            else:loP,loQ,upP,upQ=pp,qq,p,q
            while j<min(256,J):
                # Direct positive upper slope bound for m<q+Q.
                limit=min(256,J,(loQ+upQ).bit_length()-1)
                best=None
                if limit>j:
                    delta=upP*l2[0]-upQ*l3[1]
                    if delta>0:
                        bits=bits_ratio(upQ*S,delta)
                        v=check(j,bits)
                        if v is not None:best=(limit,bits,v,'slope')
                # Lower endpoint never equals positive slope; only require upper Q>=2^(u+1).
                limit=min(256,J,upQ.bit_length()-2)
                if limit>j and check(j,j+1+loQ.bit_length()+2) is not None:
                    low,hi=j+1,limit
                    while low<hi:
                        mid=(low+hi+1)//2
                        if check(j,mid+loQ.bit_length()+2) is not None:low=mid
                        else:hi=mid-1
                    bits=low+loQ.bit_length()+2;v=check(j,bits)
                    if best is None or low>best[0]:best=(low,bits,v,'triangle')
                if best is None:
                    if len(bad)<20 and max(q,qq).bit_length()>j+2:bad.append([j,loQ.bit_length(),upQ.bit_length()])
                    break
                u,bits,(ell,gap),method=best
                assert upP*loQ-loP*upQ==1 and loP*l2[1]<loQ*l3[0] and upP*l2[0]>upQ*l3[1]
                if method=='slope':assert 2**u<=loQ+upQ and upQ*S<=(upP*l2[0]-upQ*l3[1])*2**bits
                else:assert upQ>=2**(u+1) and bits==u+loQ.bit_length()+2
                rows.append([j,u,loQ.bit_length(),upQ.bit_length(),bits,ell,gap,method,n]);j=u
    prev=p,q
out={'floor':str(X),'amplitude':str(A),'beta':str(B),'denominator_floor':72057431991,'bands':len(rows),'convergents':n,'last_height':j,'min_scaled_gap':min((row[6] for row in rows),default=None),'first_failed_trials':bad,'rows':rows}
print(json.dumps(out,indent=2));assert j==J,(j,bad)
