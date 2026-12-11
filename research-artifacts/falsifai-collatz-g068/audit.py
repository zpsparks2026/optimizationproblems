from math import gcd
from bisect import bisect_right
import json
S=1<<8192

def log(a,b):
    A=a-b; B=a+b; pa=A;pb=B;L=U=0;j=1
    while True:
        N=2*S*pa;D=j*pb;l=N//D
        if l==0:return L,U+2
        L+=l;U+=(N+D-1)//D;pa*=A*A;pb*=B*B;j+=2
l2=log(2,1);l3=log(3,1);lb=log(7,6)
P,Q=15601,24727
assert Q*l2[0]>P*l3[1]
W=Q*(lb[1]+S//10**12+1+Q*l2[1]-P*l3[0])
c=W//l3[0]+1
assert W<c*l3[0];assert 68*10**12<3*2**68
# rational root maximum using outward interval products on 1/100 grid, split at 25
# bound each of t, |t-25|, |t-49| separately at interval endpoints
bad=[]
for i in range(4900):
    j=i+1
    num=j*max(abs(i-2500),abs(j-2500))*max(abs(i-4900),abs(j-4900))
    den=100*(122500-j)**2
    if 250*num>=den:bad.append(i)

# CF common prefix
A,B=l3[0],l2[1];C,D=l3[1],l2[0]
pa,pb,qa,qb=0,1,1,0;cf=[]
while A//B==C//D:
    k=A//B;p=k*pb+pa;q=k*qb+qa
    sign=-1 if p*l2[1]<q*l3[0] else 1 if p*l2[0]>q*l3[1] else 0
    assert sign;cf.append((p,q,sign));pa,pb,qa,qb=pb,p,qb,q
    A,B,C,D=D,C-k*D,B,A-k*B
    if q.bit_length()>3500:break
assert len(cf)>100
small=[];last=2
for (p,q,sign),(p2,q2,s2) in zip(cf,cf[1:]):
    if q<2:continue
    if last>=2**540:break
    assert q==last and q2>q and sign==-s2 and abs(p*q2-p2*q)==1
    # compare |p-q gamma| > 2/q^5 and 1/q' > 2/q^5
    delta=q*l3[0]-p*l2[1] if sign<0 else p*l2[0]-q*l3[1]
    assert q**5>2*q2 and delta*q**5>2*l2[1],(p,q,q2)
    small.append([str(p),str(q),str(q2)]);last=q2
assert last>=2**540

# rotation block caps via exact Q-grid scans, more efficient tail using direct grid for q=small values
rows=[(15601,Q),(665,1054),(306,485),(53,84),(12,19),(5,8),(2,3),(1,2),(1,1)]
def cap(q):
    a=sorted(P*i%Q for i in range(q)); v=a+[x+Q for x in a];j=0;m=0
    for i in range(q):
        while j<i+q and v[j]-v[i]<c:j+=1
        m=max(m,j-i)
    return m
caps=[(q,cap(q)) for p,q in rows]
def greedy(s):
    v=0
    for q,k in caps:
        n,s=divmod(s,q);v+=n*k
    assert s==0;return v
maxExcess=max(Q*greedy(r)-c*r for r in range(Q));E=(maxExcess+Q-1)//Q

# use n+1 <= 2^(12+k) where k=floor(n/4096), tail constant 4*(n+1) endpoint pairs *5 starts <= 32*(n+1)
# u<=2^(17+k+E+c(n+1)/Q); six times exponent < n.
D=4096*Q;slope=D-6*(Q+c*4096);intercept=6*(17+E)*D+6*c*4096
assert slope>0
N0=max(4096,(intercept//slope)+1)

# exact finite proof each n, then combine contiguous same upper-F if a uniform bound works. Use exact Q grid cap for first n, greedy extension for bands.
ups=[(x[0],x[1],y[0],y[1]) if x[2]>0 else (y[0],y[1],x[0],x[1]) for x,y in zip(cf,cf[1:])]
# (E,F,A,D), select smallest upper F > C by sorted F. Need F*C<=2^n.
ups.sort(key=lambda x:x[1]);Fs=[z[1] for z in ups]
# for each n M=exact max over n+1 <= Q; for N0 small use direct cap
bands=[];fails=[];n=68
while n<N0:
    M=cap(n+1) if n+1<=Q else greedy(n+1)
    C=5*(2*n+3)*2**M
    i=bisect_right(Fs,C)
    if i==len(ups) or Fs[i]*C>2**n:
        fails.append((n,M,C.bit_length(),None if i==len(ups) else Fs[i].bit_length()));n+=1;continue
    E1,F,A1,D1=ups[i];assert E1*D1-A1*F==1
    lo=n;hi=n
    # greedy extend band only as long as exact bound at right endpoint works at left
    while hi+1<N0:
        h=hi+1;Mh=cap(h+1) if h+1<=Q else greedy(h+1);Ch=5*(2*h+3)*2**Mh
        if Ch>=F or F*Ch>2**lo:break
        hi=h;M,C=Mh,Ch
    bands.append(dict(lo=lo,hi=hi,M=M,Cbits=C.bit_length(),E=str(E1),F=str(F),A=str(A1),D=str(D1)))
    n=hi+1

# analytic constants: log9=2log3, log24=3log2+log3
assert 2*l3[0]*100>208*S and (3*l2[0]+l3[0])*100>312*S
assert 180000**4*9**19<125**19
assert 10**9<2**30 and 180000<2**18 and 74000<2**17 and 4*(30+18)+19*17<540
assert 3600*3575*3551<10000*25**2*95**2
assert 5*49**2<11*1176 and 2*1680*11<37000 and 2*1680*288000<10**9
assert not bad
assert not fails and bands[0]['lo']==68 and bands[-1]['hi']==N0-1
assert all(a['hi']+1==b['lo'] for a,b in zip(bands,bands[1:]))
assert 0<c<Q
print(json.dumps(dict(c=c,caps=caps,maxExcess=maxExcess,E=E,N0=N0,tailSlope=slope,tailIntercept=intercept,small=small,finite=bands,fails=fails,gridChecks=4900,cfCount=len(cf)),indent=2))
