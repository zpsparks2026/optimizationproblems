# Second supplementary local implementation; same research actor, not third-party/native.
import math,json
S=1<<21000

def log_interval(a,b):
    # exact powers recurrence, fixed-point directed multiplication by rational
    v,w=a-b,a+b
    low=S*v//w; high=(S*v+w-1)//w; L=U=0
    for j in range(1,60000,2):
        if high<=2: return L,U+4
        L+=2*low//j; U+=(2*high+j-1)//j
        low=low*v*v//(w*w); high=(high*v*v+w*w-1)//(w*w)
    raise ArithmeticError
l2=log_interval(2,1); l32=log_interval(3,2); l3=tuple(a+b for a,b in zip(l2,l32))
assert 14500*l2[0]>10047*S
# independently verify exact LCM coverage using direct gcd, per-k conservative interval and union difference array
assert 125**1000>2**6965 and 16206**1000<2**13985
H0,H1=9000,100000
marks=[0]*(H1-H0+1);d=1;prev=0;count=0
for k in range(1,26001):
    for v in range(prev+1,2*k+4): d=d//math.gcd(d,v)*v
    prev=2*k+3
    b=d.bit_length(); low=max(H0,(6*(26000+1000*b+13985*k)+24999)//25000); high=min(H1-1,(6965*k-12000-1000*b)//1000)
    if low<=high: marks[low-H0]+=1;marks[high-H0+1]-=1;count+=1
active=0; min_cover=10**9
for x in marks[:-1]: active+=x;min_cover=min(min_cover,active)
assert min_cover>=1
# independent continued fraction from opposite interval endpoint, signs and determinant and strict gap.
A,B=l3[1],l2[0]; pp,qq=1,0;p0,q0=0,1;prev=None;last=2;nb=0;upp=[]
while B:
    a,A,B=A//B,B,A%B
    p,q=a*pp+p0,a*qq+q0;p0,pp,q0,qq=pp,p,qq,q
    lo=p*l2[0]-q*l3[1];hi=p*l2[1]-q*l3[0]
    assert lo>0 or hi<0
    sign=1 if lo>0 else -1;delta=lo if sign==1 else -hi
    if prev:
        r,s,sg,dlt=prev
        assert r*q-p*s in (-1,1) and sg==-sign
        upp.append(q if sign==1 else s)
        if s>=2:
            assert s==last and q>s
            # bit intervals fast path, exact comparison at close endpoints
            if 25*(s.bit_length()-1)<6*(2*q).bit_length():assert s**25>(2*q)**6
            if 6*(dlt.bit_length()-1)+25*(s.bit_length()-1)<6*(2*l2[1]).bit_length():assert dlt**6*s**25>(2*l2[1])**6
            last=q;nb+=1
            if q>=2**9000:break
    prev=p,q,sign,delta
assert last>=2**9000
# Physical arcs computed via range addition for every cyclic arc start, not sorted windows.
Q,P,N=24727,15601,32768;c=4752
assert math.gcd(P,Q)==1 and Q*l2[0]>P*l3[1]
assert Q*(log_interval(247,200)[1]+(S+10**12-1)//10**12+Q*l2[1]-P*l3[0])<c*l3[0]
assert 68*10**12<3*2**68

def arc(q):
    dif=[0]*(Q+1)
    for j in range(q):
        x=P*j%Q;a=(x-c+1)%Q
        if a<=x:dif[a]+=1;dif[x+1]-=1
        else:dif[0]+=1;dif[x+1]-=1;dif[a]+=1;dif[Q]-=1
    v=m=0
    for z in dif[:-1]:v+=z;m=max(m,v)
    return m
caps=[(q,arc(q)) for q in (Q,1054,485,84,19,8,3,2,1)]
def g(r):
    z=0
    for q,v in caps:a,r=divmod(r,q);z+=a*v
    return z
ex=max(Q*g(r)-c*r for r in range(Q));E=(ex+Q-1)//Q
assert E==18
slope=6*N*Q-31*(Q+N*c);intercept=31*N*((20+E)*Q+c)
assert slope*N>intercept and slope>0
upp=sorted(set(upp));j=0;old=0;slack=10**9
for n in range(68,N):
    M=arc(n+1) if n<512 else (c*(n+1)+E*Q)//Q
    assert M>=old;old=M
    C=6*(2*n+3)<<M
    while upp[j]<=C:j+=1
    F=upp[j];assert C<F and C*F<=2**n
    slack=min(slack,n-(C*F).bit_length()+1)
print(json.dumps(dict(scope='same-actor independent local replay only',lcm_intervals=count,dyadic_heights=H1-H0,min_cover=min_cover,denominator_bands=nb,last_bits=last.bit_length(),physical_heights=N-68,arc_caps=caps,remainder_excess=ex,min_slack=slack,tail_slope=slope,tail_margin=slope*N-intercept)))
