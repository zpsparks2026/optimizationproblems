"""Author-side alternate interval replay of vertex X0/E0 in Gu's pinned proof.
Use exact integer polynomial convolution plus an explicit uniform error bound
for moment integrals. This is not the upstream Arb checker or native execution.
"""
from pathlib import Path
import hashlib, sys
# Use the already verified q/W replay source without recomputing its 48 sides.
source=Path(__file__).with_name('gu_bloch_iv_replay.py').read_bytes()
assert hashlib.sha256(source).hexdigest()=='724112d6a57181517ab7de57c62bb34edaf0e34cdfc8aa971f9677c91b499b66'
exec(source.decode().split('# Logarithmic area')[0])
# Enclose the previously computed W upper expression with outward decimal padding.
W=R(['0.50074522355746631819034158021178147296801440','0.50074522355746631819034158021178147296802078'])
from functools import lru_cache
from fractions import Fraction
from time import monotonic
radius=R('0.56375'); assert radius<rm
q=sigma**12; ee=exp(R(1))
high=ee*(6*q/(1-q)**2+3*q/(2*(1-q)))
assert high<R('0.05') and 2/(3*s3-2*high)<R('0.393')
q=rm**12
T0=R('0.393')*ee*q**2*(6*(2-q)/(1-q)**2+R('1.5')/(1-q))
T1=R('0.393')*ee*q**2*(6*(4-3*q+q*q)/(1-q)**3+R('1.5')*(2-q)/(1-q)**2)
a1=-(1-3*rm**2)/(13-15*rm**2)
err1=-a1*T0+12*(1-rm**2)*T1/(13-15*rm**2)
assert T0<R('0.000016') and err1<R('0.000031')
assert abs(a1)+T0+err1<R('0.0057')
assert 2*(T0+err1)+2*R('0.0057')**2/(1-R('0.0057'))<R('0.000161')
def bilateral(data):return data+[(-hi,-lo,-k,-eps) for lo,hi,k,eps in data]
vertices=[('P',sigma,0,bilateral([(3,5,3,-1),(5,9,1,1),(9,11,-1,-1)])),('Q',sin(alpha),0,bilateral([(1,7,1,1)])),('E5',sigma,5,[(-6,-2,-1,-1),(-2,0,1,1),(0,4,3,-1)]),('E7',sigma,7,[(-4,-2,3,-1),(-2,2,1,1),(2,4,-1,-1)]),('E9',sigma,9,[(-4,0,-1,-1),(0,2,1,1),(2,6,3,-1)]),('E11',sigma,11,[(0,6,-1,-1)]),('Q5',sin(alpha),5,[(-4,2,1,1)]),('Q7',sin(alpha),7,[(0,6,1,1)])]
roots=[exp(I*pi*j/12) for j in range(24)]
def mean_arc(n,lo,hi):return Z(R(hi-lo)/24) if n==0 else (roots[(hi*n)%24]-roots[(lo*n)%24])/(2*pi*I*n)
def moment(poly,u):return sum(z/(u+n) for n,z in enumerate(poly))
# For x in [0,1], |P(x)-P0(x)| <= e = sum_i epsilon_i.
# S=sum_i |c_i| gives |P(x)^2-P0(x)^2| <= e*(2*S+e).
# Integration with weight x bounds the error by e*(2*S+e)/2.
# Convert dyadic interval endpoints exactly at scale 10^35.
SCALE=10**35
def floor_scaled(t):
    sign,man,exponent,bc=t; v=(-man if sign else man)*SCALE
    return v<<exponent if exponent>=0 else v//(1<<(-exponent))
def ceil_scaled(t):
    sign,man,exponent,bc=t; v=(-man if sign else man)*SCALE
    return v<<exponent if exponent>=0 else -((-v)//(1<<(-exponent)))
def sqcoeff_int(seq):
    if not seq:return []
    n=len(seq); m=max(map(abs,seq)); bits=max(1,2*m.bit_length()+n.bit_length()+1)
    mask=(1<<bits)-1
    p=sum(max(v,0)<<(bits*i) for i,v in enumerate(seq)); q=sum(max(-v,0)<<(bits*i) for i,v in enumerate(seq))
    pp=p*p; qq=q*q; pq=p*q
    return [((pp>>(bits*i))&mask)+((qq>>(bits*i))&mask)-2*((pq>>(bits*i))&mask) for i in range(2*n-1)]
def square_moment(real_coeffs):
    centers=[]; errors=[]
    for c in real_coeffs:
        lo=floor_scaled(c._mpi_[0]);hi=ceil_scaled(c._mpi_[1]); assert lo<=hi
        mid=(lo+hi)//2;centers.append(mid);errors.append(max(mid-lo,hi-mid))
    S=sum(map(abs,centers)); e=sum(errors)
    cs=sqcoeff_int(centers)
    v=sum((Fraction(c,k+2) for k,c in enumerate(cs)),Fraction(0))/SCALE**2
    err=Fraction(e*(2*S+e),2*SCALE**2)
    v0=v-err;v1=v+err
    left=R(v0.numerator)/v0.denominator;right=R(v1.numerator)/v1.denominator
    return R([left.a,right.b])
assert sqcoeff_int([2,-3,4])==[4,-12,25,-24,16]
assert sqcoeff_int([-2,0,3,-4])==[4,0,-12,16,9,-24,16]
poly=[R(['0.1','0.1000001']),R('-0.3'),R('0.4')]
ref=moment(conv(poly,poly),2); fast=square_moment(poly)
assert ref.a<=fast.b and fast.a<=ref.b
assert fast>R('0') and not fast>R('1')
def mode_energy(m,plus,minus):
    if m==0:return square_moment([z.real for z in plus])
    L=2*m*plus[m-1] if m<=len(plus) else Z(0)
    H=[a*(n+m+1)/(n-m+1)+conj(b) if n!=m-1 else Z(0) for n,(a,b) in enumerate(zip(plus,minus))]
    i1=moment(H,m+1)-L/(2*m)**2
    i2=(square_moment([z.real for z in H])+square_moment([z.imag for z in H])-2*(conj(L)*sum(z/(n+m+1)**2 for n,z in enumerate(H))).real+2*abs(L)**2/(2*m)**3)
    return (i2-2*m*abs(i1)**2)/2
def vertex(name,parent,j,data):
    start=monotonic();p=Z(parent)
    if j:
        mu=2*rm/(1+rm**2);z=parent*roots[(-j)%24];p=(mu-z)/(1-mu*z)
    e1=a1*(radius/rm)**12*(1 if j else -1); nmax=240 if name=='P' else 64
    assert (radius/abs(p))**(nmax+1)/(abs(p)-radius)+radius**(nmax+1)/(1-radius)<R('1e-6')
    G=[];p1=1/p;p2=conj(p);r1=radius/p;r2=radius*conj(p)
    for n in range(nmax+1):G.append(p1-p2);p1*=r1;p2*=r2
    @lru_cache(None)
    def coefficients(n):
        char=H=D=Z(0)
        for lo,hi,k,eps in data:
            arc=mean_arc(n,lo,hi);h=roots[(4*(k-j))%24]*arc
            char+=arc;H+=h;D+=eps*h
        return char,H,I*D/d-t*bb*H/2
    # Hermitian pairing: diagonal once and strict upper triangle twice.
    i0=sum(abs(g)**2*coefficients(0)[0].real/(2*n+2) for n,g in enumerate(G))
    i0+=2*sum((G[n]*conj(G[k])*coefficients(n-k)[0]).real/(n+k+2) for n in range(len(G)) for k in range(n))
    g2=conv(G,G)
    i1=sum((c*(coefficients(n-2)[1]/(n+2)+e1*(coefficients(n-14)[1]-coefficients(n+10)[1])/(n+14))).real for n,c in enumerate(g2))
    X0=radius**2*(i0+i1)/2
    def polar(m):
        F=[Z(0)]*(nmax+13)
        for n,g in enumerate(G):
            u=n-3-m
            F[n]+=g*coefficients(u)[2]+t*(aa-bb/2)*conj(g)*coefficients(-n-1-m)[0]
            F[n+12]+=e1*g*(coefficients(u-12)[2]-coefficients(u+12)[2])
        return F
    E0=radius**2*sum(mode_energy(m,polar(m),polar(-m)) for m in range(97))
    mult=6 if j else 3
    print(json.dumps({'vertex':name,'X':str(mult*X0),'E':str(mult*E0),'seconds':monotonic()-start}),flush=True)
    return mult*X0,mult*E0
chosen=set(sys.argv[1:])
if chosen:
    assert chosen <= {v[0] for v in vertices}
    for v in vertices:
        if v[0] in chosen: vertex(*v)
    sys.exit(0)
X0,E0=map(sum,zip(*(vertex(*v) for v in vertices)))
print('TOTALS',X0,E0,flush=True)
assert X0>R('0.21767') and R('0.086738')<E0<R('0.086739')
eg=R('1e-6')*radius*sqrt(R(21));es=R('0.000161')
err_x=(sqrt(W)*2+eg)*eg+es*(sqrt(W)+eg)**2/2
err_b=(1/d+t*bb/2)*(es*(sqrt(W)+eg)+eg)+t*(aa-bb/2)*eg
assert err_x<R('0.00006') and err_b<R('0.00014')
assert A<R('0.471861654')
assert not X0>R('0.218') and not E0>R('0.08674')
print(json.dumps({'X0':str(X0),'E0':str(E0),'err_x':str(err_x),'err_b':str(err_b),'controls':'pass'}),flush=True)
print('PASS: translated vertex enclosures; not native or independent third-party.')
