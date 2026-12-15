"""Independent Gaussian moment replay using rigorous strip trapezoid and exact fixed-point dots.
Uses the independently tested ehead_decimal directed interval helpers.
Does not reuse Du's quadrature code or stored numerical moments.
"""
import argparse, hashlib, json, time, sys
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import factorial
from decimal import Decimal as D, ROUND_HALF_EVEN, ROUND_CEILING
sys.path.insert(0,str(Path(__file__).resolve().parent))
import ehead_decimal as E
I=E.I

def require(v,m):
    if not v: raise ValueError(m)

def parts(n,minv=1):
    if not n:yield ();return
    for k in range(minv,n+1):
        for rest in parts(n-k,k):yield (k,)+rest

def setparts(n):
    # Restricted growth strings, independent enumeration of labelled set partitions.
    def go(labels,largest):
        if len(labels)==n:
            yield tuple(tuple(i for i,j in enumerate(labels) if j==k) for k in range(largest+1));return
        for k in range(largest+2):yield from go(labels+[k],max(largest,k))
    if n==0:yield ();return
    yield from go([0],0)

def lp_add(A,B):
    R=defaultdict(Q,A)
    for k,v in B.items():R[k]+=v
    return {k:v for k,v in R.items() if v}
def lp_mul(A,B):
    R=defaultdict(Q)
    for a,x in A.items():
        for b,y in B.items():R[a+b]+=x*y
    return {k:v for k,v in R.items() if v}
def lp_product(polys):
    R={0:Q(1)}
    for P in polys:R=lp_mul(R,P)
    return R

def build(phys):
    # U^(r)=i^(r-1) V_r(e^(iS)); exact rational Laurent, conventional phase.
    V={r:({0:Q(1)} if r==1 else {}) for r in range(1,5)}
    for item in phys['outer_profile']:
        a=Q(item['amplitude']);f=Q(item['frequency']);require(f.denominator==1 and f>0 and f%2==0,'frequency')
        f=int(f)
        for r in V:
            v=a*f**r/2
            V[r]=lp_add(V[r],{f:v,-f:(-1)**(r+1)*v})
    bell={}
    for m in range(1,5):
        for P in setparts(m):
            k=len(P);bell[m,k]=lp_add(bell.get((m,k),{}),lp_product(V[len(block)] for block in P))
    groups={};polys={};smset=set();ds=set()
    for q in range(1,5):
        for alpha in parts(q):
            labels=tuple(i for i,v in enumerate(alpha) for _ in range(v));g=Counter()
            for P in setparts(q):
                if any(len({labels[i] for i in block})!=1 for block in P):continue
                mm=[[0]*4 for _ in range(4)]
                for block in P:mm[labels[block[0]]][len(block)-1]+=1
                g[len(P),tuple(tuple(row) for row in mm)]+=1
            for k in range(1,q+1):
                terms=[(m,mm,c) for (m,mm),c in sorted(g.items()) if m>=k]
                groups[alpha,k]=terms
                for a,(m,u,c) in enumerate(terms):
                    for n,v,e in terms[a:]:
                        sk=tuple(tuple(x+y for x,y in zip(ux,vx)) for ux,vx in zip(u,v));smset.update(sk)
                        for jc in range(3):
                            key=(min(m,n),max(m,n),k,jc)
                            if key not in polys:
                                R=lp_mul(bell[m,k],bell[n,k]);polys[key]=R if jc==0 else lp_mul(R,{2*jc:Q(1,2),-2*jc:Q(1,2)})
                            ds.update(d for d in polys[key] if d>=0)
    require(len(groups)*3==102 and all(d%2==0 for d in ds),'moment structure')
    require(all(sum((i+1)*x for i,x in enumerate(s))<=8 for s in smset),'derivative degree')
    return groups,polys,sorted(smset),sorted(ds)

def sincos(x,pi):
    # Any integer quadrant shift is exact; require reduced interval inside [-1,1].
    half=pi/2
    q=int((((x.l+x.h)/2)/half.h).to_integral_value(rounding=ROUND_HALF_EVEN))
    z=x-q*half;require(z.l>=-1 and z.h<=1,'trig reduction')
    z2=z*z;z2=I(max(D(0),z2.l),z2.h)
    st=s=z;ct=c=I(1)
    for k in range(1,29):
        st=st*(-z2)/((2*k)*(2*k+1));s=s+st
        ct=ct*(-z2)/((2*k-1)*(2*k));c=c+ct
    eps=E.frac(Q(1,factorial(57))).h
    s=s+I(-eps,eps);c=c+I(-eps,eps)
    if q%4==0:return clip(s),clip(c)
    if q%4==1:return clip(c),clip(-s)
    if q%4==2:return clip(-s),clip(-c)
    return clip(-c),clip(s)
def clip(x):return I(max(D(-1),x.l),min(D(1),x.h))
def rotate(s,c,t,u):return clip(s*u+c*t),clip(c*u-s*t)
def quant(x,S):
    # Exact integer center and integer error in scaled units.
    l=E.DN.multiply(x.l,D(S));h=E.UP.multiply(x.h,D(S));z=int((l+h)/2)
    d=max(E.UP.subtract(D(z),l),E.UP.subtract(h,D(z)),D(0))
    return z,int(d.to_integral_value(rounding=ROUND_CEILING))
def parity(s):return (s[1]+s[3])%2

def compute_1d(phys,smset,ds,prec=60,h_inv=256,R=16):
    E.configure(prec);pi=E.pi_interval();h=E.frac(Q(1,h_inv));a=E.frac(Q(1,8));S=1<<100
    ell=E.frac(Q(phys['linear']));cs=[E.frac(Q(v)) for v in phys['sine_coefficients']]
    ca=[E.frac(abs(Q(v))) for v in phys['sine_coefficients']];step=Q(phys['frequency_step']);ws=[E.frac(step*(i+1)) for i in range(14)]
    rpow=[[v*(w**r) for v,w in zip(cs,ws)] for r in range(5)]
    c0=(2*pi).sqrt();unit=[sincos(w*h,pi) for w in ws];angles=None
    A={s:[] for s in smset};Ae={s:0 for s in smset};T={(p,d):[] for p in (0,1) for d in ds};Te={k:0 for k in T}
    n=R*h_inv+1;start=time.monotonic();max_exp=[max(s[i] for s in smset) for i in range(4)]
    for k in range(n):
        x=I(k)*h
        if k%16==0:angles=[sincos(w*x,pi) for w in ws]
        else:angles=[rotate(s,c,t,u) for (s,c),(t,u) in zip(angles,unit)]
        b=[ell*x,ell,I(0),I(0),I(0)]
        for j,(s,c) in enumerate(angles):
            b[0]=b[0]+rpow[0][j]*s;b[1]=b[1]+rpow[1][j]*c;b[2]=b[2]-rpow[2][j]*s;b[3]=b[3]-rpow[3][j]*c;b[4]=b[4]+rpow[4][j]*s
        # Gaussian weight includes trapezoid factor and positive-half symmetry.
        weight=(h/c0)*(-x*x/2).exp()*(1 if k==0 else 2)
        powers=[]
        for j,m in enumerate(max_exp):
            arr=[I(1)]
            for _ in range(m):arr.append(arr[-1]*b[j+1])
            powers.append(arr)
        for sm in smset:
            v=weight
            for j,e in enumerate(sm):v=v*powers[j][e]
            z,e=quant(v,S);A[sm].append(z);Ae[sm]=max(Ae[sm],e)
        s,c=sincos(2*b[0],pi);u,v=I(0),I(1)
        for d in range(0,max(ds)+1,2):
            if d in ds:
                for p,trig in ((0,v),(1,u)):
                    z,e=quant(trig,S);T[p,d].append(z);Te[p,d]=max(Te[p,d],e)
            u,v=rotate(u,v,s,c)
        if k and k%1024==0:print('nodes',k,'elapsed',round(time.monotonic()-start,2),flush=True)
    # For every real shift |Im z|<=a, bound derivatives by cosh and Im B by sinh.
    cc=[((w*a).exp()+(-w*a).exp())/2 for w in ws];ss=[((w*a).exp()-(-w*a).exp())/2 for w in ws]
    ell_abs=E.frac(abs(Q(phys['linear'])))
    Ls=[(ell_abs if r==1 else I(0))+sum((v*(w**r)*co for v,w,co in zip(ca,ws,cc)),I(0)) for r in range(1,5)]
    L0=[(ell_abs if r==1 else I(0))+sum((v*w**r for v,w in zip(ca,ws)),I(0)) for r in range(1,5)]
    imB=ell_abs*a+sum((v*si for v,si in zip(ca,ss)),I(0))
    stripden=(2*pi*a/h).exp()-1
    tailscalar=(2/c0/I(R))*(-I(R*R)/2).exp()
    stripscalars={d:(2*(a*a/2+d*imB).exp()/stripden).h for d in ds}
    J={};maxerr=Q(0);maxround=Q(0);maxstrip=Q(0);maxtail=Q(0);scale=10**45
    for sm in smset:
        prod=I(1);prod0=I(1)
        for j,e in enumerate(sm):prod=prod*(Ls[j]**e);prod0=prod0*(L0[j]**e)
        tail=(prod0*tailscalar).h;absA=sum(abs(x) for x in A[sm]);p=parity(sm)
        for d in ds:
            if d==0 and p:J[sm,d]=(Q(0),Q(0));continue
            center=Q(sum(x*y for x,y in zip(A[sm],T[p,d])),S*S)
            rounding=Q(n*Ae[sm]*S+Te[p,d]*absA,S*S)
            strip=Q(E.UP.multiply(prod.h,stripscalars[d]));terr=Q(tail);err=rounding+strip+terr
            low=(center-err)*scale;high=(center+err)*scale
            lo=low.numerator//low.denominator;hi=-((-high.numerator)//high.denominator)
            J[sm,d]=(Q(lo,scale),Q(hi,scale));maxerr=max(maxerr,err);maxround=max(maxround,rounding);maxstrip=max(maxstrip,strip);maxtail=max(maxtail,terr)
    def sci(q):return str(E.UP.divide(D(q.numerator),D(q.denominator)))
    return J,{'nodes':n,'scale_bits':100,'h_inv':h_inv,'R':R,'strip_a':'1/8','max_quant_A':max(Ae.values()),'max_quant_T':max(Te.values()),'max_abs_1d_error':sci(maxerr),'max_round_error':sci(maxround),'max_strip_error':sci(maxstrip),'max_discrete_tail_error':sci(maxtail),'seconds':time.monotonic()-start}

def mul(x,y):
    p=[a*b for a in x for b in y];return min(p),max(p)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scalar(x,c):return mul(x,(c,c))
def assemble(groups,polys,J):
    result={};terms_count=0
    for (alpha,k),terms in groups.items():
        for jc in range(3):
            tot=(Q(0),Q(0))
            for i,(m,u,c) in enumerate(terms):
                for j in range(i,len(terms)):
                    n,v,e=terms[j];mm=tuple(tuple(x+y for x,y in zip(ux,vx)) for ux,vx in zip(u,v));aexp=m+n-2*k;odd=sum(parity(s) for s in mm)
                    require((aexp+odd)%2==0,'real phase');sign=(-1)**((aexp+odd)//2)
                    poly=polys[min(m,n),max(m,n),k,jc];acc=(Q(0),Q(0))
                    for d,f in poly.items():
                        if d<0:continue
                        require(poly.get(-d,Q(0))==(-1)**aexp*f,'Laurent symmetry')
                        prod=(Q(1),Q(1))
                        for sm in mm:prod=mul(prod,J[sm,d])
                        acc=add(acc,scalar(prod,sign*f*(1 if d==0 else 2)));terms_count+=1
                    tot=add(tot,scalar(acc,c*e*(1 if i==j else 2)))
            require(jc!=0 or tot[1]>=0,'square moment');result[(alpha,k,jc)]=tot
    require(len(result)==102,'result count')
    return result,terms_count

def outward(v,scale):
    x=v*scale;return x.numerator//x.denominator,-((-x.numerator)//x.denominator)

def main():
    p=argparse.ArgumentParser();p.add_argument('physical',type=Path);p.add_argument('--subset',action='store_true');p.add_argument('--prec',type=int,default=60);p.add_argument('--h-inv',type=int,default=256);p.add_argument('--output',type=Path,required=True);p.add_argument('--structure-only',action='store_true');a=p.parse_args()
    raw=a.physical.read_bytes();phys=json.loads(raw);require(a.subset or E.blob(raw)==E.PHYS_BLOB,'source blob')
    digest=hashlib.sha256(json.dumps({k:phys[k] for k in E.KEYS},separators=(',',':')).encode()).hexdigest()
    groups,polys,smset,ds=build(phys);print(json.dumps({'groups':len(groups),'moment_exponents':len(smset),'frequency_count':len(ds),'dmax':max(ds),'subset_sha256':digest}),flush=True)
    if a.structure_only:return
    J,meta=compute_1d(phys,smset,ds,prec=a.prec,h_inv=a.h_inv);out,terms=assemble(groups,polys,J);S=10**30
    rows={json.dumps(alpha,separators=(',',':'))+'_'+str(k)+'_'+str(jc):[str(outward(lo,S)[0]),str(outward(hi,S)[1])] for (alpha,k,jc),(lo,hi) in out.items()}
    widths=[Q(int(r[1])-int(r[0]),S) for r in rows.values()]
    report={'status':'LOCAL_OUTWARD_MOMENTS_ONLY','input_subset_sha256':digest,'precision':a.prec,'meta':meta,'moments':len(J),'assembled':len(rows),'assembly_terms':terms,'scale':str(S),'rows':rows,'max_assembled_width':str(float(max(widths))),'scope':'actual source-linked numerical moment enclosures; analytic theorem and Decimal rounding assumptions; no Loewner or derivative or physical head or native receipt'}
    with a.output.open('x') as f:json.dump(report,f,indent=2)
    print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2),flush=True)

if __name__=='__main__':main()
