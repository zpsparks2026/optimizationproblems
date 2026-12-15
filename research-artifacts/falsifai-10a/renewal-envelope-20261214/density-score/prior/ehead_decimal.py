"""Independent outward Decimal evaluation of the pinned Du/Peng analytic head allowance.
Does not evaluate physical head coefficients, tail moments, Loewner or derivative panels.
Requires Python Decimal correctly rounded exp/sqrt and directed arithmetic.
Use the actual pinned physical JSON; --subset is a source-linked diagnostic ingress.
"""
import argparse, hashlib, json, time
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, getcontext, setcontext
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

KEYS=('linear','frequency_step','sine_coefficients','outer_profile','dimension')
PHYS_BLOB='047483ec8440c8ce7e9f420874a43bdddf065df3'
SPEC_BLOB='d004678ec512416f44a7a30973feeaa608a63425'

def need(ok,msg):
    if not ok: raise ValueError(msg)

def blob(b): return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()

def configure(prec):
    global UP,DN
    UP=Context(prec=prec,rounding=ROUND_CEILING,Emin=-999999,Emax=999999)
    DN=Context(prec=prec,rounding=ROUND_FLOOR,Emin=-999999,Emax=999999)
    setcontext(UP)

def frac(q):
    q=Q(q);n,d=D(q.numerator),D(q.denominator)
    return I(DN.divide(n,d),UP.divide(n,d))

class I:
    def __init__(self,l,h=None):
        self.l=D(l); self.h=self.l if h is None else D(h)
        need(self.l<=self.h and self.l.is_finite() and self.h.is_finite(),'bad interval')
    def __add__(self,y):
        y=as_i(y);return I(DN.add(self.l,y.l),UP.add(self.h,y.h))
    __radd__=__add__
    def __neg__(self):return I(self.h.copy_negate(),self.l.copy_negate())
    def __sub__(self,y):return self+-as_i(y)
    def __rsub__(self,y):return as_i(y)+-self
    def __mul__(self,y):
        y=as_i(y);a,b,c,d=self.l,self.h,y.l,y.h
        if a>=0 and c>=0:return I(DN.multiply(a,c),UP.multiply(b,d))
        return I(min(DN.multiply(x,z) for x in (a,b) for z in (c,d)),max(UP.multiply(x,z) for x in (a,b) for z in (c,d)))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=as_i(y);need(y.l>0,'nonpositive denominator');return self*I(DN.divide(D(1),y.h),UP.divide(D(1),y.l))
    def __rtruediv__(self,y):return as_i(y)/self
    def sqrt(self):
        need(self.l>=0,'sqrt domain')
        return I(max(D(0),DN.next_minus(DN.sqrt(self.l))),UP.next_plus(UP.sqrt(self.h)))
    def exp(self):return I(max(D(0),DN.next_minus(DN.exp(self.l))),UP.next_plus(UP.exp(self.h)))
    def __pow__(self,n):
        need(type(n) is int and n>=0,'power domain')
        a,b=self,I(1)
        while n:
            if n&1:b=b*a
            n//=2
            if n:a=a*a
        return b

def as_i(x):return x if isinstance(x,I) else I(x)
def sqrt_up(x):return UP.next_plus(UP.sqrt(x))
def sqrt_down(x):return max(D(0),DN.next_minus(DN.sqrt(x)))
def power_up(a,n):
    b=D(1)
    while n:
        if n&1:b*=a
        n//=2
        if n:a*=a
    return b

def atan_bounds(q,n=64):
    s=sum(((-1)**k*q**(2*k+1)/Q(2*k+1) for k in range(n)),Q(0));t=s+(-1)**n*q**(2*n+1)/Q(2*n+1)
    return min(s,t),max(s,t)

def pi_interval():
    a,b=atan_bounds(Q(1,5));c,d=atan_bounds(Q(1,239))
    return I(frac(16*a-4*d).l,frac(16*b-4*c).h)

def l2_up(xs):return sqrt_up(sum((x*x for x in xs),D(0)))

def run(phys,N=1603,F=1408,prec=60):
    configure(prec);t0=time.monotonic();M,L,J=60,I(40),72
    need(phys['dimension']==4 and len(phys['outer_profile'])==10 and len(phys['sine_coefficients'])==14,'profile geometry')
    pi=pi_interval();c=(2/pi).sqrt();delta=2*pi/L
    amps=[frac(abs(Q(z['amplitude']))) for z in phys['outer_profile']]
    freqs=[frac(abs(Q(z['frequency']))) for z in phys['outer_profile']]
    amp=sum(amps,I(0));deriv=sum((a*w for a,w in zip(amps,freqs)),I(0))
    facts=[D(factorial(k)) for k in range(N+M+1)]
    mom=[D(1),c.h]
    for k in range(2,N+M+1):mom.append(D(k-1)*mom[k-2])
    phase=c.h*power_up(amp.h,M+1)/facts[M+1]*sqrt_up(sum(((mom[j+M]*mom[j+M])/facts[j] for j in range(N+1)),D(0)))
    # The recurrence removes factorial square-root cancellation without changing the positive sum.
    sqrt_j_lower=[None]+[sqrt_down(D(j)) for j in range(1,N+1)]
    cached={}
    def mehler(t,a,da):
        key=(str(t.l),str(t.h))
        if key not in cached:
            inv=(1/t.sqrt()).h
            mul=(c/(1-t*t).sqrt().sqrt()).h
            ratios=[D(0)]+[sqrt_up(D(k)/t.l) for k in range(1,N+M+1)]
            powers=[D(1)]
            for _ in range(1,N):powers.append(powers[-1]*inv)
            cached[key]=(mul,ratios,powers)
        mul,ratios,powers=cached[key]
        # Base j=0: u_m = a^m / (sqrt(m!)*t^(m/2)).
        term=total=prevsum=D(1)
        for m in range(1,M+1):
            term=term*a.h/sqrt_down(DN.multiply(D(m),t.l))
            total+=term
            if m<M:prevsum+=term
        result=[mul*(total+da.h*prevsum)]
        coeff=[None]+[a.h/D(m) for m in range(1,M+1)]
        for j in range(1,N+1):
            term=powers[j-1]/sqrt_j_lower[j];z=term
            for m in range(1,M+1):
                term=term*coeff[m]*ratios[j+m-1];z+=term
            result.append(mul*z)
        return result
    t=frac(Q(997,1000));beta=frac(Q(1,3));ap=1+t
    base=mehler(t,amp,deriv)
    ell=frac(abs(Q(phys['linear'])));sines=[frac(abs(Q(z))) for z in phys['sine_coefficients']]
    step=abs(Q(phys['frequency_step']));ws=[frac(step*(i+1)) for i in range(len(sines))]
    var=4*ell*ell;Da=4*sum(sines,I(0));sig=var.sqrt()
    C=beta*Da*Da/(2*ap*(1-beta));cL=beta*L*L/(2*(ap+2*beta*var));mu=(beta*var/(2*ap)).sqrt()
    e3=(-3*cL).exp();need((2*e3).h<1,'alias convergence')
    ec=(C-cL).exp()
    alias0=(2*(Da+sig+mu*L)*ec/(1-2*e3)).h
    aliasn=(2*ec/(1-e3)).h
    aliases=[alias0*base[0]]+[aliasn*v for v in base[1:]]
    hx=frac(Q(1,640));yx=frac(Q(1,8));cut=I(32);T=F*delta
    den_strip=(2*pi*yx/hx).exp()-1
    gx=2*(yx*yx/2).exp()/den_strip
    # DN = sum binom(N,k) yx^(2k)/k!, positive upper recurrence.
    term=DN_upper=D(1);y2=(yx*yx).h
    for k in range(1,N+1):
        term=term*D(N-k+1)*y2/D(k*k);DN_upper+=term
    mass=((1+gx)*(1+gx*I(0,DN_upper))).sqrt()
    Bim=ell*yx+sum((v*((w*yx).exp()-(-w*yx).exp())/2 for v,w in zip(sines,ws)),I(0))
    xstrip=2*I(0,DN_upper).sqrt()*(yx*yx/2+T*Bim).exp()/den_strip
    ztail=cut/(2*ap).sqrt()
    # erfc(z) <= exp(-z^2)/(sqrt(pi)*z) for z>0, by replacing 1 with u/z in the Gaussian tail integral.
    erfc=(-ztail*ztail).exp()/(pi.sqrt()*ztail)
    invt=1/t.sqrt()
    xtail=(1/(1-t*t).sqrt().sqrt())*(invt**N)*ap.sqrt()*I(0,erfc.h)
    db=frac(Q(1,100));xbin=mass*((T*db)**(J+1))/int(facts[J+1]);eta=I(N+1).sqrt()*(xstrip+xtail+xbin)
    tensor=4*eta+6*eta**2+4*eta**3+eta**4
    harmonic=sum((D(1)/D(n) for n in range(1,F+1)),D(0))
    inner0=(c*ap.sqrt()*I(0,harmonic)*tensor).h
    innern=(c*delta*F*ap.sqrt()*tensor).h
    inner=[inner0*base[0]]+[innern*v for v in base[1:]]
    best=[None]*(N+1)
    for tq in ('0.90','0.94','0.96','0.98','0.99','0.995','0.998'):
        tt=frac(Q(tq))
        for yq in ('0.15','0.25','0.35','0.45','0.55','0.70'):
            y=frac(Q(yq));coshs=[((w*y).exp()+(-w*y).exp())/2 for w in freqs]
            aa=sum((v*z for v,z in zip(amps,coshs)),I(0));dd=sum((v*w*z for v,w,z in zip(amps,freqs,coshs)),I(0))
            factor=(1+tt).sqrt()/2*(y*y/(2*(1-tt))).exp()
            ey=(-y*(F+1)*delta).exp()/(1-(-y*delta).exp())
            pref=(2*c*delta*factor*ey).h
            mc=mehler(tt,aa,dd)
            for j,v in enumerate(mc):
                v=pref*v
                if j==0:v=v/((F+1)*delta).l
                if best[j] is None or v<best[j]:best[j]=v
    integ=l2_up([a+b+d for a,b,d in zip(aliases,best,inner)])
    err=phase+integ;E=pi.h/2*err*(2+err)
    return {'precision':prec,'N':N,'F':F,'phase_upper':str(phase),'alias_l2_upper':str(l2_up(aliases)),'frequency_l2_upper':str(l2_up(best)),'inner_l2_upper':str(l2_up(inner)),'E_head_upper':str(E),'required_ceiling':'2e-15','passes_ceiling':E<D('2e-15'),'rejects_1e-15_control':E>D('1e-15'),'seconds':time.monotonic()-t0,'scope':'independent directed analytic E_head allowance only; not physical head or tail or native receipt'}

def main():
    p=argparse.ArgumentParser();p.add_argument('physical',type=Path);p.add_argument('--spec',type=Path);p.add_argument('--subset',action='store_true');p.add_argument('--prec',type=int,default=60);a=p.parse_args()
    raw=a.physical.read_bytes();phys=json.loads(raw)
    if not a.subset:
        need(blob(raw)==PHYS_BLOB,'physical source hash');need(a.spec is not None,'spec required');s=a.spec.read_bytes();need(blob(s)==SPEC_BLOB,'spec source hash');spec=json.loads(s)['parameters'];need(spec['N']==1603 and spec['F']==1408,'source grid')
    subset={k:phys[k] for k in KEYS};digest=hashlib.sha256(json.dumps(subset,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()
    result=run(phys,prec=a.prec);result.update({'input_subset_sha256':digest,'source_ingress':'subset extracted from pinned source; compare digest independently' if a.subset else 'full Git blobs verified'})
    print(json.dumps(result,indent=2));need(result['passes_ceiling'],'E_head exceeds ceiling')

if __name__=='__main__':main()
