#!/usr/bin/env python3
"""Exact fixed-(d,h,A,D) mixed quadratic pricing via rational univariate signs.
Requires SymPy for exact rational root isolation. No floating-point feasibility.
"""
from fractions import Fraction as F
import sympy as S
T=S.Symbol('t')

def R(x):
    if isinstance(x,float): raise TypeError('use exact rational inputs')
    return S.Rational(x)

def poly(x): return S.Poly(x,T,domain=S.QQ)

def strict_witness(expressions, fixed=None):
    """Return a rational t in [-1,1] at which all given polys are strictly positive, or None."""
    ps=[poly(x) for x in expressions]
    if any(p.is_zero for p in ps): return None
    good=lambda t: all(p.eval(t)>0 for p in ps)
    if fixed is not None: return fixed if good(fixed) else None
    for t in [-1,0,1]:
        if good(t): return S.Rational(t)
    ps=[p for p in ps if p.degree()>0 or p.eval(0)<=0]
    if any(p.degree()==0 for p in ps): return None
    if not ps: return S.Rational(0)
    p=poly(1)
    for q in ps: p*=q
    p=p.sqf_part()
    # Endpoint roots cannot be strict witnesses; remove them for open-cell isolation.
    for e in [-1,1]:
        if p.eval(e)==0: p=p.exquo(poly(T-e))
    if p.degree()==0: return S.Rational(0) if good(0) else None
    # Refine until all root intervals are strictly separated from one another and
    # the domain endpoints. Distinct roots are finite and interior, hence termination.
    eps=S.Rational(1,16)
    while True:
        xs=[(l,h) for (l,h),m in p.intervals(inf=-1,sup=1,eps=eps)]
        if (not xs or (xs[0][0]>-1 and xs[-1][1]<1 and
                        all(xs[i][1]<xs[i+1][0] for i in range(len(xs)-1)))):
            break
        eps/=16
    bounds=[(S.Rational(-1),S.Rational(-1))]+xs+[(S.Rational(1),S.Rational(1))]
    for (_,l),(h,_) in zip(bounds,bounds[1:]):
        t=(l+h)/2
        if good(t): return t
    return None

def data(d,h,A,D):
    d,h,A,D=map(R,(d,h,A,D))
    if not (0<=d<=R('0.13') and 0<=h<=R('0.13')): raise ValueError('deficits out of scope')
    a=d/2; c=h/2; b=1-a; e=1-c; W=R('1/2')-A
    P=a*c-A*A; Q=b*e-D*D
    if P<0 or abs(D)>W: raise ValueError('empty fiber')
    assert Q>0 and W>0
    return a,b,c,e,A,D,W,P,Q

def price_test(d,h,A,D,qB,qC,L):
    """Return (is_upper_bound, exact certificate/witness data).
    Only the mixed price qB*B^2+qC*C^2 is tested. Other fixed terms are additive.
    The two charts cover every nonzero (B,C), including negative ratios.
    """
    a,b,c,e,A,D,W,P,Q=data(d,h,A,D)
    qB,qC,L=map(R,(qB,qC,L))
    if L<0: return False, {'kind':'origin','value':'0'}
    if P==0:
        if a==0 and c>0: cap=min(c*Q/e,(W-abs(D))**2); val=max(0,qC)*cap
        elif c==0 and a>0: cap=min(a*Q/b,(W-abs(D))**2); val=max(0,qB)*cap
        else: val=R(0)
        return val<=L, {'kind':'singular_exact_price','value':str(val)}
    if qB<=0 and qC<=0: return True, {'kind':'nonpositive_weights','value':'0'}
    # s is the squared amplitude, B=u sqrt(s), C=v sqrt(s).
    # A sign witness at s=L/q means there is a strictly larger feasible s.
    for chart in ('B','C'):
        u,v=(R(1),T) if chart=='B' else (T,R(1))
        q=qB*u*u+qC*v*v
        f=P*b*q-a*v*v*L; g=P*e*q-c*u*u*L
        j=P*D*q+A*u*v*L
        ps=[q,f,g,f*g-j*j]
        fixed=None
        for slack,slope,zero_t in [(W-D,u+v,-1),(W+D,u-v,1)]:
            if slack==0:
                fixed=R(zero_t)
            else: ps.append(slack*slack*q-L*slope*slope)
        t=strict_witness(ps,fixed)
        if t is not None:
            U=R(u.subs(T,t)); V=R(v.subs(T,t)); Qw=qB*U*U+qC*V*V
            # Produce a rational feasible squared amplitude with strict improvement.
            s0=L/Qw; delta=R(1)
            for _ in range(4096):
                s=s0+delta
                f0=P*b-a*V*V*s;g0=P*e-c*U*U*s;j0=P*D+A*U*V*s
                if f0>=0 and g0>=0 and f0*g0>=j0*j0 and s*(U+V)**2<=(W-D)**2 and s*(U-V)**2<=(W+D)**2:
                    assert Qw*s>L
                    return False, {'kind':'radial_witness','chart':chart,'t':str(t),'s':str(s),'value':str(Qw*s)}
                delta/=2
            # Bound classification already exact; witness step has only resource cap.
            return False, {'kind':'strict_polynomial_witness','chart':chart,'t':str(t),'threshold_s':str(s0)}
    return True, {'kind':'no_strict_direction_in_either_chart'}

def enclosure(d,h,A,D,qB,qC,bits=20):
    a,b,c,e,A,D,W,P,Q=data(d,h,A,D);qB,qC=map(R,(qB,qC))
    lo=R(0);hi=max(0,qB)*a*e+max(0,qC)*b*c
    for _ in range(bits):
        m=(lo+hi)/2
        if price_test(d,h,A,D,qB,qC,m)[0]: hi=m
        else: lo=m
    return lo,hi
