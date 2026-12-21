"""Independent polynomial construction (Legendre derivative) and exact Sturm root counting."""
import json, pathlib, sympy as S
from math import factorial
root=pathlib.Path(__file__).resolve().parent
rows=json.loads((root/'certificates.json').read_text())
x=S.symbols('x'); R=S.Rational

def G(k):
    n=k+1
    # Rodrigues expansion of P_n, then P_n'/P_n'(1).
    p=sum((-1)**j*R(factorial(2*n-2*j),2**n*factorial(j)*factorial(n-j)*factorial(n-2*j))*x**(n-2*j) for j in range(n//2+1))
    d=S.diff(p,x)
    return S.expand(d/d.subs(x,1))

def variation(sturm,t):
    signs=[S.sign(p.subs(x,t)) for p in sturm]
    signs=[s for s in signs if s]
    return sum(a!=b for a,b in zip(signs,signs[1:]))

out=[]
for row in rows:
    a,b,w=[R(row[k]) for k in ('a','b','w')]
    v=row['coefficients'];D=row['denominator']; f=sum(R(c,D)*G(k) for k,c in enumerate(v) if c)
    assert f.subs(x,1)==R(sum(v),D) and all(c>=0 for c in v)
    st=[]
    for l,r,h in [(-1,-b,1+w),(-b,-a,1),(-a,R(1,2),0)]:
        p=S.expand(h-f); seq=S.sturm(p,x)
        vl,vr=variation(seq,l),variation(seq,r)
        assert p.subs(x,l)>0 and p.subs(x,r)>0 and vl==vr
        st.append([vl,vr])
    L=R(43*43*v[0]-43*sum(v),2*D)
    out.append(dict(a=str(a),b=str(b),w=str(w),L=str(L),integer_min=int(S.floor(w.q*L))+1,sturm_variations=st))
print(json.dumps(dict(rows=out,exact_interval_checks=3*len(out)),indent=2))
