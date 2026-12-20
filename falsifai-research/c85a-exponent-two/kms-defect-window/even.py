"""Even first wrap using exact, hash-pinned original C030 recursion."""
import hashlib, pathlib, sys, math
source=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../kms-general-wrap/check.py').read_bytes()
assert hashlib.sha1(b'blob '+str(len(source)).encode()+b'\0'+source).hexdigest()=='40abd76f893b073551a5945c4ad2848ab74a7225'
code=source.decode().split('    w1=t**(n-1)/sum(t**j for j in range(n))')[0]
code=code.replace('    if n<3 or n%2==0: raise ValueError("first-wrap formula requires odd n>=3")','    if n<3: raise ValueError("n>=3")')
code+='    return moment,stats,a,c,d\n'
ns={'__name__':'pinned_recursion'};exec(compile(code,'pinned-original','exec'),ns)
F,q,t,zero,nonneg=(ns[k] for k in ('F','q','t','zero','nonneg')); s=ns['s']
for n in map(int,sys.argv[2:] or ['4','6','8']):
    assert n>=4 and n%2==0
    k=n//2; m=k+1
    moment,stats,a,c,d=ns['run'](n)
    w1=t**(n-1)/sum(t**j for j in range(n))
    def normalized(xs,w):return moment(xs,w)/d**len(w)
    # D-stationary position p=0; b_n u=0 kills the X-stationary branch.
    terms=[-a[2]*normalized((2,),(2,)*(k-1))+c[1]*a[n]*normalized((2,n),(2,)*(k-1))]
    for p in range(1,k):
        w=(2,)*(p-1)+(1,)+(2,)*(k-1-p)
        terms.append(-t*c[1]*normalized((2,),w+(1,))-c[2]*normalized((3,),w))
    K=w1*sum(terms,zero)
    H0=q((-1)**m*math.factorial(m))/(1-t)**m
    C=-sum((t**(-j) for j in range(m)),zero)/(1-t)
    H=H0+C*K
    Z=H if nonneg(H) else -H
    root=float(F.to_sympy(Z).evalf(25))**(1/m)
    lo=math.floor(root*1000);hi=lo+1
    assert nonneg(Z-q(s.Rational(lo,1000)**m)) and Z!=q(s.Rational(lo,1000)**m)
    assert nonneg(q(s.Rational(hi,1000)**m)-Z) and Z!=q(s.Rational(hi,1000)**m)
    print('n',n,'systems, rows, maxdim',stats,'K',F.to_sympy(K).evalf(18),'sorted root bracket',lo,hi,flush=True)
    # Validate actual all-word maximum at first wrap via existing theorem criterion.
    threshold=q(math.factorial(m-1))/t**(m-1)
    assert nonneg(threshold-(-1)**m*K)
    # The stationary-X branch's vanishing is structural (b_n u=0), not a numerical check.
