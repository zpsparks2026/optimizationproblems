import ast, subprocess, random, fractions, hashlib, json, pathlib, time
from fractions import Fraction as F
root=pathlib.Path(__file__).parent
Q=1<<62; D=10**18
s=(root/'compose.cpp').read_text(); pnums=list(ast.literal_eval('['+s.split('const W pnum[]={',1)[1].split('};',1)[0]+']'))
assert len(pnums)==81 and sum(map(abs,pnums))==999998991214846427
p={2*k+1:F(v,D) for k,v in enumerate(pnums)}
def run(n,mat):
    data=f'{n} {len(mat)}\n'+''.join(f'{j} {d} {v}\n' for (j,d),v in mat.items())
    x=subprocess.run([str(root/'compose')],input=data,text=True,capture_output=True,check=True)
    out={i.split()[0]:list(map(int,i.split()[1:])) for i in x.stdout.splitlines()}
    return out

def exact(n,mat):
    # Independent power expansion over Fraction, not Horner.
    prev={0:F(1)}; c=[F(0)]*(n+1)
    for j in range(n+1):
        for (i,d),v in mat.items():
            if i!=j:continue
            for k,w in prev.items():
                if k+d<=n:c[k+d]+=F(v*(-1)**d,Q)*w
        nxt={}
        for k,w in prev.items():
            for t,v in p.items():
                if t+k<=n:nxt[t+k]=nxt.get(t+k,F(0))+w*v
        prev=nxt
    return c

def compare(n,mat):
    r=run(n,mat); c=exact(n,mat); got=r['coefficients']; err=r['error_Q'][0]
    dev=sum(abs(v/Q-c[i]) for i,v in zip(range(1,n+1,2),map(F,got)))
    assert dev<=F(err,Q)
    obj=c[1]-sum(map(abs,c[3::2])); assert F(r['head_lower_Q'][0],Q)<=obj
    return float(dev*Q)
rng=random.Random(10426); maxerr=0; count=0
for n in [1,3,5,9,17,31,41]:
    for z in range(8):
        m={(j,d):rng.randrange(-(1<<48),(1<<48)) for j in range(n+1) for d in range(n-j+1) if (j+d)%2 and rng.random()<.5}
        maxerr=max(maxerr,compare(n,m));count+=1
# At production N, dense synthetic matrix and exact prefix checks using smaller cutoffs.
n=1401; m={(j,d):rng.randrange(-(1<<41),(1<<41)) for j in range(n+1) for d in range(n-j+1) if (j+d)%2}
t=time.monotonic(); out=run(n,m); elapsed=time.monotonic()-t
for cutoff in [1,3,17,41]:
    low={(j,d):v for (j,d),v in m.items() if j+d<=cutoff}; small=run(cutoff,low)
    assert out['coefficients'][:(cutoff+1)//2]==small['coefficients']; compare(cutoff,low)
# Full-degree exact comparisons without enormous Fraction polynomials: j=0, j=1.
for z in range(2):
    sparse={(j,d):rng.randrange(-(1<<42),(1<<42)) for j in range(z+1) for d in range(n-j+1) if (j+d)%2}
    r=run(n,sparse); c=[F(0)]*(n+1)
    for (j,d),v in sparse.items():
        if j==0:c[d]-=F(v,Q)
        else:
            for k,w in p.items():
                if k+d<=n:c[k+d]+=F(v,Q)*w
    assert sum(abs(F(v,Q)-c[i]) for i,v in zip(range(1,n+1,2),r['coefficients']))<=F(r['error_Q'][0],Q)
# Guards including overflow-edge input and parity.
bad=['1402 0\n','2 0\n','1 2\n0 1 1\n0 1 1\n','1 1\n0 0 1\n','1 1\n-1 0 1\n','1 1\n1 1 1\n','1 1\n0 1 -9223372036854775808\n','1 2\n0 1 4611686018427387904\n1 0 4611686018427387904\n','1 0\nextra\n','1 1\n0 1\n','1 3\n']
for data in bad:
    x=subprocess.run([str(root/'compose')],input=data,text=True,capture_output=True);assert x.returncode==2 and x.stderr.startswith('REJECT'),(data,x)
# Exact actual polynomial cross-check against the separately published candidate.
ep=json.loads((root/'candidate161.json').read_text()); assert ep['denominator']==D and pnums==ep['odd_numerators']
print(json.dumps(dict(small_fraction_cases=count,dense_production_entries=len(m),dense_seconds=elapsed,production_prefix_controls=4,production_sparse_exact_cases=2,invalid_controls=len(bad),max_small_l1_error_Q=maxerr,production_rounds=out['rounds'][0],production_error_Q=out['error_Q'][0],production_error_normalized=out['error_Q'][0]/Q,production_error_gamma=out['error_Q'][0]/Q*1.571,production_peak=out['peak'][0],production_matrix_mass=out['matrix_mass'][0],candidate_mass=sum(map(abs,pnums)),source_sha256=hashlib.sha256((root/'compose.cpp').read_bytes()).hexdigest()),indent=2))
