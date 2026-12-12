import subprocess, random, pathlib, time, json, hashlib
from fractions import Fraction as F
root=pathlib.Path(__file__).parent; Q=2**62; R=2**80
rng=random.Random(10427)
def fixture(n,m,scale):
    r=lambda: rng.randrange(-scale,scale)
    a=[[r() for d in range(n+1)] for i in range(m+1)]; c=[[r() for d in range(n+1)] for i in range(m+1)]
    for d in range(0,n+1,2):a[0][d]=0
    c[0]=[Q]+[0]*n
    lin=[r() if d%2 else 0 for d in range(n+1)]
    vs=[[r() for d in range(n+1)] for i in range(m+1) for k in range(i,m+1)]
    return a,c,lin,vs

def text(n,m,s,data):
    a,c,lin,vs=data;return f'{n} {m} {s}\n'+'\n'.join(' '.join(map(str,row)) for row in [*a,*c,lin,*vs])+'\n'
def run(n,m,s,data):
    x=subprocess.run([str(root/'aggregate_driver')],input=text(n,m,s,data),text=True,capture_output=True,check=True)
    lines=x.stdout.splitlines();assert list(map(int,lines[0].split()))==[n,(n+1)*(n+3)//4]
    ans={};
    for line in lines[1:]:
        j,d,v=map(int,line.split());assert (j,d) not in ans;ans[j,d]=v
    return ans

def exact(n,m,data,j,d):
    a,c,lin,vs=data
    base=F(0);idx=0
    for i in range(m+1):
        for k in range(i,m+1):
            base+=F((1+(i!=k))*a[i][j]*a[k][j]*vs[idx][d],Q**3);idx+=1
    if j==0:
        t=-sum((F(a[i][0]*c[i][0]**3*c[i][d],Q**5) for i in range(m+1)),F(0));l=F(lin[d],Q);base+=4*(2*t*l+l*l)
    return base

def bound(n,m):
    J=(n+1)*(n+3)//4
    return F((m+1)**2*(n+1),2*Q)*F(101,100)+F((m+1)**2*J,2*R)+F(J+(n+1)//2,2*Q)
small=0;entries=0;peak=0
for n in [1,3,9,17,31]:
    for m in [0,1,2,4]:
        for trial in range(3):
            scale=2**54 if n<=3 else 2**52
            data=fixture(n,m,scale); got=run(n,m,1,data)
            assert got==run(n,m,min(3,(m+1)*(m+2)//2),data)
            e=sum((abs(F(v,Q)-exact(n,m,data,j,d)) for (j,d),v in got.items()),F(0));assert e<=bound(n,m)
            peak=max(peak,float(e*Q));small+=1;entries+=len(got)
n=1401;m=2;data=fixture(n,m,2**50);t=time.monotonic();got=run(n,m,3,data);elapsed=time.monotonic()-t
assert got==run(n,m,1,data)
for cut in [1,3,17,41]:
    a,c,l,v=data;small_data=([r[:cut+1] for r in a],[r[:cut+1] for r in c],l[:cut+1],[r[:cut+1] for r in v]); out=run(cut,m,2,small_data)
    assert out=={(j,d):v for (j,d),v in got.items() if j+d<=cut}
chosen=rng.sample(list(got),256);chosen+= [(0,d) for d in range(1,n+1,2)]
for j,d in chosen:
    # Per-cell error <= ordered-pair w rounding times max |V_d|, product rounding, final rounding and optional correction.
    e=abs(F(got[j,d],Q)-exact(n,m,data,j,d));assert e<=F((m+1)**2,2*Q)*F(101,100)+F((m+1)**2,2*R)+F(1+(j==0),2*Q)
# Pass full dense synthetic aggregate to actual composition CLI; still no production claim.
mattext=f'{n} {len(got)}\n'+''.join(f'{j} {d} {v}\n' for (j,d),v in got.items())
x=subprocess.run([str(root/'compose')],input=mattext,text=True,capture_output=True,check=True)
assert 'head_lower_Q' in x.stdout
bad=['2 0 1\n','1 0 2\n'];n=3;m=1
for which in ['A0','C0','lin','V','min','missing','trailing']:
    a,c,l,v=fixture(n,m,2**50)
    if which=='A0':a[0][0]=1
    if which=='C0':c[0][0]=Q-1
    if which=='lin':l[0]=1
    if which=='V':v[0]=[Q,Q,0,0]
    if which=='min':a[1][1]=-2**63
    txt=text(n,m,1,(a,c,l,v))
    if which=='missing':txt='\n'.join(txt.splitlines()[:-1])+'\n'
    if which=='trailing':txt+='extra\n'
    bad.append(txt)
n=1401;m=2;a,c,l,v=fixture(n,m,2**50)
for i in range(1,3):a[i]=[2*Q-1]*(n+1)
bad.append(text(n,m,1,(a,c,l,v)))
for txt in bad:
    x=subprocess.run([str(root/'aggregate_driver')],input=txt,text=True,capture_output=True);assert x.returncode==2 and x.stderr.startswith('REJECT'),x.stderr
print(json.dumps(dict(small_exact_cases=small,small_exact_entries=entries,shard_invariance_cases=small+1,full_shape_entries=len(got),full_shape_pairs=6,full_shape_seconds=elapsed,full_shape_prefix_controls=4,full_shape_fraction_controls=len(chosen),invalid_cli_controls=len(bad),composition_pipeline='synthetic PASS',max_small_error_Q=peak,aggregate_sha256=hashlib.sha256((root/'aggregate.hpp').read_bytes()).hexdigest()),indent=2))
