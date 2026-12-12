"""Independent direct low-degree coefficient enclosures. No pair computation.
Uses Stein to eliminate q0 erf and independent scalar Fourier mode products.
Assumptions and interval arithmetic as c1_certificate.py. Assertions enabled.
"""
from c1_certificate import *
from collections import Counter
from itertools import combinations_with_replacement
N=41
Pnums=[905584516072086912, -94307569650161744, -111168179293, 13405989785, -2401055888, 33012549106092, -38422310862276, 1991584087118, 4711195676549, -6083461719725, -1575636525505, 3402657556713, 779846481598, -2177471765919, -994401848068, 1273549886305, 1312720007133, -264260586618, -1157324181337, -564475665957, 490394659680]
QS=2**54;BL=16

def isumhigh(v):
 l=np.floor(v.l*QS);h=np.ceil(v.h*QS);n=v.l.shape[-1];pad=(-n)%BL
 assert np.all(np.isfinite(l)) and np.all(np.isfinite(h))
 assert max(float(np.max(abs(l))),float(np.max(abs(h))))<(2**63-1)//BL
 shape=l.shape[:-1];out=[]
 for a in (l,h):
  a=a.astype(np.int64).reshape(-1,n)
  if pad:a=np.pad(a,((0,0),(0,pad)))
  a=a.reshape(len(a),-1,BL).sum(axis=-1,dtype=np.int64)
  # Python arbitrary integer combine; conversion padded, power-of-two division exact.
  out.append(np.array([float(sum(map(int,row))) for row in a]).reshape(shape)/QS)
 return I(D(out[0]),U(out[1]))

def psi(x,n):
 v=[I(np.ones_like(x.l))]
 if n:v.append(x)
 for j in range(1,n):v.append((x*v[-1]-I(j).sqrt()*v[-2])/I(j+1).sqrt())
 return v

def extra_guards():
 analytic_guards();assert N==41
 # Complex Mehler t=3/4. q_j strip L1 <= 2*316*3000*8, h <=1024.
 assert exp_bounds(8)[1]<3000 and F(4,3)**20<316 and F(4,3)**41<512**2 and F(7,2)*piU<16 and 2*316*3000*8<2**24
 qtail=F(2*2**24,T)/exp_bounds(F(3*(M+1),64))[0]/(1-1/exp_bounds(F(3,64))[0]);assert qtail<F(2,10**14)
 e=F(8,3);central=1264/e**274/(1-1/e);assert central<F(1,10**110)
 # Off-period Hermite weighted expectation by Cauchy-Schwarz, L2 norm <=5.
 off=F(210)/e**40;assert off<F(1,10**13)
 # Spatial L1 strip bound <=512*2*4*5=20480, alias <4*20480 exp(-49).
 assert exp_bounds(F(1,32))[1]<2
 palias=F(4*20480)/exp_bounds(49)[0];ptail=F(5120*7,64)/e**73
 assert palias+ptail<F(1,10**16)
 assert 5*qtail+off+5*(2*M+1)*central<F(2,10**13)
 return {k:float(v) for k,v in locals().items() if isinstance(v,F)}

def eps(f):
 e=rat(f).h;return I(-e,e)

def arrays():
 x=np.arange(2049)/128;B,Bd=fun(x,BF,ELL,F(3,4));phi=expneg(-I(x).sq()/2)/(2*pi).sqrt()
 w=np.full(2049,2.);w[0]=1;phi=phi*I(w)
 px=[phi*v for v in psi(I(x),N)];dx=[p*Bd for p in px[:-1]]
 s=np.arange(-K//2,K//2)/128;L,Ld=fun(s,AF,F(1),F(2));g=(2/pi).sqrt()*expneg(-L.sq()/2)
 qx=[g*Ld]+[g*v/I(j).sqrt() for j,v in enumerate(psi(-L,N-1),1)]
 singrid,cosgrid=trig(2*pi*I(np.arange(-K//2,K//2))/K)
 rindex=np.arange(-K//2,K//2,dtype=np.int64)
 QA=[[] for _ in qx];PA=[[] for _ in px];DA=[[] for _ in dx]
 for lo in range(0,M+1,16):
  m=np.arange(lo,min(lo+16,M+1),dtype=np.int64)[:,None];idx=(m*rindex+K//2)%K
  cg,sg=cosgrid[idx],-singrid[idx];sp,cp=trig(2*pi*I(m)/T*B)
  for j,v in enumerate(qx):QA[j].append(isumhigh((sg if j>0 and j%2==0 else cg)*v)/K)
  for l,v in enumerate(px):PA[l].append(isumhigh((sp if l%2 else cp)*v)/128)
  for l,v in enumerate(dx):DA[l].append(isumhigh((sp if l%2 else cp)*v)/128)
  if lo%256==0:print('BATCH',lo,flush=True)
 def join(rows,e):return [I(np.concatenate([a.l for a in ar]),np.concatenate([a.h for a in ar]))+eps(e) for ar in rows]
 q=join(QA,F(2,10**14));p=join(PA,F(1,10**16));d=join(DA,F(1,10**16))
 for j in range(2,N+1,2):assert q[j].l[0]<=0<=q[j].h[0];q[j].l[0]=q[j].h[0]=0
 for l in range(N+1):
  exact=int(l==0);assert p[l].l[0]<=exact<=p[l].h[0];p[l].l[0]=p[l].h[0]=exact
 for l in range(1,N,2):assert d[l].l[0]<=0<=d[l].h[0];d[l].l[0]=d[l].h[0]=0
 # We don't force anything else. Exact Fourier parity follows analytically.
 return q,p,d

def compute(q,p,d):
 wt=np.full(M+1,2.);wt[0]=1;W=I(wt);mat={};nprof=0;max_width=0.;coeffs=[]
 parts={s:[] for s in range(N+1)}
 for b in combinations_with_replacement(range(N+1),4):
  s=sum(b)
  if s>N:continue
  mult=24//math.prod(math.factorial(x) for x in Counter(b).values());parts[s].append((b,mult))
 assert all(sum(m for b,m in parts[s])==math.comb(s+3,3) for s in parts)
 for j in range(N+1):
  for s in range(N-j+1):
   if (j+s)%2==0:continue
   total=I(0)
   for b,m in parts[s]:
    v=q[j];odd=(j-1)%2 if j else 0
    if j:
     for l in b:v=v*p[l];odd+=l%2
     den=I(1)
    else:
     k=next(i for i,l in enumerate(b) if l);den=I(b[k]).sqrt()
     for i,l in enumerate(b):
      if i==k:v=v*d[l-1];odd+=(l-1)%2
      else:v=v*p[l];odd+=l%2
    assert odd%2==0
    a=(isumhigh(W*v)*(-1 if odd%4 else 1)+eps(F(2,10**13)))/den
    max_width=max(max_width,float(U(a.h-a.l)));total=total+m*a.sq();nprof+=1
    if j+s==1:coeffs.append({'j':j,'beta':b,'interval':a.bounds()})
   mat[j,s]=total
 # exact rational truncated powers of P, no coefficient-rounding assumption.
 P=[F(0)]*(N+1)
 for k,n in enumerate(Pnums):P[2*k+1]=F(n,10**18)
 powers=[[F(1)]+[F(0)]*N]
 for j in range(1,N+1):powers.append([sum(powers[-1][k]*P[n-k] for k in range(n+1)) for n in range(N+1)])
 C=[]
 for n in range(1,N+1,2):
  v=I(0)
  for (j,s),m in mat.items():
   if j+s<=n and powers[j][n-s]:v=v+rat(powers[j][n-s]*((-1)**s))*m
  C.append(pi/2*v)
 head=C[0]
 for c in C[1:]:head=head-I(c.ab())
 out={'scope':'actual independent low-degree scalar-profile computation; IEEE interval arithmetic premises; no production pairs, record or native receipt','N':N,'matrix_cells':len(mat),'direct_profiles':nprof,'max_raw_profile_interval_width':max_width,'leading_raw_profiles':coeffs,'coefficient_intervals':{str(n):c.bounds() for n,c in zip(range(1,N+1,2),C)},'head_interval_enclosure_lower_expression':head.bounds(),'sum_abs_n3_to_N_upper':float(U(C[0].h-head.l)), 'sum_abs_n3_to_N_upper_direct':float(isumhigh(I(np.array([c.ab() for c in C[1:]]))).h)}
 return out

if __name__=='__main__':
 start=time.monotonic();guard=extra_guards();print('GUARDS',json.dumps(guard),flush=True)
 q,p,d=arrays();print('arrays done',time.monotonic()-start,flush=True)
 out=compute(q,p,d);out['guards']=guard;out['seconds']=time.monotonic()-start
 print(json.dumps(out,indent=2));open('lowhead41_result.json','w').write(json.dumps(out,indent=2)+'\n')
