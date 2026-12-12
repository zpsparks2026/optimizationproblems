"""N41 resumable scalar-profile evaluator, using exact same analytic profile as lowhead41.py.
No production grid or pair computation. Atomic scalar array and degree-j checkpoints.
"""
from lowhead41 import *
from pathlib import Path
import hashlib,os,sys
ROOT=Path('.')
ARRAY=ROOT/'scalar41_arrays.npz'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put_json(path,obj):
 tmp=Path(str(path)+'.tmp');tmp.write_text(json.dumps(obj,indent=2)+'\n');os.replace(tmp,path)
def pack(ar):return (np.stack([a.l for a in ar]),np.stack([a.h for a in ar]))
def arr_run():
 assert not ARRAY.exists();start=time.monotonic();guards=extra_guards();q,p,d=arrays()
 ql,qh=pack(q);pl,ph=pack(p);dl,dh=pack(d)
 tmp=Path(str(ARRAY)+'.tmp.npz');np.savez(tmp,ql=ql,qh=qh,pl=pl,ph=ph,dl=dl,dh=dh);os.replace(tmp,ARRAY)
 out={'sha256':sha(ARRAY),'source_sha256':{f:sha(f) for f in ['c1_certificate.py','lowhead41.py','lowhead41_resume.py']},'guards':guards,'seconds':time.monotonic()-start,'shape':[list(a.shape) for a in [ql,pl,dl]]}
 put_json('scalar41_arrays.json',out);print(json.dumps(out),flush=True)
def load():
 meta=json.loads(Path('scalar41_arrays.json').read_text());assert sha(ARRAY)==meta['sha256'];assert all(sha(k)==v for k,v in meta['source_sha256'].items())
 a=np.load(ARRAY,allow_pickle=False);return [I(a[k+'l'],a[k+'h']) for k in ['q','p','d']]
def allparts():
 parts={s:[] for s in range(N+1)}
 for b in combinations_with_replacement(range(N+1),4):
  s=sum(b)
  if s>N:continue
  mult=24//math.prod(math.factorial(x) for x in Counter(b).values());parts[s].append((b,mult))
 assert all(sum(m for b,m in parts[s])==math.comb(s+3,3) for s in parts)
 return parts
def cell(j,bs,q,p,d):
 wt=np.full(M+1,2.);wt[0]=1;W=I(wt);out=[];mw=0.
 for lo in range(0,len(bs),64):
  b=np.array([x[0] for x in bs[lo:lo+64]],dtype=np.int64);mult=np.array([x[1] for x in bs[lo:lo+64]],dtype=np.int64)
  v=q[j];odd=np.sum(b%2,axis=1)+(j-1)%2 if j else np.sum(b%2,axis=1)-1
  if j:
   for k in range(4):v=v*p[b[:,k]]
   den=I(np.ones(len(b)))
  else:
   k=np.argmax(b>0,axis=1);assert np.all(b[np.arange(len(b)),k]>0)
   den=I(b[np.arange(len(b)),k]).sqrt()
   for t in range(4):
    pv=p[b[:,t]];dv=d[np.maximum(b[:,t]-1,0)];use=(k==t)[:,None]
    v=v*I(np.where(use,dv.l,pv.l),np.where(use,dv.h,pv.h))
  assert np.all(odd%2==0)
  a=(isumhigh(W*v)*I(np.where(odd%4, -1,1))+eps(F(2,10**13)))/den
  mw=max(mw,float(np.max(U(a.h-a.l))));out.append(a.sq()*I(mult))
 return isumhigh(I(np.concatenate([a.l for a in out]),np.concatenate([a.h for a in out]))),mw

def shard(jlo,jhi):
 q,p,d=load();parts=allparts();start=time.monotonic();arrhash=sha(ARRAY)
 for j in range(jlo,jhi):
  path=Path(f'j41_{j:02d}.json')
  if path.exists():
   a=json.loads(path.read_text());assert a['arrays_sha256']==arrhash and a['j']==j;print('existing',j,flush=True);continue
  mat=[];mw=0.;npf=0
  for s in range(N-j+1):
   if (j+s)%2==0:continue
   v,w=cell(j,parts[s],q,p,d);mw=max(mw,w);npf+=len(parts[s]);mat.append([s,*v.bounds()])
  put_json(path,{'j':j,'arrays_sha256':arrhash,'cells':mat,'profiles':npf,'max_width':mw});print('DONE',j,npf,time.monotonic()-start,flush=True)

def assemble():
 parts=allparts();mat={};npf=0;mw=0.;hashes=[];arrhash=sha(ARRAY)
 for j in range(N+1):
  p=Path(f'j41_{j:02d}.json');data=json.loads(p.read_text());hashes.append(sha(p));assert data['j']==j and data['arrays_sha256']==arrhash
  assert [s for s,*v in data['cells']]==[s for s in range(N-j+1) if (j+s)%2]
  assert data['profiles']==sum(len(parts[s]) for s,*_ in data['cells']);npf+=data['profiles'];mw=max(mw,data['max_width'])
  for s,l,h in data['cells']:assert 0<=h and l<=h;mat[j,s]=I(max(l,0),h)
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
 S=isumhigh(I(np.array([c.ab() for c in C[1:]])));head=C[0]-I(S.h)
 prior=json.loads(Path('lowhead_result.json').read_text())['coefficient_intervals'];overlap=0
 for n,c in zip(range(1,N+1,2),C):
  if str(n) in prior:
   l,h=prior[str(n)];assert c.l<=h and c.h>=l;overlap+=1
 out={'scope':'actual independent direct scalar-profile intervals, IEEE arithmetic assumptions; no production pair replay or native receipt','N':N,'matrix_cells':len(mat),'direct_profiles':npf,'max_raw_profile_interval_width':mw,'coefficient_intervals':{str(n):c.bounds() for n,c in zip(range(1,N+1,2),C)},'sum_abs_n3_to_N_upper':float(S.h),'partial_head_lower':float(head.l),'overlap_with_N17':overlap,'array_sha256':arrhash,'shard_sha256':hashes}
 put_json('lowhead41_result.json',out);print(json.dumps(out,indent=2))

if __name__=='__main__':
 if sys.argv[1]=='arrays':arr_run()
 elif sys.argv[1]=='shard':shard(*map(int,sys.argv[2:]))
 elif sys.argv[1]=='assemble':assemble()
 else:raise ValueError('command')
