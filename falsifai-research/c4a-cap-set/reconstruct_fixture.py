import json, hashlib, itertools, collections
C=json.load(open('c3.json'));R=C['gadgets']['A']['rows'];n=C['n'];E=C['te'];b=lambda r,i:(r>>i)&1
s=lambda r:b(r,0);t=lambda r:1-b(r,1);m=lambda r:sum(b(r,i) for i in (2,3,5,6,7));w=lambda r:2-b(r,4)
live=set()
for a in itertools.combinations_with_replacement(R,3):
 if len(set(a))==1:continue
 counts=[sum(b(r,i) for r in a) for i in range(8)]
 assert 2 in counts
 if 2 in counts[2:]:continue
 u,v=counts[0],3-counts[1]
 if u==v and u in (1,2):live.update(a)
# Head-type ordering comes from the pinned published data's type layout.
ty=lambda r:(s(r),t(r),m(r),1-b(r,4),1-b(r,4))
types=sorted(set(map(ty,live))); heads=[a+b for a in types for b in types if a[1]==b[0]]
assert len(heads)==18
h={x:i for i,x in enumerate(heads)}
# A direct score-state DP, keeping a blocking flag rather than subtracting live paths.
def suffix(start,emb):
 d={(start,0,0,False):1}
 for j in range(2,n):
  trans=[collections.Counter(),collections.Counter()]
  for r in R:
   if j==E and b(r,5)!=emb:continue
   trans[s(r)][t(r),m(r)-(emb if j==E else 0),2-s(r)-t(r),r not in live]+=w(r)
  q=collections.defaultdict(int)
  for (p,k,g,block),v in d.items():
   for (dest,inc,score,blocked),mult in trans[p].items():q[dest,k+inc,g+score,block or blocked]+=v*mult
  d=q
 return [[(k,g,block,v) for (p,k,g,block),v in d.items() if p==end] for end in (0,1)]
D={(i,j):suffix(i,j) for i in (0,1) for j in (0,1)}
a=[[[0]*(5*n) for _ in range(2)] for _ in range(2)]
for r,v in itertools.product(R,repeat=2):
 if t(r)!=s(v):continue
 head_block=r not in live or v not in live
 idx=h[ty(r)+ty(v)] if not head_block else None
 out=1-b(r,4);k0=m(r)+m(v)
 for emb in (0,1):
  for k,g,block,val in D[t(v),emb][s(r)]:
   if head_block or block or C['lower'][idx]<=g<=C['upper'][idx]:a[out][emb][k+k0]+=val*w(v)
coeff=[[[str(v) for v in row] for row in mat] for mat in a]
raw=json.dumps(coeff,separators=(',',':')).encode();digest=hashlib.sha1(raw).hexdigest()
print('coefficient array length',len(raw),'sha1',digest,'sha256',hashlib.sha256(raw).hexdigest())
assert digest=='fc0481459fad6aaf4a2a0cfe46d0190a666316ec' # independently fetched committed array digest
json.dump({'result':{'coefficients':coeff}},open('INDEPENDENT_COUNT_RESULTS.json','w'))
