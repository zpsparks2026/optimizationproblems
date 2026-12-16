"""Exact integer replay: scope is only the 916+50 category-row relaxation."""
import gzip,json,itertools as it,math
from pathlib import Path
P=Path(__file__).parent
A0=json.loads(gzip.decompress((P/'compact_input.json.gz').read_bytes()))
W=json.loads(gzip.decompress((P/'witnesses.json.gz').read_bytes()))
E=list(it.combinations(range(4),2));I={e:i for i,e in enumerate(E)};perm=[[I[tuple(sorted((p[i],p[j])))] for i,j in E] for p in it.permutations(range(4))]
tri=[[I[e] for e in it.combinations(t,2)] for t in it.combinations(range(4),3)]
C=sorted({min(tuple(c[i] for i in p) for p in perm) for c in it.product(range(6),repeat=6) if all(not all(c[i] for i in t) for t in tri)});assert len(C)==266
M=math.comb(43,4);K=math.comb(43,2);pairs=((0,5),(1,4),(2,3));oriented=pairs+tuple((q,p) for p,q in pairs)
def u(w):return [0]+list(it.accumulate(w))
def val(l,c):
 t,*v=l
 if t=='global':w,b=v;return K*sum(u(w)[x] for x in c)-6*b
 if t=='oldglobal':i,b=v;return K*sum(x>i for x in c)-6*b
 if t=='condition':j,w,b=v
 elif t=='oldcondition':j,i,b=v;w=[int(i==k) for k in range(5)]
 else:raise ValueError(t)
 h=u(w);return 6*M*sum(h[c[q]] for p,q in oriented if c[p]==j)-b*K*c.count(j)
def mixed(c,z):
 w,v,b=z;w=u(w);v=u(v);return 6*(M*sum(w[c[p]]*v[c[q]] for p,q in oriented)-b)
def prim(row):
 g=max(1,math.gcd(*row));return tuple(t//g for t in row)
A=sorted(set([prim([val(l,c) for c in C]) for l in A0['labels']]+[prim([mixed(c,z) for c in C]) for z in A0['cuts']]));assert len(A)==916
B=[[] for _ in range(50)]
for c in C:
 for h in range(1,6):
  edges={e for e,k in zip(E,c) if k>=h};d=[sum(i in e for e in edges) for i in range(4)];e=len(edges);w=sum(math.comb(t,2) for t in d);s=sum(math.comb(t,3) for t in d);q=sum(all(tuple(sorted(x)) in edges for x in zip(p,p[1:]+p[:1])) for p in it.permutations(range(4)))//8
  for j,k in enumerate(range(2,11)):B[10*(h-1)+j].append(40*(6*s-8*(k-1)*q)+k*(k-1)*w)
  B[10*(h-1)+9].append(36*e-287*w+19680*(s-q))
B=list(map(prim,B));drop={8,18,28,38,48};checks=0
for i in drop:
 for j in range(len(C)):
  assert 3*B[i][j]>=B[i-2][j];checks+=1
assert {i for i,_,_ in W['witnesses']}==set(range(50))-drop and len(W['witnesses'])==45
def wellformed(den,w):return den>0 and len({j for j,_ in w})==len(w) and all(0<=j<len(C) and n>0 for j,n in w) and sum(n for _,n in w)==den
for i,den,w in W['witnesses']:
 assert wellformed(den,w);dot=lambda row:sum(row[j]*n for j,n in w)
 assert dot(B[i])<0;checks+=1
 for row in A+B[:i]+B[i+1:]:assert dot(row)>=0;checks+=1
f=W['feasible'];den,w=f['denominator'],f['support'];assert wellformed(den,w);sl=[sum(row[j]*n for j,n in w) for row in A+B];assert min(sl)==f['min_numerator']==116794;checks+=len(sl)
assert not wellformed(1,[])
print(json.dumps({'categories':len(C),'base_rows':len(A),'irredundant':45,'redundant':5,'exact_checks':checks,'joint_feasible_min_numerator':min(sl),'denominator':den,'scope':'abstract category simplex only; not physical code or complete SDP'},indent=2))
