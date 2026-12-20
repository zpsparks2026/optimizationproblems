"""Exact closed-interval and four-point row replay; requires SymPy 1.14.0."""
import base64,zlib,hashlib,json,itertools as it,math
from pathlib import Path
from sympy import Poly,Rational as R,symbols
ROOT=Path(__file__).resolve().parent
raw=zlib.decompress(base64.b64decode((ROOT/'certificates.zlib.b64').read_text()))
assert hashlib.sha256(raw).hexdigest()=='c38c2ebf235a1983bd936d32f903a1a50bf8c68f4fdd045513185a06908035cc'
data=json.loads(raw);cs=data['certificates'];assert len(cs)==417 and not data['failures']
x=symbols('x');P=[Poly(1,x,domain='QQ'),Poly(x,x,domain='QQ')]
for k in range(1,10):P.append((P[k]*Poly((2*k+3)*x,x)-k*P[k-1]).mul_ground(R(1,k+3)))
T=[-R(a,100) for a in (60,65,70,72,73)];E=[R(-1)]+sorted(T)+[R(1,2)]
cache=set();seen=set();checks=0
for r in cs:
 c=r['c'];w=tuple(r['w']);n=r['n'];assert math.gcd(*w)==1 and all(0<=a<=2 for a in w) and n in (41,43) and len(c)==11 and all(isinstance(a,int) and a>=0 for a in c) and (w,n) not in seen
 seen.add((w,n));f=sum((p.mul_ground(R(a,10**9)) for p,a in zip(P,c)),Poly(0,x,domain='QQ'))
 assert math.ceil(R(n*(n*c[0]-sum(c)),2*10**9))==r['b']>0
 assert math.ceil(R(40*(40*c[0]-sum(c)),2*10**9))<=20*sum(w)
 for a,b in zip(E,E[1:]):
  cap=sum(v for v,t in zip(w,T) if (a+b)/2<t);key=(tuple(c),a,b,cap)
  if key not in cache:
   g=f-Poly(cap,x,domain='QQ');assert g.eval(a)<0 and g.eval(b)<0 and g.count_roots(a,b)==0;cache.add(key)
  checks+=1
# Prior restored same-weight floors, not asserted to be exhaustive historical rows.
U43={tuple(int(i==j) for i in range(5)):b for j,b in enumerate((21,17,9,4,1))};U43.update({(0,1,1,1,1):67,(1,0,1,1,1):82,(0,0,1,0,2):27})
U41={tuple(int(i==j) for i in range(5)):b for j,b in enumerate((16,11,3,0,0)) if b};U41.update({(0,0,1,1,1):9,(1,0,1,1,1):61,(1,1,1,1,1):76,(0,0,1,2,0):9,(0,0,1,0,2):9})
old={**{(w,43):b for w,b in U43.items()},**{(w,41):b for w,b in U41.items()}}
edges=list(it.combinations(range(4),2));idx={e:i for i,e in enumerate(edges)};perms=[[idx[tuple(sorted((p[i],p[j])))] for i,j in edges] for p in it.permutations(range(4))]
canon=lambda c:min(tuple(c[i] for i in p) for p in perms)
cats=sorted({canon(c) for c in it.product(range(6),repeat=6) if not any(all(c[idx[e]] for e in it.combinations(t,2)) for t in it.combinations(range(4),3))});assert len(cats)==266
rows=[];labels=[]
for r in cs:
 w=tuple(r['w']);n=r['n'];b=r['b']
 if b<=old.get((w,n),0):continue
 u=[sum(w[:j]) for j in range(6)];m=[]
 for c in cats:
  if n==43:v=[301*sum(u[j] for j in c)-2*b]
  else:
   v=[-b*c.count(j) for j in range(6)]
   for i,k in ((0,5),(1,4),(2,3)):v[c[i]]+=820*u[c[k]];v[c[k]]+=820*u[c[i]]
   assert v==[820*sum(u[c[k]] for i,k in it.permutations(range(6),2) if c[i]==j and set(edges[i]).isdisjoint(edges[k]))-b*c.count(j) for j in range(6)]
  m.append(v)
 for j,col in enumerate(zip(*m)):
  d=math.gcd(*col);assert d>0;rows.append(tuple(a//d for a in col));labels.append([w,n,b,j])
assert len(rows)==len(set(rows))==1391 and math.comb(43,4)==123410 and math.comb(41,2)==820 and 301*820==2*123410
out=dict(categories=cats,labels=labels,primitive_rows=rows);s=json.dumps(out,separators=(',',':')).encode();assert hashlib.sha256(s).hexdigest()=='4dbb6ca7a8f07f7c33dcdb661cc6221248b538816313f85f63731170c0450d64';(ROOT/'rows.json').write_bytes(s)
print({'certificates':len(cs),'closed_intervals':checks,'distinct_sturm_checks':len(cache),'rows':len(rows),'orbits':len(cats)})
