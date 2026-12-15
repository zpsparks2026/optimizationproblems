from itertools import combinations,permutations,product
R=sorted(tuple(s if k==i else t if k==j else 0 for k in range(5)) for i,j in combinations(range(5),2) for s,t in product([-1,1],repeat=2))
A=[r for r in R if r[0]!=1]; seen=set(); orbits=[]
def dot(u,v):return sum(a*b for a,b in zip(u,v))
for P in combinations(A,2):
 if P in seen: continue
 orb={tuple(sorted(tuple([v[0]]+[v[p[i]]*s[i] for i in range(4)]) for v in P)) for p in permutations(range(1,5)) for s in product([-1,1],repeat=4)}
 assert not (orb & seen) and P in orb
 seen |= orb;orbits.append((P,len(orb)))
assert len(seen)==496 and len(orbits)==10
def rank(rows):
 rows=[list(r) for r in rows]; k=0
 for j in range(5):
  i=next((i for i in range(k,len(rows)) if rows[i][j]),None)
  if i is None:continue
  rows[i],rows[k]=rows[k],rows[i]
  for i in range(k+1,len(rows)):
   a,b=rows[k][j],rows[i][j]
   rows[i]=[a*x-b*y for x,y in zip(rows[i],rows[k])]
  k+=1
 return k
for P,mult in orbits:
 rows=[r for r in A if r not in P]
 # Enumerate doubled grid points, then require full active-row rank.
 V=[v for v in product(range(-2,3),repeat=5) if dot(v,v)>=8 and all(dot(r,v)<=2 for r in rows) and not any(v==tuple(2*x for x in r) for r in R) and not (dot(v,v)==8 and v[0]==2)]
 V=[v for v in V if rank([r for r in rows+[(1,0,0,0,0)] if dot(r,v)==2])==5]
 V=[v for v in V if not (dot(v,v)==8 and any(dot(w,w)>8 and dot(w,v)>=8 for w in V))]
 leaf=sum(r[0]==0 for r in P)
 expected=sorted(tuple([2]+[2*x for x in r[1:]]) for r in P if r[0]==0)
 assert sorted(V)==expected and len(V)==leaf
 print(P,mult,V, [dot(v,v) for v in V], 'strict_cap_total',2*leaf,'upper',38+2*leaf)
