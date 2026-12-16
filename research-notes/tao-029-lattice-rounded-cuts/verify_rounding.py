"""Exact replay of three first-round cuts and two second-round cuts."""
import itertools, math, json
from fractions import Fraction as Q
from pathlib import Path
from sympy import Poly, Rational as R, symbols
D=json.loads(Path(__file__).with_name('public_compact.json').read_text()); T=[-R(a,100) for a in (60,65,70,72,73)]; ends=[R(-1)]+sorted(T)+[R(1,2)]
x=symbols('x'); P=[Poly(1,x,domain='QQ'),Poly(x,x,domain='QQ')]
for k in range(1,10):P.append((P[k]*Poly((2*k+3)*x,x)-k*P[k-1]).mul_ground(R(1,k+3)))
for rec in D['polys'].values():
 c=list(map(R,rec['c']));assert min(c)>=0
 f=sum((P[k].mul_ground(a) for k,a in enumerate(c)),Poly(0,x,domain='QQ'))
 for a,b in zip(ends,ends[1:]):
  g=f-Poly(sum(w for t,w in zip(T,rec['w']) if (a+b)/2<t),x);assert g.eval(a)<0 and g.eval(b)<0 and g.count_roots(a,b)==0
 n=rec['n'];assert math.ceil(R(n,2)*(n*c[0]-sum(c)))==rec['b']
V=list(itertools.combinations_with_replacement(range(6),2));I={p:i+6 for i,p in enumerate(V)}
def wi(w):return [0]+list(itertools.accumulate(w))
def obj(w,z):
 u,v=wi(w),wi(z);return [0]*6+[u[j]*v[k]+(u[k]*v[j] if j!=k else 0) for j,k in V]
def row(rec,j):
 a=[0]*27;u=wi(rec['w']);b=rec['b']
 if j==-1:a[:6]=u;return a,b
 a[j]=-b
 for k,v in enumerate(u):a[I[tuple(sorted((j,k)))]]+=v
 return a,0
def lattice(a):return math.gcd(*(a[6+i]*(2 if j==k else 1) for i,(j,k) in enumerate(V))) or 1
def prove(a,terms,q):
 assert all(c>=0 for c,_,_ in terms);assert all(sum(c*r[k] for c,r,_ in terms)<=a[k] for k in range(27));assert sum(c*b for c,_,b in terms)==q
 g=lattice(a);return g*math.ceil(q/g)
first={}
for c in D['cuts']:
 a=obj(c['w'],c['z']);terms=[]
 for key,j,m in c['terms']:
  rec=D['polys'][key];assert rec['n']==(43 if j==-1 else 41);r,b=row(rec,j);terms.append((Q(m),r,b))
 first[c['i']]=(a,prove(a,terms,Q(c['q'])))
assert [first[i][1] for i in (61,158,486)]==[633,723,988]
assert prove(obj([0,0,2,1,0],[2,1,0,0,0]),[(Q(3,2),*first[i])for i in (61,158)],Q(2034))==2034
assert prove(obj([2,1,0,0,0],[2,1,0,0,0]),[(Q(3),*first[486])],Q(2964))==2964
print('10 polynomials, 60 exact Sturm intervals, 3 first-round cuts and 2 second-round cuts: 2034, 2964')
