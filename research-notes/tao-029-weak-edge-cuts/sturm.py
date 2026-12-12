import sympy as s,json
from pathlib import Path
j=json.loads(Path(__file__).with_name('coefficients.json').read_text())
t=s.Symbol('t'); D=s.Rational
G=[s.diff(s.legendre(k+1,t),t)/D((k+1)*(k+2),2) for k in range(13)]
th=[D(-4312,5000),D(-87,100),D(-99,100)]
cuts=sorted([D(-1),*th,D(1,2)]); counts=0
for row in j['rows']:
 c=[D(x,j['den']) for x in row]
 a=c[0]-G[2]-sum(w*G[k] for k,w in zip(j['degrees'],c[1:-3]))
 for l,r in zip(cuts,cuts[1:]):
  b=s.Poly(a-D(5,8)*sum(w for v,w in zip(th,c[-3:]) if (l+r)/2<=v),t)
  assert b.eval(l)>0 and b.eval(r)>0 and b.count_roots(l,r)==0
  counts+=1
 for v in cuts:
  assert a.subs(t,v)>D(5,8)*sum(w for u,w in zip(th,c[-3:]) if v<=u)
assert counts==144
print(counts,'exact Sturm intervals;',len(j['rows'])*5,'jump checks')
