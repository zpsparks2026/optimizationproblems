import json
import sympy as s
from pathlib import Path
D=10**8; R=s.Rational; t=s.symbols('t');data=json.loads((Path(__file__).parent/'certificates.json').read_text());ths=list(map(R,data['thresholds']));edges=[R(-1),*sorted(ths),R(1,2)]; P={k:s.Poly(s.diff(s.legendre(k+1,t),t)/R((k+1)*(k+2),2),t) for k in [1,2,3,4,5,9,10]};cnt=0
for z in data['cuts']:
 p=s.Poly(R(z['c0'],D),t)-P[2]-sum((R(c,D)*P[int(k)] for k,c in z['ck'].items()),s.Poly(0,t))
 for a,b in zip(edges,edges[1:]):
  q=p-s.Poly(R(5,8)*sum(R(w,D) for w,th in zip(z['weights'],ths) if (a+b)/2<=th),t)
  assert q.eval(a)>0 and q.eval(b)>0 and q.count_roots(a,b)==0
  cnt+=1
print('Independent normalized Legendre-derivative Sturm certificates:',cnt,'intervals; zero real roots and positive endpoints.')
