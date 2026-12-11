import sympy as s
import itertools,json,hashlib
from functools import reduce
from math import gcd
a,b,c,d=s.symbols('a b c d'); v=(a,b,c,d)
z0=-(4*a+3*b+2*c+d)
z=[z0,z0+5*a,z0+5*(a+b),z0+5*(a+b+c),z0+5*(a+b+c+d)]
q2,q3,q4=[sum(t**j for t in z) for j in (2,3,4)]
A=500*q4-39*q2*q2
ps=[('lower',30*q4-7*q2*q2),('upper',13*q2*q2-20*q4),('skew',9*q2**3-20*q3*q3),('joint_sign',A),('joint_square',A*A-425**2*q2*q3*q3)]
rows=[]
for name,expr in ps:
 P=s.Poly(expr,*v);terms=[(''.join(map(str,m)),str(k)) for m,k in P.terms()];rows.append((name,terms))
 cs=list(map(int,P.coeffs()));assert min(cs)>0; print(name,len(cs),min(cs),max(cs),reduce(gcd,cs))
raw=json.dumps(rows,separators=(',',':')).encode()
print('coefficient_sha256',hashlib.sha256(raw).hexdigest())
monomials=list(itertools.combinations_with_replacement(range(4),2)); V=[]
for pair in itertools.combinations(range(5),2):
 x=[3 if i in pair else -2 for i in range(5)]; V.append([x[i]*x[j] for i,j in monomials])
D=s.Matrix(V).det(); assert D==-91552734375
print('quadratic_evaluation_determinant',D)
