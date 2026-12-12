"""Replay two exact rounds directly from Lu Theorem 1.1; no mpmath needed."""
from verify import *
DIRECT=[('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.22966587'),('2.22966587',('1.00393375403281622268','1.00153879997260963234','1.0069755722077739653','1.00541290764700346542'),'2.22966650')]
assert F(DIRECT[0][0])<F('2.229206468135675727981404')
assert DIRECT[0][2]==DIRECT[1][0]
out=[]
for z,params,target in DIRECT:
 assert F(target)>F(z)
 tests,X,Y=pricecheck(z,params);assert all(tests)
 M,peak=evaluate(X,Y,False);assert min(x for row in M for x in row)>0
 T1,p1=evaluate(X*tilt**(-718),Y*tilt**9,True);T2,p2=evaluate(X*tilt**6,Y*tilt**(-137),True)
 assert cmp(M,target)==1 and cmp(T1,target)==-1 and cmp(T2,target)==-1
 out.append(dict(seed=z,params=params,target=target,price_tests=tests,spectral_tests=[1,-1,-1],main_lower=[[str(x) for x in row] for row in M],tails_upper=[[[str(x) for x in row] for row in T] for T in (T1,T2)],peak=max(peak,p1,p2)))
 print('PASS',z,'->',target,flush=True)
json.dump(out,open('direct_exact.json','w'),indent=2)
