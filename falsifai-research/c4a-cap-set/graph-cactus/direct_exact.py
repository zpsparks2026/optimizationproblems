"""Two exact cactus-chain rounds from Lu's Theorem 1.1; stdlib only."""
import cactus31_exact as c
import verify as v
from fractions import Fraction as F
import json
ROUNDS=[
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.229673076'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.229673737'),
]
def main():
 assert F(ROUNDS[0][0])<F('2.229206468135675727981404')
 assert ROUNDS[0][2]==ROUNDS[1][0]
 out=[];t=v.tilt;controls=0
 for seed,params,target in ROUNDS:
  assert F(target)>F(seed)
  tests,X,Y=v.pricecheck(seed,params);assert all(tests)
  for i in range(4):
   p=list(map(F,params));p[i]*=F(1001,1000)
   assert not all(v.pricecheck(seed,p)[0]);controls+=1
  cases=[]
  for name,x,y,up,sgn in [('main',X,Y,False,1),('tail1',X*t**(-718),Y*t**9,True,-1),('tail2',X*t**6,Y*t**(-137),True,-1)]:
   A=c.exact_macro(x,y,c.BASE,up);H=c.exact_macro(x,y,c.HUB,up);HM,C,T=c.contract(A,H,c.L1,c.L2,up)
   assert min(min(row) for row in T)>0
   ok,w,h,lo,hi=c.cw(T,target,sgn);assert ok
   assert not c.cw(T,'2.22967576593' if sgn==1 else '2.2292',sgn)[0];controls+=1
   cases.append(dict(name=name,transfer=T,hub=HM,path=C,w=w,threshold=h,ratio=[str(lo),str(hi)]))
   print(seed,name,target,float(lo),float(hi),'PASS',flush=True)
  out.append(dict(seed=seed,params=params,target=target,price_tests=tests,cases=cases))
  json.dump(dict(rounds=out,controls=controls,dimension=c.D,scale=str(c.Q)),open('direct_exact.json','w'),indent=2)
 print('PASS',ROUNDS[-1][2],'; 8 price tests, 6 spectral cases, 24 componentwise inequalities,',controls,'negative controls',flush=True)
if __name__=='__main__':main()
