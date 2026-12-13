"""Fixed witnesses for the improved Appendix C rates; no float in verdicts.
Place beside the pinned graph-cactus/cactus31_exact.py and two-score-lu-transfer/verify.py.
"""
from fractions import Fraction as F
import cactus31_exact as c
import verify as v
NEW={144:328092517564,182:328035264764,183:328032524554,252:327984670857,641:327904358794}
ROUNDS=[
 ('2.229206468135',('1.00393292983991674436','1.00153847849986080139','1.0069731168844480625','1.0054117717890348139'),'2.229673076'),
 ('2.229673076',('1.00393376695944119699','1.00153880501458002842','1.00697561071823362643','1.00541292546183626272'),'2.229673737'),
]
def main():
 v.B=dict(NEW);t=v.tilt;assert F(ROUNDS[0][0])<F('2.229206468135675727981404');assert ROUNDS[0][2]==ROUNDS[1][0]
 tests=0;cases=0;controls=0
 for seed,params,target in ROUNDS:
  assert F(target)>F(seed)
  ok,X,Y=v.pricecheck(seed,params);assert all(ok);tests+=len(ok)
  for j in range(4):
   mutant=list(map(F,params));mutant[j]*=F(1001,1000);assert not all(v.pricecheck(seed,mutant)[0]);controls+=1
  for name,x,y,up,sign in [('main',X,Y,False,1),('tail1',X*t**(-718),Y*t**9,True,-1),('tail2',X*t**6,Y*t**(-137),True,-1)]:
   A=c.exact_macro(x,y,c.BASE,up);H=c.exact_macro(x,y,c.HUB,up);_,_,T=c.contract(A,H,c.L1,c.L2,up)
   assert min(min(row) for row in T)>0
   assert c.cw(T,target,sign)[0];cases+=1
   assert not c.cw(T,'2.22967576593' if sign==1 else '2.2292',sign)[0];controls+=1
   print(seed,name,target,'PASS',flush=True)
 print('PASS:',tests,'price tests,',cases,'spectral cases,',controls,'negative controls; unchanged capacity threshold',ROUNDS[-1][2],flush=True)
if __name__=='__main__':main()
