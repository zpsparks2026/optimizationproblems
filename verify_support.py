from itertools import product
from collections import Counter
from fractions import Fraction as F
import json
D=tuple(sorted(map(int,'682 312 267 294 248 187 213 218 183 681 159 189 277 205 659 647 111 123 613 618 617 300 125 227 626 604 692 628 95 214 291 583 677 654 230 175 236 278 269 601 595 282 668 665 241 590 119 203 690 305 126 190 896 832 448'.split())))
def valid(D,n):
 assert len(D)==len(set(D)) and all(0<=a<2**n for a in D)
 for a,b,c in product(D,repeat=3):
  if a==b==c: continue
  assert any(sum((m>>i)&1 for m in (a,b,c))==2 for i in range(n)),(a,b,c)
def matrix(D,n,i=0,j=1):
 A=[[Counter(),Counter()],[Counter(),Counter()]]
 for a in D:
  A[(a>>i)&1][1-((a>>j)&1)][(a&~((1<<i)|(1<<j))).bit_count()]+=1
 return A
def pol(A,x):return [[sum(F(v)*x**k for k,v in c.items()) for c in row] for row in A]
if __name__=='__main__':
 valid(D,10)
 A=matrix(D,10)
 print('ordered triples',len(D)**3,'nonconstant',len(D)**3-len(D),'matrix',A)
 # Reject obvious duplicate/comparability negative control.
 try:valid(D+(0,),10)
 except AssertionError:print('negative control rejected')
 else:raise AssertionError('negative control')
