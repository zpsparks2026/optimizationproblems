#!/usr/bin/env python3
"""Exact dependency cut for the M>=29 crop branch. Derived constants only.
No assertion of new continuous sign verification or native execution.
"""
from fractions import Fraction as Q
from math import lcm
from itertools import combinations
import json

L=Q('3655185507559476189842074227/1125899906842624000000000000')
F0=Q('1904157107049/1099511627776')/2
I0=Q('14063523152059/1099511627776')/2
B0=Q('2202652827762/2000000000000')
theta=Q('31801/200000')
f=Q('24686177/250000000')
fw=Q('98729/1000000')
g=Q('5238821/1000000000')
h=Q('-2429/500000000')
i=Q('-58838597/500000000')
u=Q('-110173912437172453230483/5000000000000000000000000')
uw=Q('-225836823461914619406413/10000000000000000000000000')
v=Q('-43/10000')
z=Q('-21455920995157317807/1717986918400000000000')
cap_a=Q('139/1000')
cap_b=Q('217/10000')
cap_c=Q('5471880213640047/576460752303423488')
assert 0<theta<1 and f>=fw and u>=uw and max(u,uw,v,z)<0
assert I0+55*i<0 and I0+54*i>=0
assert B0+89*z<0 and B0+88*z>=0
# All quantities below are exact affine forms in (a,b,c). For each profile
# inner=min(inner kernel, far kernel restricted to inner, cap sum).
P=[(I0,i,i,Q(0)),(F0,f,g,Q(0)),(Q(0),cap_a,cap_b,Q(0))]
forms={'far':[(F0,f,g,h)],
       'deletion':[(p0,pa,pb,cap_c) for p0,pa,pb,_ in P],
       'coupled':[((1-theta)*p0+B0,(1-theta)*pa+u,(1-theta)*pb+v,z) for p0,pa,pb,_ in P],
       'divided_blend':[(B0/theta,u/theta,v/theta,z/theta)]}
# Common exact denominator: no floating point in any acceptance decision.
D=lcm(*(x.denominator for fs in forms.values() for row in fs for x in row),L.denominator)
A={k:[tuple(int(x*D) for x in row) for row in fs] for k,fs in forms.items()}
Lz=int(L*D)
keys=list(A)
# Compute max of min, and exact one-family deletion controls. Since some
# profiles are impossible, checking a superset of feasible profiles is safe.
maxima={k:(None,None) for k in ['all']+['omit_'+k for k in keys]}
counts={k:0 for k in keys}; profiles=0
for a in range(55):
 for b in range(55-a):
  for c in range(max(0,29-a-b),89):
   profiles+=1
   values={k:min(x0+xa*a+xb*b+xc*c for x0,xa,xb,xc in rows) for k,rows in A.items()}
   best=min(values.values())
   for k,x in values.items():
    if x==best:counts[k]+=1
   for k,x in [('all',best)]+[('omit_'+k,min(x for j,x in values.items() if j!=k)) for k in keys]:
    if maxima[k][0] is None or x>maxima[k][0]:maxima[k]=(x,[a,b,c])
   assert best<=Lz,(a,b,c,Q(best,D),L)
maxval=Q(maxima['all'][0],D)
assert maxval<L
out={'profiles':profiles,'n_inner_max':54,'outer_max':88,'threshold':'M>=29',
     'maximum':str(maxval),'argmax':maxima['all'][1], 'L':str(L),'strict_slack':str(L-maxval),
     'active_counts_including_ties':counts,
     'omission_controls':{k:{'upper':str(Q(x,D)),'argmax':p,'passes':x<=Lz} for k,(x,p) in maxima.items() if k!='all'},
     'scope':'exact finite arithmetic conditional on retained scalar continuous signs and cap constants, no full density proof or native execution'}
print(json.dumps(out,indent=2))
