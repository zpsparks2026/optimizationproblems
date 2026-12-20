from fractions import Fraction as F
import json
# independent definitions, no import of submitted packet code
x,y,p,u,v,r=(F(i,10**8) for i in (5226272,4970677,51047286,16779382,33515325,116058277))
z=F(1,3327);d=(1-z)/(1+r);e=r*d;H=d*u+z*v;R=(e*(1-p)+H*(1-(1-2*y)*p))/((1-2*x)*p)
p1=H*(1-2*y)*(1-p)/R;p2=p1*(1-2*x)*(1-p);tag=p1+p2;ratio=p2/tag
assert ratio==F(34246804710903,112371804710903)
U=2**60;t=F(26181,25000);flo=lambda x:x.numerator//x.denominator
mom=[[0]*13 for i in range(6)];states=[];negative=None
for line in open('independent_tag_bins.txt'):
 n,size,den,*bins=map(int,line.split());assert sum(bins)==den==3034038727194381**n;states.append(size)
 for k in range(1,7):mom[k-1][n]=flo(U*sum(F(c,den)*(1-t**(-9*m))**k for m,c in enumerate(bins)))
 if n==3:
  original=mom[0][n];bad=bins[:];bad[1]+=bad[0];bad[0]=0
  mutated=flo(U*sum(F(c,den)*(1-t**(-9*m)) for m,c in enumerate(bad)));assert mutated>original
  negative={'depth':3,'mutation':'move all zero-minimum mass to bin 1','original_floor':original,'mutated_floor':mutated,'rejected':True}
assert len(states)==12
out=[[U]*208]
# Explicit capped-binomial transition; use recursive rounding as the submitted
# certificate does, so the integer cache is compared directly.
for v in mom:
 a=v[:];result=[0]
 for j in range(1,208):
  a=[flo((1-tag)*a[i]+tag*a[min(i+1,12)]) for i in range(13)];result.append(a[0])
 out.append(result)
old=json.load(open('old_discount_cache.json'));assert out==old
print(json.dumps({'depths':12,'canonical_states':states,'cache_values_checked':sum(map(len,out)),'exact_agreement':True,'negative_control':negative },indent=2))
