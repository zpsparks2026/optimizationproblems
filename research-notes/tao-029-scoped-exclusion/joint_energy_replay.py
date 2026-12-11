from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt
import json,hashlib
K=[-3881,-702,-11,619,1890];eps=F(1,10**8);h=F(1,2)
def dot(x,y):return sum((a*b for a,b in zip(x,y)),F(0))
def g(x):return x*x*(F(1,4)-x*x)
Q=[(F(10**6-k*k,10**6+k*k),F(2000*k,10**6+k*k)) for k in K];B=[[dot(x,y) for y in Q] for x in Q];assert all(dot(x,x)==1 for x in Q)
S=[[sum(q[i]*q[j] for q in Q) for j in range(2)] for i in range(2)];assert S[0][0]>F(21,10) and (S[0][0]-F(21,10))*(S[1][1]-F(21,10))>S[0][1]**2
T=[t for t in product((-1,0,1),repeat=5) if next((x for x in t if x),0)==1];assert len(T)==121

def params(d):
 def ggrid(i):return g(F(i,10**6))
 lo,hi=0,350000
 assert ggrid(lo)<=d<ggrid(hi)
 while hi-lo>1:
  m=(lo+hi)//2
  if ggrid(m)>d:hi=m
  else:lo=m
 a=F(hi,10**6);lo,hi=350000,500000
 assert ggrid(hi)<=d<ggrid(lo)
 while hi-lo>1:
  m=(lo+hi)//2
  if ggrid(m)>d:lo=m
  else:hi=m
 l=F(lo,10**6);assert 0<a<l<h and g(a)>d and g(l)>d
 return a,l,d/(l*l*(h+l))
def ceil_sqrt_grid(x):
 y=x*10**12;n=isqrt(y.numerator//y.denominator)
 return F(n+(n*n<y),10**6)
def solve(M,b):
 n=len(b);M=[list(row)+[x] for row,x in zip(M,b)]
 for i in range(n):
  j=next(j for j in range(i,n) if M[j][i]);M[i],M[j]=M[j],M[i];v=M[i][i];M[i]=[x/v for x in M[i]]
  for j in range(n):
   if i!=j:
    v=M[j][i];M[j]=[x-v*y for x,y in zip(M[j],M[i])]
 return [row[-1] for row in M]
P=list(product((-1,0,1),repeat=5))
def make_z(U,t,a,l,code):
 st=P[code];J=[i for i in range(5) if st[i]];bounds=[(-a,a) if s==0 else (l,h) if s==1 else (-h,-l) for s in t];v=[bounds[j][st[j]==1] for j in J];z=[F(0)]*5
 for j,x in zip(J,solve([[U[i][j] for j in J] for i in J],v)):z[j]=x
 return z
def support(t,z,a,l,d):
 c=l*l*(h+l);gamma=F(1,4)-a*a;I=[i for i in range(5) if t[i]];J=[i for i in range(5) if not t[i]];s=sum(z[j]**2 for j in J)
 lam=max(F(1,10**6),max([F(0)]+[t[i]*z[i]/c for i in I]),ceil_sqrt_grid(s/(4*gamma*d)))
 assert lam>0 and all(lam*c>=t[i]*z[i] for i in I)
 old=h*dot(t,z)-d/c*max([F(0)]+[t[i]*z[i] for i in I])-a*sum(abs(z[j]) for j in J)
 joint=h*dot(t,z)-lam*d-s/(4*lam*gamma)
 return old,joint

def cap(L):return next((m-1 for m in range(1,19) if L>F(m+1,2*m)),18)
def verify_row(row):
 p,q,d=[F(row[k],100000) for k in ('p','q','d')];assert 0<=p<q<1
 U=[[(1-p)*B[i][j]+((q+4*eps) if i==j else 0) for j in range(5)] for i in range(5)]
 a,l,de=params(d);gamma=F(1,4)-a*a
 assert p+(1-q)*F(21,10)-4*eps>2 and d/(2*gamma)<F(1,50)
 s=F(26,49)**2;assert (1-s)/(F(1,5)-s/3)<7 and F(4,7)-2*s/3>0
 floor0=max(F(0),p-4*eps)*gamma;zcap=0 if floor0>d else 6
 masks=bytes.fromhex(row['masks']);assert len(masks)==121 and all(code<243 for code in masks) and all(0<=int(i)<121 for i in row['patches'])
 nc=0;oldnc=0;improved=0;survivors=[]
 for i,(t,code) in enumerate(zip(T,masks)):
  if str(i) in row['patches']:
   zz=row['patches'][str(i)];assert len(zz)==5 and all(type(x)==int for x in zz);z=[F(x,10**6) for x in zz]
  else:z=make_z(U,t,a,l,code)
  pen=dot(z,[dot(u,z) for u in U]);old,joint=support(t,z,a,l,d);c=cap(2*max(old,joint)-pen);oc=cap(2*old-pen)
  nc+=c;oldnc+=oc;improved+=c<oc
  if c:survivors.append([t,c])
 E=-F(5,2)
 for i,j in combinations(range(5),2):
  u,v=sorted(((1-p)*B[i][j],(1-q)*B[i][j]));u-=eps;v+=eps
  E+=2*max([-g(u),-g(v)]+([F(0)] if u<=0<=v else []))
 # With nonzero cheap cap nc and zero cheap cap zcap, worst case fills nc slots at zero energy, then zcap at floor0, rest at d.
 n=min(18,nc);z0=min(18-n,zcap);energy=(18-n-z0)*d+z0*min(d,floor0);gap=F(10,3)*energy-E
 assert gap>F(1,1000),(row['p'],row['q'],float(gap),nc,zcap)
 return {'p':row['p'],'q':row['q'],'d':row['d'],'nonzero_cap':nc,'zero_cap':zcap,'old_nonzero_cap':oldnc,'strict_improvements':improved,'gap':str(gap),'gap_decimal':float(gap),'survivors':survivors}

def main():
 rows=json.load(open('compact.json'));assert rows[0]['p']==0 and all(a['q']==b['p'] for a,b in zip(rows,rows[1:]));out=[verify_row(row) for row in rows]
 end=F(rows[-1]['q'],100000);E=lambda r:2*sum(-g((1-r)*B[i][j]) for i,j in combinations(range(5),2))-F(5,2)
 tail=max(E(end),E(F(1)))+70*eps;assert tail<-F(3,100)
 # Negative control: zero dual vectors in first row cannot establish the contradiction.
 broken=dict(rows[0],masks=bytes([121]*121).hex(),patches={})
 try:verify_row(broken)
 except AssertionError:pass
 else:raise AssertionError('false control accepted')
 # D5 exact check
 roots=[tuple(s if p==i else t if p==j else 0 for p in range(5)) for i,j in combinations(range(5),2) for s,t in product((-1,1),repeat=2)]
 assert len(set(roots))==40 and all(dot(x,x)==2 for x in roots) and all(dot(x,y)<=1 for x,y in combinations(roots,2))
 result={'status':'PASS','rows':out,'intervals':len(out),'cell_checks':len(out)*121,'improvements':sum(x['strict_improvements'] for x in out),'min_gap':str(min(F(x['gap']) for x in out)),'tail_upper':str(tail),'D5_pairs':780,'negative_control':'rejected','witness_sha256':hashlib.sha256(open('compact.json','rb').read()).hexdigest()}
 print(json.dumps(result,separators=(',',':')))
if __name__=='__main__':main()
