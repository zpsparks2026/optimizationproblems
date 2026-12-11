from fractions import Fraction as Q
from math import comb
U=[843775272478878,86648646257136,28270417865409,13214467566529,7407573464252,4638408355714,3129944890889,2229252923239,1654000195589,1267145331070,996142259750]
T=[720495566241476,135591426336315,46948152385052,23959632099996,14549249078194,9770807340983,7010824911703,5272620271026,4107411696986,3288489055610,2691171073891]
R=[785398163397448,98174770424681,36815538909255,19174759848570,11744540407249,7927564774893,5709734153345,4307790499622,3365461327830,2701717565952,2216636457520]
def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def scale(a,s):return [x*s for x in a]
def mul(a,b):
 c=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def subst(cs,parity,k):
 out=[Q(0)]*(2*k+parity-1)
 for j,c in enumerate(cs[:k]):
  n=2*j+parity
  for i in range(n+1):out[i]+=Q(c*comb(n,i)*2**i,10**15*3**n)
 return out
def bern(a):
 n=len(a)-1
 return [sum((a[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)),Q(0)) for i in range(n+1)]
def split(b):
 left=[b[0]];right=[b[-1]]
 while len(b)>1:
  b=[(x+y)/2 for x,y in zip(b,b[1:])];left.append(b[0]);right.append(b[-1])
 return left,right[::-1]
def cert(k,alpha):
 u,t,r=subst(U,1,k),subst(T,0,k),subst(R,1,k)
 l=Q(31,500);A=Q(939882886791,10**12);B=Q(352136337233,10**12)
 from math import factorial
 assert A<=sum(((-l)**j/Q(factorial(j)) for j in range(8)),Q(0))
 assert B*B<=2*l
 c=scale([1,l,l*l/2,l**3/6],A)
 q=mul(c,add(t,r))
 sine2=[0,2*l,-2*l*l,Q(4,3)*l**3,-Q(2,3)*l**4]
 f=add(add([1],mul(mul(c,c),u)),[-2*alpha,-2*alpha])
 g=add(mul(sine2,mul(q,q)),scale(mul(f,f),-1))
 st=[(bern(f),bern(g),Q(0),Q(1),0)]; ok=[]
 while st:
  fb,gb,a,b,dep=st.pop()
  if min(fb)>=0:ok.append((a,b,'F',min(fb)));continue
  if min(gb)>=0:ok.append((a,b,'G',min(gb)));continue
  if dep>=40:return False,(a,b,float(fb[0]),float(gb[0])),[]
  fl,fr=split(fb);gl,gr=split(gb);m=(a+b)/2
  st.extend([(fr,gr,m,b,dep+1),(fl,gl,a,m,dep+1)])
 return True,len(ok),ok
if __name__=='__main__':
 for k in range(3,12):
  a,b,c=cert(k,Q(6257,10000));print(k,a,b,[(str(x),str(y),s) for x,y,s,_ in c] if a else '')
