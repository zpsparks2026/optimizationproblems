from fractions import Fraction as Q
from math import comb, factorial, lcm
from itertools import combinations
import json
# Frozen lower coefficient integers from direct-polynomial/verify.py at aa55de27443cece02055c1c319b74a828cb6213d.
U=(843775272478878,86648646257136,28270417865409,13214467566529)
T=(720495566241476,135591426336315,46948152385052,23959632099996)
R=(785398163397448,98174770424681,36815538909255,19174759848570)
COEFS=U+T+R
NAMES=tuple(f'{f}{2*j+p}' for f,p in [('U',1),('T',0),('R',1)] for j in range(4))
L=Q(31,500); TARGET=Q(62569,100000); LOSS=Q(11,10**7); DEG=26
CELLS=((Q(0),Q(1,2)),(Q(1,2),Q(3,4)),(Q(3,4),Q(1)))
def add(*ps):
    p=[Q(0)]*max(map(len,ps))
    for a in ps:
        for i,v in enumerate(a):p[i]+=v
    return p
def mul(p,q):
    a=[Q(0)]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):a[i+j]+=v*w
    return a
def scale(p,k):return [v*k for v in p]
def bern(p,a,b):
    p=list(p)+[Q(0)]*(DEG+1-len(p))
    assert len(p)==DEG+1
    q=[sum((p[j]*comb(j,i)*a**(j-i)*(b-a)**i for j in range(i,DEG+1)),Q(0)) for i in range(DEG+1)]
    return [sum((q[j]*Q(comb(i,j),comb(DEG,j)) for j in range(i+1)),Q(0)) for i in range(DEG+1)]
def vec(p):return sum((bern(p,a,b) for a,b in CELLS),[])
def power(n):return [Q(comb(n,i//2)*2**(i//2),3**n) if i%2==0 else Q(0) for i in range(2*n+1)]
def model(digits,alpha):
    D=10**digits
    nums=[x//10**(15-digits) for x in COEFS]
    a=Q(939882886791//10**(12-digits),D);b=Q(352136337233//10**(12-digits),D)
    assert 0<a<=sum(((-L)**j/Q(factorial(j)) for j in range(8)),Q(0)) and 0<b and b*b<=2*L
    c=scale([1,0,L,0,L*L/2,0,L**3/6],a);sine=scale([0,1,0,-L/2],b)
    cc=mul(c,c);cs=mul(c,sine)
    polys=[scale(mul(cc if i<4 else cs,power(2*(i%4)+(0 if 4<=i<8 else 1))),Q(v,D)) for i,v in enumerate(nums)]
    base=[1-2*alpha,0,-2*alpha]
    bvec=vec(base);vs=[vec(p) for p in polys]
    denominator=lcm(*(q.denominator for v in [bvec]+vs for q in v))
    bi=[int(q*denominator) for q in bvec];vi=[[int(q*denominator) for q in v] for v in vs]
    def score(ix):return min(v+sum(vi[j][k] for j in ix) for k,v in enumerate(bi))
    def other(ix):
        c2=a*a;u=sum((Q(nums[i],D)*Q(1,3)**(2*i+1) for i in ix if i<4),Q(0));u1=Q(nums[0],D) if 0 in ix else Q(0)
        return [1+c2*u-2*alpha,(1+c2)/2-alpha,(1+c2)/2+c2*u1/5-alpha*Q(8,5),c2-alpha,c2-Q(1,3),3*alpha-1-3*L/2]
    def exact(ix):
        p=add(base,*(polys[i] for i in ix));out=vec(p)
        assert min(out)==Q(score(ix),denominator)
        return out
    tested=0;best=None;counts={}
    for k in range(1,13):
        count=0;winners=[]
        for ix in combinations(range(12),k):
            tested+=1;sc=score(ix)
            if sc>0 and min(other(ix))>0:
                count+=1;winners.append((sc,ix))
        counts[k]=count
        if winners:
            sc,ix=max(winners);best=(sc,ix);break
    result={'digits':digits,'ideal':str(alpha),'target':str(TARGET),'transfer_margin':str((alpha-TARGET)/2-LOSS),'subsets_tested':tested,'positive_by_cardinality':counts,'full_min_floor_1e12':int((Q(score(tuple(range(12))),denominator)*10**12).__floor__())}
    if best:
        sc,ix=best;out=exact(ix);o=other(ix)
        result.update({'retained':{NAMES[i]:nums[i] for i in ix},'A':str(a),'B':str(b),'minimum_floor_1e12':int((min(out)*10**12).__floor__()),'cell_min_floor_1e12':[int((min(out[i*27:(i+1)*27])*10**12).__floor__()) for i in range(3)],'other_min_floor_1e12':int((min(o)*10**12).__floor__()),'deletion_controls':{NAMES[i]:int((Q(score(tuple(j for j in ix if j!=i)),denominator)*10**12).__floor__()) for i in ix}})
        assert (alpha-TARGET)/2>LOSS
    return result
if __name__=='__main__':
    results=[model(d,Q(625695,10**6)) for d in [5,6,7,8]]
    print(json.dumps(results,indent=2))
