"""Bounded-integer interval replay of the eight reduced-height comparisons.
No floating point or large rational powers; every arithmetic node has a certificate.
"""
from fractions import Fraction as F
import json
S=10**15
NODES=[]

def ceil(n,d): return -(-n//d)

def node(op,args,lo,hi,**extra):
    assert 0<=lo<=hi
    i=len(NODES);NODES.append(dict(op=op,args=args,lo=lo,hi=hi,**extra));return I(i)

class I:
    def __init__(self,i): self.i=i
    @property
    def l(self): return NODES[self.i]['lo']
    @property
    def u(self): return NODES[self.i]['hi']
    def __add__(self,b):
        b=coerce(b);return node('add',[self.i,b.i],self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __mul__(self,b):
        b=coerce(b);return node('mul',[self.i,b.i],self.l*b.l//S,ceil(self.u*b.u,S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=coerce(b);assert b.l>0
        return node('div',[self.i,b.i],self.l*S//b.u,ceil(self.u*S,b.l))
    def __rtruediv__(self,a):return coerce(a)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        # Directed squaring on both endpoints; only O(log n) nodes.
        if n==0:return coerce(1)
        if n==1:return self
        p=self**(n//2);q=p*p
        return q*self if n%2 else q

def coerce(x):
    if isinstance(x,I):return x
    f=F(x);n,d=f.numerator,f.denominator;assert n>=0
    return node('lit',[],n*S//d,ceil(n*S,d),numerator=n,denominator=d)

ROUNDS=[('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884')]
RATES={144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROOTS=[]
for seed,ps,target in ROUNDS:
    z=coerce(seed);t=coerce(F(99999997,100000000));eta=coerce(F(313436531305,10**12));beta=z/3
    s,v,p,q=[coerce(x)*t for x in ps]
    D=12+44*s;N=48+2*D*v;x=(4+4*z)/N;y=coerce(F(1,16))
    u=beta*eta*(3*x+180*y);rho=coerce(F(RATES[183],10**12))/(eta*(3*x+180*y))
    terms=[(252,coerce(F(251,22)),s**251),(641,640/D,v**640),(144,137*x+6*y,p**137*q**6),(182,3*rho+178*y,p**9*q**718/u**3)]
    for arity,t0,h in terms:
        a=beta*eta*t0;b=beta*eta;c=beta*coerce(F(RATES[arity],10**12))
        ROOTS.append(dict(target=target,arity=arity,ids=[a.i,b.i,c.i,h.i]))

def verify_node(i,nodes):
    n=nodes[i];op=n['op'];l,u=n['lo'],n['hi'];args=n['args']
    if not(0<=l<=u and all(0<=j<i for j in args)):return False
    if op=='lit':
        p,q=n['numerator'],n['denominator']
        return not args and p>=0 and q>0 and l*q<=p*S<=u*q
    if len(args)!=2:return False
    a,b=[nodes[j] for j in args];al,au,bl,bu=a['lo'],a['hi'],b['lo'],b['hi']
    if op=='add':return l<=al+bl and au+bu<=u
    if op=='mul':return l*S<=al*bl and au*bu<=u*S
    if op=='div':return bl>0 and l*bu<=al*S and au*S<=u*bl
    return False

def verify_root(root,nodes,delta_n=4,delta_d=10**6):
    a,b,c,h=[nodes[j] for j in root['ids']]
    A,B,C,H=a['lo'],b['lo'],c['lo'],h['hi']
    # r = (H/S)*(delta_d+delta_n)/delta_d; cancel S, then all denominators.
    r=H*(delta_d+delta_n);d=delta_d
    return min(A,B,C,H)>0 and 125*A*d>=124*r and (A*r*d+B*C*d*d)>=r*r

assert all(verify_node(i,NODES) for i in range(len(NODES)))
assert all(verify_root(r,NODES) for r in ROOTS)
# Tamper each operation type with a false lower endpoint above the upper one;
# also check a subtle valid-looking narrowing of an exact literal.
controls=0
for op in ('lit','add','mul','div'):
    idx=next(i for i,n in enumerate(NODES) if n['op']==op)
    bad=[dict(n) for n in NODES];bad[idx]['lo']=bad[idx]['hi']+1
    assert not verify_node(idx,bad);controls+=1
idx=next(i for i,n in enumerate(NODES) if n['op']=='lit' and n['hi']>n['lo'])
bad=[dict(n) for n in NODES];bad[idx]['lo']=bad[idx]['hi']
assert not verify_node(idx,bad);controls+=1
for r in ROOTS:
    if r['arity']==144:
        assert not verify_root(r,NODES,5);controls+=1
out=dict(scope='bounded-integer interval proof for reduced-height inner chains; semantic/formal review pending',scale=S,nodes=NODES,roots=ROOTS,controls=controls)
with open('interval_height.json','w') as f:json.dump(out,f,separators=(',',':'));f.write('\n')
print('PASS',len(NODES),'outward interval DAG nodes;',len(ROOTS),'chain roots;',controls,'negative controls')
print('Maximum integer endpoint digits',max(len(str(n['hi'])) for n in NODES))
for r in ROOTS:
    print(r['target'],r['arity'],[(NODES[j]['lo'],NODES[j]['hi']) for j in r['ids']])
