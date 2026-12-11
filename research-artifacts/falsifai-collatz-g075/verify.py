"""G075 independent exact certificate checker. Python 3 standard library only."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import product
import json
J=32768;X=2**68;S=1<<(2*J+1280)
# Unlike generator: term recurrence includes odd denominator; ln3 = ln(3/2)+ln2.
def logpair(a,b,S):
    assert b<=a<=2*b
    if a==b:return (0,0)
    v,w=a-b,a+b;v2,w2=v*v,w*w
    l=2*S*v//w;h=(2*S*v+w-1)//w;i=1;L=U=0
    while h>2:
        L+=l;U+=h
        l=l*v2*i//(w2*(i+2));h=(h*v2*i+w2*(i+2)-1)//(w2*(i+2));i+=2
    return L,U+3
l2=logpair(2,1,S);l32=logpair(3,2,S);l3=tuple(x+y for x,y in zip(l2,l32))
assert 3*l2[0]>2*S and 3**12>2**19
# independently count parity words by automaton state (last bit, run length)
d={('',0):1}
for n in range(1,69):
    e=Counter()
    for (last,r),cnt in d.items():
        for bit,limit in [('0',2),('1',3)]:
            if last!=bit:e[(bit,1)]+=cnt
            elif r<limit:e[(bit,r+1)]+=cnt
    d=e
    if n<=14:assert sum(d.values())==sum('000' not in ''.join(w) and '1111' not in ''.join(w) for w in product('01',repeat=n))
C=sum(d.values());assert C==24589469950191200
# 2A/3=224/75=2*(112/75). Exact log upper and parity-word count.
scale=1<<320;L2=logpair(2,1,scale);L=logpair(112,75,scale)
assert 1+F(L[1],L2[0])+F(112*C,25*2**69)<F(79,50)
assert F(112,25)<F(81,16) and F(112,25)<F(9,2)
# Reduced-denominator floor, direct signs and positive gap.
p,q,P,Q=103768467013,65470613321,10439860591,6586818670
assert P*q-p*Q==1 and p*l2[1]<q*l3[0] and P*l2[0]>Q*l3[1]
assert 3*X*(P*l2[0]-Q*l3[1])>Q*S and q+Q==72057431991>2**36
# Generate rational upper-endpoint CF (generator used lower endpoint), retain only requested indices.
raw=Path(__file__).with_name('witnesses.txt').read_text().split();rows=[]
for x in raw:
    u,n,kind,bits=x.split(':');rows.append((int(u),int(n),kind,int(bits)))
indices={n for _,n,_,_ in rows};a,b=l3[1],l2[0];p0,p1,q0,q1=0,1,1,0;prev=None;selected={}
for i in range(1,max(indices)+1):
    c,a,b=a//b,b,a%b;p,q=c*p1+p0,c*q1+q0;p0,p1,q0,q1=p1,p,q1,q
    if i in indices:assert prev is not None;selected[i]=(prev,(p,q))
    prev=(p,q)
# Certify each selected pair, exact physical height upper bound, finite word count and contiguous cover.
j=36;cnt=Counter();min_gap=None
for u,n,kind,bits in rows:
    assert j<u<=J; (p,q),(P,Q)=selected[n]
    assert q<Q and abs(P*q-p*Q)==1
    def sign(a,b):return 1 if a*l2[0]>b*l3[1] else -1 if a*l2[1]<b*l3[0] else 0
    s,t=sign(p,q),sign(P,Q);assert s*t==-1
    low,high=((p,q),(P,Q)) if s==-1 else ((P,Q),(p,q))
    l,d=low;h,e=high
    if kind=='s':assert 2**u<=d+e and e*S<=(h*l2[0]-e*l3[1])*2**bits
    elif kind=='t':assert e>=2**(u+1) and bits>=u+d.bit_length()+2
    else:assert kind=='f' and q>2**(u+1) and bits>=u+q.bit_length()+2
    ell=(12*(bits-1)+18)//19;N=ell+1;T=2*N
    assert 50*N<2**j
    e=50*j-29*N-1;assert e>0 and T**50<2**e
    gap=e-(T**50).bit_length();min_gap=gap if min_gap is None else min(min_gap,gap)
    j=u;cnt[kind]+=1
assert j==J
# All-period tail obstruction: lambda>=1/(3*m^(12/7)) would give word-count contradiction.
# N <= (12/7)j+5, log2(2N)<=17+(j-J)/16384, N/m<1/50, j>=J.
assert F(12,7)+F(24,19)+2<5
assert F(12,7)*J+5<2*J and 100*J<2**J
assert F(29,50)*F(12,7)+F(1,16384)<1
margin=J-17-F(29,50)*(F(12,7)*J+5)-F(1,50)
assert margin>0
print(json.dumps({'bands':len(rows),'convergents':max(indices),'by_method':dict(cnt),'finite_end_height':j,'min_scaled_gap':min_gap,'word_count':C,'denominator_floor':72057431991,'tail_margin_bits':str(margin)},indent=2))
