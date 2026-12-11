#!/usr/bin/env python3
"""S030 source-binding replay; conditional on upstream enumeration/geometry.
Run: python3 verify.py /path/to/pinned/math-certificates/c38/bridges-span18
No network, no new enumeration. No native or kernel claim.
"""
import hashlib, json, sys
from pathlib import Path
from fractions import Fraction as F
root=Path(sys.argv[1])
R=json.loads(Path(__file__).with_name('RESULTS.json').read_text())
def read(path, sha):
    b=(root/path).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha, path
    return json.loads(b)
def rows(prefix, blobs, M):
    out=[]
    for i,sha in enumerate(blobs,1):
        z=read(prefix+f'/span_{i}.json',sha)
        assert (z['l'],z['M'],z['S'])==(i,M,96)
        assert z['status']=='COMPLETE_SEPARATE_SAME_AGENT_RECOMPUTATION'
        assert 0<=int(z['num_lo'])<=int(z['num_hi']) and int(z['num_tail'])>=0
        out.append(z)
    return out
D=2**96; S=2**80
src=read('EXACT_ENCLOSURES.json',R['summary_blob'])
brows=rows('frozen/c38_finite_strip/replay',R['b_blobs'],51081913)
crows=rows('frozen/span17_all_length_stop/replay_public',R['c_blobs'],51082227)
assert brows[-1]['infinite_tail_certified'] is False
assert [z['w'] for z in brows]==[z['w'] for z in src['main_spans']]
assert [z['w'] for z in crows]==[z['w'] for z in brows[:17]]
def intervals(rs):
    return [(F(int(z['num_lo']),D), F(int(z['num_hi'])+int(z['num_tail']),D)) for z in rs]
def renew(rs):
    l=[F(0)];u=[F(0)]
    for h,(x,y) in enumerate(rs,1):
        l.append(max(F(0),x-sum(u[j]*rs[h-j-1][1] for j in range(1,h))))
        u.append(y-sum(l[j]*rs[h-j-1][0] for j in range(1,h)))
        assert 0<=l[-1]<=u[-1]
    return l,u
bs=intervals(brows[:17]); cs=intervals(crows)
lb,ub=renew(bs); _,uc=renew(cs)
l18=max(F(0),F(int(brows[-1]['num_lo']),D)-sum(ub[j]*bs[17-j][1] for j in range(1,18)))
assert lb[1:]+[l18]==[F(z['finite_irreducible_lower']) for z in src['main_spans']]
assert ub[1:]==[F(z['full_irreducible_upper']) for z in src['main_spans'][:17]]
assert sum(lb)==F(src['secant']['L17']) and l18==F(src['secant']['L18'])
assert sum(uc)==F(src['secant']['U'])
z22=read('frozen/rectangle_point/w22_h18_30_c5/replay.json',R['rectangle_blobs'][0])
z23=read('frozen/rectangle_point/w23_h18_18_c5_parallel/replay.json',R['rectangle_blobs'][1])
for z,par in [(z22,(22,18,30)),(z23,(23,18,18))]:
    assert (z['W'],z['span_min'],z['span_max'])==par
    assert (z['M'],z['S'],z['crossing_cap'])==(51081913,96,5)
    assert z['status']=='COMPLETE_SEPARATE_SAME_AGENT_POINT_REPLAY'
extra=F(int(z22['num_lo'])-int(z23['num_hi']),D)
assert extra==F(src['supplement']['extra_lower'])>0
a=F(12770139511,33554432000); b=F(51081913,2**27);c=F(51082227,2**27)
w=(b-a)/(c-b)
assert 0<a<b<c and 1/a>F(2684354560,1021611161)
ks=[9,15,23,31,39,48,58,68,78,89,100,111,123,135,147,160]
t=[a+2*sum(a**n for n in range(2,42))]
for h,k in enumerate(ks,2):
    t.append(max(F(0),(1+w)*(a/b)**k*lb[h]-w*(a/c)**k*uc[h]))
t.extend([l18*(a/b)**1296,extra*(a/b)**690])
v=[x.numerator*S//x.denominator for x in t]
assert v==list(map(int,R['term_floors']))
assert all(F(k,S)<=x<F(k+1,S) for k,x in zip(v,t))
margin=sum(v)-S
assert margin==int(R['margin'])>0
N=max(690,*(z['l']*z['w'] for z in brows))
assert N==6817
J=2**60
strict=(J-N)*(S+margin)-J*S
assert strict==int(R['strict_perturbation']['numerator'])>0
# A deliberately reduced c upper cannot reproduce the exact upstream aggregate.
bad=cs.copy();bad[-1]=(bad[-1][0],bad[-1][1]-F(1,D))
assert sum(renew(bad)[1])!=F(src['secant']['U'])
assert all(margin-k<=0 for k in v)
print(json.dumps({'term_floors':list(map(str,v)),'margin':str(margin),'scale':str(S),'strict_numerator':str(strict),'strict_denominator':str(J*S),'scope':R['scope']},indent=2))
