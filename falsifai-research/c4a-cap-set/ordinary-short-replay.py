#!/usr/bin/env python3
"""Independent host replay of the six-round cited-theorem certificate.
Only input is lawful pinned Linge c3.json. No source data bundled. This does
not certify Lu's Appendix C theorem independently or constitute native proof.
"""
import hashlib, itertools, json, sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
SOURCE='1d9d4ff8c875a97d1369a4a84d3115ce37a845ab'
COEFF='e46c03388a4f774b42acaf6d600225975a25f48c'
RATES={144:(313436531305,328092514121),182:(313436531305,328035264355),252:(313436531305,327984670844),641:(313436531305,327904358794)}
ROUNDS=[
('2','2.22930790740','1.003499058621509','1.001369226634976','1.005690306651257','1.004813971448945'),
('2.22930790740','2.22964912151','1.003933111842140','1.001538549488966','1.006973657951471','1.005412022531363'),
('2.22964912151','2.22964960531','1.003933723987950','1.001538788253686','1.006975483010767','1.005412866625323'),
('2.22964960531','2.229649606000','1.003933724855831','1.001538788592199','1.006975485598311','1.005412867822055'),
('2.229649606000','2.2296496060025','1.003933724857069','1.001538788592682','1.006975485602001','1.005412867823762'),
('2.2296496060025','2.2296496060029718','10039337248571739617797096052996275142826038220290294307/10000000000000000000000000000000000000000000000000000000','10015387885927838120119454969691211407216187988054402877/10000000000000000000000000000000000000000000000000000000','10069754856021147592746406974514514397885240725359201851/10000000000000000000000000000000000000000000000000000000','2010825735647737076456033123047426435226292354396667587/2000000000000000000000000000000000000000000000000000000')]
Q=10**120
f=F(5573,2500)
tilt=F(1000001,1000000)
def blob(data): return hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
def canonical(v): return json.dumps(v,separators=(',',':')).encode()
def bit(r,j):return (r>>j)&1
def src(r):return bit(r,0)
def dst(r):return 1-bit(r,1)
def mark(r):return sum(bit(r,j) for j in (2,3,5,6,7))
def scalar(r):return 2-bit(r,4)
def score(r):return 2-src(r)-dst(r)
def typ(r):return (src(r),dst(r),mark(r),1-bit(r,4),1-bit(r,4))

def coefficient_count(c):
    rows=c['gadgets']['A']['rows']; n=c['n']; embed=c['te']; assert n==33 and embed==16 and c['D']==1180 and c['out_bit']==4 and c['emb_bit']==5
    assert c['gadgets']['A']['layout']=={'W':8,'src':0,'tgt':1,'slots':[2,3,5,6,7],'scalars':[4]}
    assert len(rows)==len(set(rows))==27
    triples={1:set(),2:set()}; live=set(); nt=0
    for u in itertools.combinations_with_replacement(rows,3):
        nt+=1
        if len(set(u))==1:continue
        w=[sum(bit(r,j) for r in u) for j in range(8)]
        assert 2 in w
        if 2 in w[2:]:continue
        a,b=w[0],3-w[1];assert a==2 or b==1
        if a==b and a in triples:
            live.update(u);triples[a].update(itertools.permutations(u))
    types=sorted(set(map(typ,live))); heads=[(a,b) for a in types for b in types if a[1]==b[0]]; head_index={x:i for i,x in enumerate(heads)}
    assert len(heads)==len(c['upper'])==len(c['lower'])==18
    ht={1:set(),2:set()}
    for s in (1,2):
        for u in triples[s]:
            for v in triples[s]:
                if all(dst(a)==src(b) for a,b in zip(u,v)):
                    ht[s].add(tuple(sorted(head_index[(typ(a),typ(b))] for a,b in zip(u,v))))
    max_u=max(sum(c['upper'][i] for i in h) for h in ht[1]);min_l=min(sum(c['lower'][i] for i in h) for h in ht[2]);assert max_u<4*(n-2) and min_l>2*(n-2)
    # Direct-score DP (not the archived source-occupancy/telescoping algorithm).
    # For each suffix start and embedded color, track actual cumulative score.
    def suffix(start,emb,only_live):
        dp={(start,0,0):1}
        for time in range(2,n):
            tr=[Counter(),Counter()]
            for r in rows:
                if only_live and r not in live:continue
                if time==embed and bit(r,5)!=emb:continue
                tr[src(r)][(dst(r),mark(r)-(emb if time==embed else 0),score(r))]+=scalar(r)
            new=defaultdict(int)
            for (port,m,sc),v in dp.items():
                for (end,a,b),w in tr[port].items():new[end,m+a,sc+b]+=v*w
            dp=new
        return dp
    cache={(p,e,l):suffix(p,e,l) for p,e,l in itertools.product(range(2),range(2),(False,True))}
    coeff=[[[0]*165 for _ in range(2)] for _ in range(2)]
    badscalar=[[[0]*165 for _ in range(2)] for _ in range(2)]
    nofilter=[[[0]*165 for _ in range(2)] for _ in range(2)]
    for r,v in itertools.product(rows,repeat=2):
        if dst(r)!=src(v):continue
        a=1-bit(r,4);start=dst(v);end=src(r);m0=mark(r)+mark(v);is_live=r in live and v in live
        h=head_index[(typ(r),typ(v))] if is_live else None
        for emb in range(2):
            all_dp=cache[start,emb,False]; live_dp=cache[start,emb,True]
            for (port,m,sc),w in all_dp.items():
                if port!=end:continue
                q=live_dp.get((port,m,sc),0);assert q<=w
                cut=q if is_live and not(c['lower'][h]<=sc<=c['upper'][h]) else 0
                k=m+m0;assert 0<=k<=164
                value=(w-cut)*scalar(v)
                coeff[a][emb][k]+=value;badscalar[a][emb][k]+=value*scalar(r);nofilter[a][emb][k]+=w*scalar(v)
    a=[str(x) for rr in coeff for row in rr for x in row]; assert len(a)==660
    asstr=[[[str(x) for x in row] for row in rr] for rr in coeff]
    digest=blob(canonical(asstr));assert digest==COEFF,(digest,COEFF)
    nc=lambda b:sum(x!=y for rr,ss in zip(coeff,b) for row,other in zip(rr,ss) for x,y in zip(row,other))
    controls={'wrong_deleted_scalar':nc(badscalar),'no_windows':nc(nofilter)};assert all(controls.values())
    return coeff,{'coefficient_blob':digest,'coefficient_count':660,'row_triples':nt,'live':len(live),'state_triples':[len(triples[i]) for i in (1,2)],'head_triples':[len(ht[i]) for i in (1,2)],'head_bounds':[max_u,min_l],'controls':controls}

def iv(x):return (x.numerator*Q//x.denominator,-(-x.numerator*Q//x.denominator))
def im(a,b):return (a[0]*b[0]//Q,-(-a[1]*b[1]//Q))
def ip(a,n):
    r=(Q,Q)
    while n:
        if n&1:r=im(r,a)
        a=im(a,a);n//=2
    return r

def power_table(a,n):return [ip(a,i) for i in range(n+1)]
def mat(coeff,X,Y):
    xx=power_table(iv(X/f**7),164);yy=power_table(iv((64+Y)/f**7),164);normal=iv(1/f**32)
    terms=[im(xx[k],yy[164-k]) for k in range(165)]
    return [[im(tuple(sum(c*terms[k][j] for k,c in enumerate(row)) for j in range(2)),normal) for row in rr] for rr in coeff]
def spectral(m,h,lower):
    a,b,c,d=[x for row in m for x in row];assert b[0]>0 and c[0]>0
    if lower:
        z=h[1]
        if a[0]>=z or d[0]>=z:return True
        return b[0]*c[0]>(z-a[0])*(z-d[0])
    z=h[0]
    return z>a[1] and z>d[1] and (z-a[1])*(z-d[1])>b[1]*c[1]
def price_coeff(b,u,beta):
    eta,B=(F(x,10**12) for x in RATES[b]);return beta*eta*u,beta**2*eta*B

def evaluate(coeff,round_,finite=False,seed_dim=3,raised_p=False,raised_target=False):
    z,T,s,v,p,q=map(F,round_)
    if raised_p:p+=F(1,10**12)
    if raised_target:T=F('2.229649606002972')
    assert 2<=z<T<3 and all(1<=w<2 for w in (s,v,p,q))
    beta=z/3;D=12+44*s;N=48+2*D*v;x=(4+4*z)/N;y=F(1,16)
    def bot(b,a,c):
        eta,B=(F(w,10**12) for w in RATES[b]);U=beta*eta*(a*x+c*y);return U,beta*B/U
    U1,R1=bot(144,138,6);U2,R2=bot(182,6,176)
    hs=(s**251,v**640,p**273*q**13/U1,p**9*q**353/U2)
    ab=(price_coeff(252,F(251,22),beta),price_coeff(641,F(640)/D,beta),price_coeff(144,135*x+7*y+R1,beta),price_coeff(182,3*x+177*y+R2,beta))
    def price_pass(i,mult=F(1)):
        h=hs[i]*mult;a,b=ab[i];return h*h<a*h+b
    prices=[price_pass(i) for i in range(4)]
    X=N*p;Y=128*q
    matrices=[mat(coeff,X,Y),mat(coeff,X/tilt**353,Y*tilt**9),mat(coeff,X*tilt**13,Y/tilt**273)]
    h=ip(iv(T/f),1180);spec=[spectral(m,h,i==0) for i,m in enumerate(matrices)]
    out={'seed':round_[0],'target':str(T),'prices':prices,'spectral':spec}
    if finite:
        assert all(prices+spec)
        # Strict witness sizes, not an enumerated finite cap. Use one common even depth
        # d=2k and one explicit outer even n; conservative losses from the ordinary proof.
        k=1
        while not all(price_pass(i,1+F(1,k)) for i in range(4)):k*=10
        d=2*k;ell=1
        while not spectral(matrices[0],im(h,iv(1+F(1,ell))),True):ell*=10
        assert all(Q//4<=a[0] and a[1]<=2*Q for rr in matrices[0] for a in rr)
        E=(7*d+2)*seed_dim+5872*d
        n=2*ell*(E+10);next_dim=1180*n
        out['finite']={'seed_dim':str(seed_dim),'k':str(k),'d':str(d),'ell':str(ell),'loss_exponent':str(E),'outer_depth':str(n),'next_dim':str(next_dim)}
    return out

def run(path):
    data=Path(path).read_bytes();assert blob(data)==SOURCE,'source blob mismatch'
    c=json.loads(data);coeff,counts=coefficient_count(c)
    results=[];m=3
    assert ROUNDS[0][0]=='2' and all(ROUNDS[i][0]==ROUNDS[i-1][1] for i in range(1,6))
    for r in ROUNDS:
        result=evaluate(coeff,r,True,m);m=int(result['finite']['next_dim']);results.append(result)
    high=evaluate(coeff,ROUNDS[-1],raised_target=True);bad=evaluate(coeff,ROUNDS[-1],raised_p=True)
    assert not high['spectral'][0] and not bad['prices'][2] and not bad['prices'][3]
    return {'source_blob':SOURCE,'source_bytes':len(data),'counts':counts,'rounds':results,'price_checks':24,'spectral_checks':18,'controls':{'raised_target_main_rejected':True,'raised_p_both_mixed_rejected':True},'final_witness_dimension':str(m),'scope':'standalone exact six-round cited-theorem replay; no independent proof of Lu grouped-node theorem or native receipt','python':sys.version.split()[0],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
if __name__=='__main__':print(json.dumps(run(sys.argv[1]),indent=2))
