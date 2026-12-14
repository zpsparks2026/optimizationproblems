#!/usr/bin/env python3
"""Exact price and root-floor checks for an effective seed bound.
Supply original Lu v1 appendix_a_data.json from arXiv; not redistributed.
This does NOT replay Lu's walk matrices or certify Lemma 5.1.
"""
import json, sys
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256

TABLE = [(8619997798499300956166357653,'2.228868987790439509571012'),
 (9845319270266868168558992989,'2.229165249379640409502069'),
 (10028797434351935063542336616,'2.229206410307698641566500'),
 (10029057230362894630468021680,'2.229206468054546469298121'),
 (10029057594846176740447243000,'2.229206468135561908393216')]
G,S = 10**24,10**28
EPS, ALPHA, D = F(1,10**35),F(1,2),10**40

def cases(row, rates):
    z,s,v,p,q=(F(row[k]) for k in ('z','s','v','p','q'))
    assert 2<=z<3 and all(1<t<2 for t in (s,v,p,q))
    beta=z/3; d=12+44*s; N=48+2*d*v; x=(4+4*z)/N; y=F(1,16)
    e=lambda n: rates[n][0]; b=lambda n: rates[n][1]
    U=beta*e(183)*(3*x+180*y); V=beta*b(183)
    return [(252,beta*e(252)*F(251,22),beta*e(252),beta*b(252),s**251),
            (641,beta*e(641)*640/d,beta*e(641),beta*b(641),v**640),
            (144,beta*e(144)*(137*x+6*y),beta*e(144),beta*b(144),p**137*q**6),
            (182,beta*e(182)*(3*V*U**2+178*y*U**3),beta*e(182)*U**3,beta*b(182)*U**3,p**9*q**718)]

def main():
    assert __debug__ and len(sys.argv)==2
    raw=Path(sys.argv[1]).read_bytes(); data=json.loads(raw)
    selected={'node_rates':data['node_rates'],'rounds':[{k:r[k] for k in ('z','s','v','p','q','J','bound')} for r in data['rounds'][:5]]}
    selected_digest=sha256(json.dumps(selected,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    rates={int(k):tuple(map(F,v)) for k,v in data['node_rates'].items()}
    assert set(rates)=={144,182,183,252,641}
    assert all(0<r<1 for pair in rates.values() for r in pair)
    assert ALPHA*(1+D*EPS)>1
    assert F(TABLE[0][1])>F('2.20') and F(TABLE[-1][1])>F('2.229206468135')
    out=[]
    for i,(J,tau) in enumerate(TABLE):
        row=data['rounds'][i]
        assert int(row['J'])==J and F(row['bound'])==F(tau)
        assert F(row['z'])==([F(2),F('2.20')]+[F(t[1]) for t in TABLE[1:]])[i]
        u=F(tau)*G; assert u.denominator==1; u=int(u)
        A=S*(2500*u)**1000; H=J*(5573*G)**1000; C=S*(2500*(u+1))**1000
        assert A<H<C
        assert H*10**30>A*(10**30+1) # relative growth slack >10^-30
        assert not H>C # incremented grid endpoint fails
        prices=[]
        for arity,a,b,c,h in cases(row,rates):
            r=h*(1+EPS)
            assert a>=ALPHA*r and a*r+b*c>r*r
            bad=h*(1+F(1,10**25)); assert a*bad+b*c<bad*bad
            margin=(a*r+b*c-r*r)/h**2 * 10**35
            prices.append({'arity':arity,'relative_price_margin_floor_1e35':margin.numerator//margin.denominator})
        out.append({'round':i,'A6_both_strict':True,'relative_growth_slack_gt_1e-30':True,'price_cases':prices})
    # Uniform entry bounds for real (unrounded) normalized main matrix.
    assert 3**1000<10**500
    assert 352**14*(4*2000**10)**14 < 10**1000
    assert F(1000001,1000000)**718<2
    assert max(J for J,_ in TABLE)<10**29
    # Tail gap >= 1/(2JS), divided by H=J/S gives >= 1/(2J^2)>10^-60.
    assert 2*max(J for J,_ in TABLE)**2<10**60
    # For B=10^1000: n>=10^6000 implies n gamma>=10^5940>=4 B^5.
    assert 10**940>4
    # n=10^6000*2^(E+2) gives (1/2)B^-5 2^-E n*10^-30>1.
    assert 2*10**970>1
    print(json.dumps({'scope':'source prices and A.6 only; source walk tests cited, not replayed','selected_fields_canonical_sha256':selected_digest,'inflated_price_controls_rejected':20,'incremented_grid_controls_rejected':5,'source_rounds':out,'common_chain_height':str(D),'relative_chain_slack':str(EPS),'initial_mass_factor':str(ALPHA),'seed_dimension_recurrence':'m0=3; d=10^40; E=(8*d+1)*m+3154*d; next=1000*10^6000*2^(E+2); repeat five times'},indent=2))
if __name__=='__main__': main()
