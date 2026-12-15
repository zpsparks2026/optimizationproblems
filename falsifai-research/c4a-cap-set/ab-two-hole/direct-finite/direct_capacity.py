"""Exact independent direct-capacity transfer from Gu's printed rational rows.
No cone, tilted tails, or new numerical optimization. Requires pinned derived path coefficients.
"""
import hashlib,json,sys
from fractions import Fraction as F
from pathlib import Path

assert __debug__

ETA=F(10661655,33554432); B=F(320731,10**6); C=131; E=C*C-1
Q=10**22; W=10**8; G=10**12; H=3; S=sum(C**(2*i) for i in range(H)); SIGMA=G+G//100000
ROWS=[
 ('2','1.0035460262314','1.0013881008206','1.0057690398289','1.0048787153601','161.39369675','192.62447556','2.229'),
 ('2.229','1.0039863924292','1.0015593062833','1.0070672748188','1.0054853775003','161.66047314','192.70212832','2.2297185'),
 ('2.229709','1.0039876846115','1.0015598085901','1.0070711124520','1.0054871577980','161.66126071','192.70235619','2.2297192')]
COEFF_SHA='37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840'
def ceil(f): return -((-f.numerator)//f.denominator)
def floor(f): return f.numerator//f.denominator

def rate(z,R,x,b):
    a=z*ETA*b*x/3; w=z*C*B/(3*b*x)
    u=ceil(Q*R**b/a); rhs=a*w**C
    assert u>Q and F(u,Q)>=R**b/a
    left=pow(u,E)*rhs.denominator; right=pow(Q,E)*rhs.numerator
    finite=(right-left)*S*Q>(u-Q)*left
    return left<right,u,finite

def mat(cells,X,O):
    x=X*W;o=O*W;assert x.denominator==o.denominator==1
    x=int(x);o=int(o);xp=[x**i for i in range(139)];op=[o**i for i in range(139)]
    out=[]
    for c in cells:
        a=list(map(int,c['admitted']));assert len(a)==139 and all(k>=0 for k in a)
        direct=sum(k*xp[i]*op[138-i] for i,k in enumerate(a))
        # Homogeneous Horner in the opposite direction, no rational evaluation.
        h=a[-1]; fac=o
        for k in reversed(a[:-1]): h=h*x+k*fac;fac*=o
        assert direct==h and direct>0
        out.append(direct)
    return out

def spectral(M,t):
    # K=M/W^138. Test rho(K)>t^994 via strict determinant on normalized grid.
    T=t**994*W**138
    K=[floor(G*m/T) for m in M];a,b,c,d=K
    exact=T.numerator; den=T.denominator
    ea,eb,ec,ed=[m*den for m in M]
    margin=eb*ec-(exact-ea)*(exact-ed)
    compact=b*c-(G-a)*(G-d)
    assert all(k>0 for k in K) and 0<a<G and 0<d<G
    # Positive compact margin implies positive exact margin by monotonicity.
    assert not (compact>0 and margin<=0)
    slack=b*c-(SIGMA-a)*(SIGMA-d); initial=[2*a-SIGMA,2*b*c-SIGMA*(SIGMA-a)]
    return {'pass':compact>0,'matrix_grid':K,'det_margin':str(compact),'exact_sign':(margin>0)-(margin<0),'finite_slack_margin':str(slack),'finite_initial_margins':list(map(str,initial)),'finite_pass':slack>0 and all(v>=0 for v in initial)}

def main(path):
    raw=Path(path).read_bytes();assert hashlib.sha256(raw).hexdigest()==COEFF_SHA
    cells=json.loads(raw)['cells']; assert [(c['in'],c['out']) for c in cells]==[(0,0),(0,1),(1,0),(1,1)]
    rows=[]; previous=F(2); controls=0; m=1
    for index,row in enumerate(ROWS):
        z,s,v,p,q,X,O,t=map(F,row);assert z<=previous and 1<s<2 and 1<v<2 and 1<p<2 and 1<q<2
        D=12+44*s;N=48+2*D*v
        cert=[]
        for R,x,b in [(s,F(1,22),249),(v,1/D,637),(p,(4+4*z)/N,141),(q,F(1,16),181)]:
            ok,u,finite=rate(z,R,x,b);assert ok and finite
            bad,_,badfinite=rate(z,R+F(1,100000),x,b);assert not bad and not badfinite;controls+=1
            cert.append({'b':b,'upper_grid':str(u),'finite_height_pass':finite,'weighted_length':str(b*m*C**(2*H))})
        assert X<N*p and O<64+128*q
        M=mat(cells,X,O); cert2=spectral(M,t);assert cert2['pass'] and cert2['exact_sign']==1 and cert2['finite_pass']
        # Known overstatement controls; not candidates for publication.
        control_t=F('2.230') if index==0 else F('2.2297200')
        bad=spectral(M,control_t);assert not bad['pass'] and bad['exact_sign']==-1 and not bad['finite_pass'];controls+=1
        E_loss=m*(2592*C**(2*H)+1); n=100000*(E_loss+2); width=994*n
        rows.append({'seed_dimension':str(m),'uniform_loss_exponent':str(E_loss),'macro_count':str(n),'sufficient_dimension':str(width),'seed':row[0],'target':row[-1],'prices':list(row[1:5]),'physical_weights':list(row[5:7]),'rate_tests':cert,'outer':cert2,'overstatement_control':str(control_t),'overstatement_sign':bad['exact_sign']})
        previous=t; m=width
    # Shorter route can instead start from the published Lu or Qian seed >2.229.
    assert F('2.229206468135')>F(ROWS[1][0]);assert F('2.229671139787')>F(ROWS[1][0]);assert F(ROWS[1][-1])>F('2.229710563')
    return {'scope':'Exact direct Gu-rate arithmetic on pinned two-hole coefficients. Explicit finite-height transfer and source law/geometry required; not native or human verification.','coefficient_sha256':COEFF_SHA,'rate_grid':str(Q),'spectral_grid':str(G),'rows':rows,'rate_checks':12,'finite_height_checks':12,'cycles':H,'cycle_exponent_sum':str(S),'spectral_slack_checks':3,'outer_checks':3,'homogeneous_horner_matches':12,'negative_controls':controls,'binary_bootstrap_chain':['2',ROWS[0][-1],ROWS[1][-1],ROWS[2][-1]],'shorter_citation_route':'Lu or Qian >2.229; one direct round to 2.2297185'}
if __name__=='__main__': print(json.dumps(main(sys.argv[1]),indent=2,sort_keys=True))
