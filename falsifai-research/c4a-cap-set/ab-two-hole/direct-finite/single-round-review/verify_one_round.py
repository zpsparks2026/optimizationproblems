"""Minimal consumer of the frozen one-round certificate (not a trace generator).
Run: python3 -I -B verify_one_round.py coefficients.json
No third-party source table embedded; obtain the derived coefficients by the
pinned reconstruction in the parent direct-finite proof. This checks numeric
certificate inequalities only, not the source law, physical fibers, trace
semantics, human contributor review, native admission or Governor release.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

COEFF_SHA = '37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840'
Z = F('2.229')
T = F('2.2297185')
ETA = F(10661655, 33554432)
B = F(320731, 10**6)
C = 131
H = 3
Q = 10**22
G = 10**12
W = 10**8
E = C*C - 1
S = 1 + C*C + C**4
RHO = G + 10**7
PRICES = tuple(map(F, ('1.0039863924292', '1.0015593062833', '1.0070672748188', '1.0054853775003')))
X, O = map(F, ('161.66047314', '192.70212832'))
U = (10078330938906928591568, 10078187380532472761307, 10078150719478091149006, 10078369277386373585950)
J = (518686534612, 321898529998, 775477272549, 481448960372)


def require(condition, name):
    if not condition:
        raise ValueError(name)


def rate_certificate(price, x, b, u):
    a = Z*ETA*b*x/3
    w = Z*C*B/(3*b*x)
    r = F(u,Q)
    require(r>1 and a*r>=price**b, 'upper ratio')
    # P=L/r**E. Test P>1 and 1+S(P-1)>r by clearing denominators.
    L = a*w**C
    num = L.numerator*Q**E
    den = L.denominator*u**E
    require(num>den, 'cycle positivity')
    require(S*(num-den)*Q>(u-Q)*den, 'finite height')


def matrix_lower_certificate(cells, grid, target):
    # Only a lower certificate is needed: J_ij/G <= K_ij/target**994.
    # Use the exact fixed common denominator W^138; never compute rho.
    x,o=X*W,O*W
    require(x.denominator==1 and o.denominator==1, 'weight grid')
    x,o=int(x),int(o)
    scale=target**994 * W**138
    for cell,g in zip(cells,grid):
        coeffs=list(map(int,cell['admitted']))
        require(len(coeffs)==139 and all(k>=0 for k in coeffs), 'coefficient shape')
        # Homogeneous Horner: sum coeffs[i]*x**i*o**(138-i).
        mass=coeffs[-1]
        factor=o
        for k in reversed(coeffs[:-1]):
            mass=mass*x+k*factor
            factor*=o
        require(g>0 and G*mass*scale.denominator>=g*scale.numerator, 'entry lower bound')


def spectral_certificate(grid):
    a,b,c,d=grid
    require(all(j>0 for j in grid) and RHO>a and RHO>d, 'positive matrix')
    slack=b*c-(RHO-a)*(RHO-d)
    margins=(2*a-RHO,2*b*c-RHO*(RHO-a))
    require(slack>0 and min(margins)>=0, 'finite matrix transfer')
    return slack,margins


def parse_coefficients(raw):
    require(hashlib.sha256(raw).hexdigest()==COEFF_SHA, 'coefficient digest')
    cells=json.loads(raw)['cells']
    require([(c['in'],c['out']) for c in cells]==[(0,0),(0,1),(1,0),(1,1)], 'cell order')
    return cells


def rejected(action, label):
    try:
        action()
    except ValueError:
        return label
    raise RuntimeError('negative control accepted: '+label)


def main(raw):
    cells=parse_coefficients(raw)
    s,v,p,q=PRICES
    require(all(1<r<2 for r in PRICES), 'padding range')
    D=12+44*s
    N=48+2*D*v
    templates=((s,F(1,22),249),(v,1/D,637),(p,(4+4*Z)/N,141),(q,F(1,16),181))
    for (price,x,b),u in zip(templates,U):
        rate_certificate(price,x,b,u)
    require(X<N*p and O<64+128*q, 'physical price lower bounds')
    matrix_lower_certificate(cells,J,T)
    slack,margins=spectral_certificate(J)
    require(E*S==C**(2*H)-1, 'cycle exponent')
    loss_multiplier=(4*249+2*637+141+181)*C**(2*H)+1
    require(loss_multiplier==2592*C**6+1, 'uniform loss coefficient')
    controls=[]
    for (price,x,b),u in zip(templates,U):
        controls.append(rejected(lambda:rate_certificate(price,x,b,u-1), 'lowered upper ratio '+str(b)))
    for i in range(4):
        bad=list(J);bad[i]+=1
        controls.append(rejected(lambda:matrix_lower_certificate(cells,bad,T), 'overstated grid entry '+str(i)))
    controls.append(rejected(lambda:parse_coefficients(raw+b'\n'), 'changed coefficient bytes'))
    controls.append(rejected(lambda:matrix_lower_certificate(cells,J,F('2.2297200')), 'overstated target'))
    return {'scope':'one-row exact certificate consumer; source law, physical fibers and trace semantics still require complete review', 'seed_floor':str(Z),'target':str(T),'source_price_row':'Gu row with seed 2.229; target here is not Gu original row target', 'coefficient_sha256':COEFF_SHA,'four_rate_witnesses':list(map(str,U)), 'four_matrix_lower_witnesses':list(J),'matrix_slack':str(slack),'initial_vector_margins':list(map(str,margins)),'cycle_count':H,'cycle_exponent_sum':S,'uniform_loss_E_per_seed_dimension':loss_multiplier,'finite_macro_count':'100000*(E+2)','finite_width':'994*100000*(E+2)','negative_controls':controls,'source_or_human_or_native_verification_claimed':False}


if __name__=='__main__':
    print(json.dumps(main(Path(sys.argv[1]).read_bytes()),indent=2,sort_keys=True))
