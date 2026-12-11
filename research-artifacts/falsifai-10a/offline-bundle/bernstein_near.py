#!/usr/bin/env python3
"""Independent positive Bernstein-basis near-energy check (not an enclosure producer)."""
import hashlib
import json
import sys
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path

GATE_BLOB = '9420e0247d760b1b8afef48d1e40f041417590c6'
RESULT_BLOB = 'c551ecc298954b331a662ed82a7ce06c9b974936'

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def read_pinned(path, expected):
    raw = Path(path).read_bytes()
    got = hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest()
    require(got == expected, 'Git blob identity: ' + str(path))
    return json.loads(raw)

def weights():
    # C(t) = sum_{i=0}^{11} B_{i,23}(t). Square it in Bernstein basis.
    b = [sum(comb(23,i)*comb(23,j-i) for i in range(12) if 0 <= j-i <= 11) for j in range(23)]
    L = lcm(*(comb(46,j) for j in range(23)))
    coeff = [comb(47,k)*sum(b[j]*(L//comb(46,j)) for j in range(min(k,23))) for k in range(48)]
    m = 320
    D = 47*L*m**47
    def A(i):
        return sum(c*i**k*(m-i)**(47-k) for k,c in enumerate(coeff))
    a = [A(i) for i in range(m+1)]
    w = [D]*448 + [320*(y-x) for x,y in zip(a,a[1:])]
    require(len(w)==768 and all(0 < x <= D for x in w), 'weight range')
    require(all(x>=y for x,y in zip(w,w[1:])), 'weight order')
    return w, 2048*D

def evaluate(caps, expected_energy=None):
    require(len(caps)==768 and all(type(x) is int and x>0 for x in caps), 'positive 768 caps')
    w,D = weights()
    E = Q(sum(x*c*c for x,c in zip(w,caps)),D)
    if expected_energy is not None:
        require(E==Q(expected_energy), 'independent near energy mismatch')
    S4 = sum((Q(1,(405+2*j)**8) for j in range(100)),Q(0)) + Q(1,14*604**7)
    near = Q(1707258229,10**14)
    require(E*S4 < near**2, 'near bound')
    return {'energy':str(E),'weight_sum':str(Q(sum(w),D)), 'panels':len(w), 'transition_panels':320,'common_denominator_bits':D.bit_length(),'near_bound':str(near), 'scope':'Independent exact integration of supplied panel ceilings only.'}

def main():
    root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
    gate=read_pinned(root/'fresh-panel/gate_input.json',GATE_BLOB)
    old=read_pinned(root/'fresh-panel/results.json',RESULT_BLOB)['result']
    require(all(isinstance(x,str) and x.isascii() and x.isdigit() for x in gate['caps']), 'integer cap encoding')
    print(json.dumps(evaluate(list(map(int,gate['caps'])),old['energy']),indent=2))
if __name__ == '__main__':
    main()
