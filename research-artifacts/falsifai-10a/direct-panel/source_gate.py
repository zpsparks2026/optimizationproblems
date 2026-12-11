#!/usr/bin/env python3
"""Original Peng v1 certificate consistency -> exact inputs for direct_replay.mjs.
No third-party data bundled. Identity + arithmetic, not a numerical producer audit.
Synthetic fixture mode never emits a production input file.
"""
import argparse
import copy
import hashlib
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import subprocess
import tempfile

PINS = {
    'physical.json': (3929, '3077b5a8011868ff8a9200590bebb73cb41ad3ba10b09eb37860d5074c3b1653'),
    'certificate.json': (177677, '516cbce960f3349a589dcf3a6334e854d57f56832586075357863587f1e3a8e8'),
    'circle_bounds.json': (298708, 'bb6a7e7fb67fab1020b4d6dc0ac937f97f6040fca7a240d8cdff84cf93c78b71'),
}
BASE = 'https://arxiv.org/src/2610.24417v1/anc/'
FLOOR = F('0.88263349')
C4 = F(1006651833, 2048)
ERR_CEIL = F(1597802294094, 10**22)
REPLAY_SHA256 = 'b351ddd4b271c90585450c7c92c84e081691f54931be47519aa9d42e8a5935e4'
K = F('1.779706022902')
PI_UPPER = F('3.141592653589794')


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def pairs(items):
    out = {}
    for k, v in items:
        need(k not in out, 'duplicate JSON key: ' + k)
        out[k] = v
    return out


def decode(raw):
    def reject(token):
        raise ValueError('nonfinite JSON: ' + token)
    return json.loads(raw, object_pairs_hook=pairs, parse_float=Decimal,
                      parse_constant=reject)


def rational(v):
    need(type(v) in (int, str, Decimal), 'not an exact rational field')
    return F(v)


def pin(raw, expected):
    need(len(raw) == expected[0], 'file byte count mismatch')
    need(hashlib.sha256(raw).hexdigest() == expected[1], 'file hash mismatch')
    return decode(raw)


def validate(physical, cert, circle):
    powers = list(range(1, 82, 2))
    need(set(physical['P']) == {str(k) for k in powers}, 'P coverage')
    p = [rational(physical['P'][str(k)]) for k in powers]
    need(sum(map(abs, p)) == F(999999999999, 10**12), 'P mass')
    need(p[0] > 0 > p[1] and p[0] + 9*p[1] > 0, 'P cubic guard')
    rows = cert['coefficients']
    need(type(cert['degree']) is int and cert['degree'] == 403 and
         len(rows) == 404 and all(isinstance(row, list) and len(row) == 2 for row in rows), 'head coverage')
    iv = [tuple(map(rational, row)) for row in rows]
    need(all(a <= b for a, b in iv), 'reversed interval')
    need(all(row == (0, 0) for row in iv[::2]), 'head parity')
    err = rational(cert['head_analytic_error_upper'])
    need(0 < err < ERR_CEIL, 'head analytic allowance')
    head = iv[1][0] - sum(max(abs(a), abs(b)) for a, b in iv[3::2]) - err
    need(head == rational(cert['head_lower']) and head > FLOOR, 'head checksum/floor')
    tail = rational(cert['tail_upper'])
    need(tail == F(1, 10000) and head-tail == rational(cert['gamma_lower']), 'original gamma checksum')
    need(type(circle['panels']) is int and circle['panels'] == 2048, 'circle count')
    if 'fourth_derivative_upper' in circle:
        need('intervals' not in circle, 'ambiguous circle schema')
        balls = circle['fourth_derivative_upper']
    else:
        intervals = circle['intervals']
        need(all(type(row['index']) is int for row in intervals) and
             [row['index'] for row in intervals] == list(range(2048)), 'panel order')
        balls = [row['fourth_derivative_upper'] for row in intervals]
    need(isinstance(balls, list) and len(balls) == 2048, 'circle coverage')
    values = []
    for b in balls:
        need(set(b) == {'m','r','e'} and type(b['e']) is int, 'ball schema')
        m, r = rational(b['m']), rational(b['r'])
        need(r >= 0, 'negative radius')
        v = (m+r)*F(10)**b['e']
        need(v > 0, 'nonpositive derivative majorant')
        values.append(v)
    q4 = sum(v*v for v in values)/2048
    need(q4 == rational(cert['Q4_upper']) and q4 <= C4*C4, 'circle Q4 checksum/ceiling')
    # Ceil to integers: no truncation and no dependence on Uyar's 48 grouping values.
    caps = [-(-v.numerator//v.denominator) for v in values[:768]]
    need(all(F(c-1) < v <= c for c,v in zip(caps, values[:768])), 'panel ceiling')
    return {'p': list(map(str, p)), 'head': str(head), 'caps': list(map(str, caps))}, {
        'head_rows': 404, 'circle_rows': 2048, 'direct_near_caps': 768,
        'Q4_checksum': True, 'head_checksum': True, 'original_gamma_checksum': True}


def self_test():
    p = {str(k): '0' for k in range(1,82,2)}
    p.update({'1':'0.989999999999','3':'-0.01'})
    err = F(1,10**10)
    head = F(9,10)
    rows = [['0','0'] for _ in range(404)]
    rows[1] = [str(head+err)]*2
    v=F(31,3)
    cert={'degree':403,'coefficients':rows,'head_analytic_error_upper':str(err),
          'head_lower':str(head),'tail_upper':'1/10000','gamma_lower':str(head-F(1,10000)),
          'Q4_upper':str(v*v)}
    ball={'m':'10','r':'1/3','e':0}
    circle={'panels':2048,'fourth_derivative_upper':[dict(ball) for _ in range(2048)]}
    args=({'P':p},cert,circle)
    out, checks=validate(*args)
    need(out['caps']==['11']*768, 'fractional-radius outward ceiling')
    idx={'panels':2048,'intervals':[{'index':i,'fourth_derivative_upper':dict(ball)} for i in range(2048)]}
    need(validate(args[0],cert,idx)[0]==out,'alternate indexed schema')
    mutations=[
        (0,lambda x:x['P'].pop('81')),
        (0,lambda x:x['P'].__setitem__('1','0.98')),
        (1,lambda x:x.__setitem__('degree',402)),
        (1,lambda x:x['coefficients'].__setitem__(2,['1','1'])),
        (1,lambda x:x['coefficients'].__setitem__(3,['1','0'])),
        (1,lambda x:x.__setitem__('head_analytic_error_upper','0')),
        (1,lambda x:x.__setitem__('head_lower','0.91')),
        (1,lambda x:x.__setitem__('gamma_lower','0.8998')),
        (1,lambda x:x.__setitem__('Q4_upper','1')),
        (2,lambda x:x['fourth_derivative_upper'].pop()),
        (2,lambda x:x['fourth_derivative_upper'][0].__setitem__('r','-1')),
        (2,lambda x:x['fourth_derivative_upper'][0].__setitem__('e',True)),
        (2,lambda x:x['fourth_derivative_upper'][2047].__setitem__('m','11')),
        (2,lambda x:x.__setitem__('intervals',[])),
    ]
    rejected=0
    for at, mut in mutations:
        a=copy.deepcopy(args);mut(a[at])
        try: validate(*a)
        except ValueError: rejected+=1
        else: raise AssertionError('accepted mutation '+str(at))
    idx['intervals'][3]['index']=2
    try: validate(args[0],cert,idx)
    except ValueError: rejected+=1
    else: raise AssertionError('accepted duplicate index')
    raw=b'{"x":0.125}'
    key=(len(raw),hashlib.sha256(raw).hexdigest())
    need(rational(pin(raw,key)['x'])==F(1,8),'exact decimal parse')
    for bad, expected in [(raw+b'\n',key),(b'{"x":0.126}',key),
                         (b'{"x":1,"x":2}',None),(b'{"x":NaN}',None)]:
        try: pin(bad,expected or (len(bad),hashlib.sha256(bad).hexdigest()))
        except ValueError: rejected+=1
        else: raise AssertionError('accepted bad bytes')
    print(json.dumps({'scope':'synthetic fixtures, not original Peng files',
                      'valid_schema_cases':2,'rejected_controls':rejected,**checks},indent=2))


def verify_result(data, result):
    need(result['original_panel_weights']==768 and result['telescope_groups']==48 and
         result['far_panels']==400, 'direct replay coverage')
    near, far, energy = (rational(result[k]) for k in ('near_out','far_out','energy'))
    need(near > 0 and far > 0 and energy > 0, 'nonpositive tail data')
    s4 = sum(F(1,n**8) for n in range(405,604,2)) + F(1,14*604**7)
    need(energy*s4 <= near*near, 'near arithmetic cross-check')
    need(0 < rational(result['far_sq']) <= far*far, 'far arithmetic cross-check')
    gamma = rational(data['head'])-near-far
    slack = 2*K*gamma-PI_UPPER
    need(gamma > 0 and slack > 0 and gamma == rational(result['gamma']) and
         slack == rational(result['slack']), 'frozen endpoint cross-check')


def run_replay(data, replay_path):
    # Pin the actual checker bytes, and execute a fresh private copy, never an arbitrary path.
    raw = replay_path.read_bytes()
    need(hashlib.sha256(raw).hexdigest() == REPLAY_SHA256, 'replay source hash mismatch')
    with tempfile.TemporaryDirectory(prefix='tao10a-') as td:
        tmp=Path(td)/'gate_input.json'
        script=Path(td)/'direct_replay.mjs'
        tmp.write_text(json.dumps(data),encoding='utf-8')
        script.write_bytes(raw)
        r=subprocess.run(['node',str(script),str(tmp)],check=True,text=True,capture_output=True,timeout=300)
    result=json.loads(r.stdout)
    verify_result(data,result)
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--self-test',action='store_true')
    ap.add_argument('--peng-dir',type=Path)
    ap.add_argument('--replay',type=Path,default=Path(__file__).with_name('direct_replay.mjs'))
    ns=ap.parse_args()
    if ns.self_test:
        self_test();return
    if ns.peng_dir is None: ap.error('--peng-dir is required')
    objs=[pin((ns.peng_dir/name).read_bytes(),expected) for name,expected in PINS.items()]
    data, checks=validate(*objs)
    result=run_replay(data,ns.replay)
    print(json.dumps({'scope':'original-source hash and exact arithmetic; producer validity and native certification separate',
                      'source_sha256':{n:p[1] for n,p in PINS.items()},'replay_sha256':REPLAY_SHA256,**checks,'direct_replay':result},indent=2))


if __name__=='__main__': main()
