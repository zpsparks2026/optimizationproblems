"""Source-linked Gu/Du exact dyadic panel evidence exporter. No physical replay in selftest."""
import argparse, hashlib, json, math, pathlib, sys, types
from fractions import Fraction as F

PINS = {
    'verify_c10a.py': 'cb290404ada6b733af3f0400b3331622a799d74e',
    'certificate/cert_exact.json': 'd004678ec512416f44a7a30973feeaa608a63425',
    'certificate/c10a_v2_physical.json': '047483ec8440c8ce7e9f420874a43bdddf065df3',
    'certificate/c10a_v2_tail.json': '958268fddb917f442a15c5e589ab45ce04d1d169',
}
N = 4096
CAPS = (828603, 827744, 825076, 824519)
ANCHOR = '        tot_sq += maj * maj\n'
HOOK = '        _exact_panel_capture(k, maj.upper(), stored_exact_ub)\n'
GUARD = 'require(bool(maj.upper() <= stored_ub_lo), f"Panel {k} upper bound exceeded exact stored Tier-1 endpoint")'
FINAL = 'C4_spec = arb(str(Q(spec["parameters"]["C4"])))'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def blob(b):
    return hashlib.sha1(b'blob ' + str(len(b)).encode() + b'\0' + b).hexdigest()


def strict_json(s):
    def pairs(p):
        d = {}
        for k, v in p:
            require(k not in d, 'duplicate key')
            d[k] = v
        return d
    def bad(s):
        raise ValueError('non-finite JSON')
    return json.loads(s, object_pairs_hook=pairs, parse_constant=bad)


def read_pins(base):
    b = {p: (base / p).read_bytes() for p in PINS}
    for p, s in PINS.items():
        require(blob(b[p]) == s, 'source mismatch: ' + p)
    return b


def dyadic(row):
    require(type(row) is list and len(row) == 3, 'row structure')
    k, m, e = row
    require(type(k) is int and type(m) is str and type(e) is int, 'row types')
    require(0 <= k < N and 0 <= len(m) <= 200 and -10000 <= e <= 10000, 'row limits')
    require(m.isascii() and m.isdigit() and str(int(m)) == m, 'canonical nonnegative mantissa')
    return k, F(int(m)) * F(2)**e


def summarize(rows, parents, aggregate=False):
    require(type(rows) is list and len(rows) == N and len(parents) == N//2, 'partition size')
    total = F(0)
    excess = 0
    for index, row in enumerate(rows):
        k, u = dyadic(row)
        require(k == index, 'panel index missing/duplicate/out of order')
        require(u >= 0, 'negative child')
        if u > parents[k//2]:
            excess += 1
            require(aggregate, 'child exceeds parent')
        total += u*u
    mean = total/N
    scale = 10**12
    t = mean.numerator * scale**2
    d = mean.denominator
    q = math.isqrt(t//d)
    require(q*q*d <= t < (q+1)**2*d, 'sqrt guard')
    upper = q + (q*q*d != t)
    return {'count':N, 'mean_square':str(mean), 'rms_up_1e12':str(upper),
            'parent_exceedances':excess, 'passes':{str(c):mean <= c*c for c in CAPS}}


def parents_from(tail):
    rows = tail['intervals']
    require(tail['panels'] == N//2 and [r['interval'] for r in rows] == list(range(N//2)), 'parent partition')
    def decode(b):
        m, r, e = (int(b[k]) for k in ('m','r','e'))
        require(r >= 0 and -10000 <= e <= 10000, 'parent ball')
        v = F(m+r)*F(10)**e
        require(v >= 0, 'negative parent')
        return v
    return [decode(row['fourth_derivative_upper']) for row in rows]


def instrument(source, aggregate=False):
    start = source.index('def verify_flint320_tail(')
    end = source.index('\ndef run_negative_controls(', start)
    require(source.count(ANCHOR) == 1 and source[start:end].count(ANCHOR) == 1, 'instrumentation anchor')
    require(source.count(GUARD) == 1 and source[start:end].count(GUARD) == 1, 'parent guard anchor')
    if aggregate:
        require(source.count(FINAL) == 1 and source[start:end].count(FINAL) == 1, 'RMS guard anchor')
        source = source.replace(GUARD, 'require(bool(maj.upper() >= 0), f"Panel {k} negative upper endpoint")', 1)
        source = source.replace(FINAL, 'C4_spec = arb(828603)', 1)
    return source.replace(ANCHOR, HOOK+ANCHOR, 1)


def produce(base, out, aggregate=False):
    b = read_pins(base)
    src = b['verify_c10a.py'].decode('utf8')
    patched = instrument(src, aggregate)
    spec, phys, tail = [strict_json(b['certificate/'+p+'.json']) for p in ('cert_exact','c10a_v2_physical','c10a_v2_tail')]
    parents = parents_from(tail)
    child = dict(tail, panels=N, intervals=[dict(r, interval=2*i+j) for i,r in enumerate(tail['intervals']) for j in (0,1)])
    rows = []
    def capture(k, up, parent):
        m,e = map(int,up.man_exp())
        row = [k,str(m),e]
        _,u = dyadic(row)
        require(k == len(rows) and F(parent) == parents[k//2], 'capture mismatch')
        require(aggregate or u <= F(parent), 'child exceeds parent')
        rows.append(row)
    mod = types.ModuleType('du_exact_panel_export')
    mod.__file__ = str(base/'verify_c10a.py')
    mod._exact_panel_capture = capture
    sys.modules[mod.__name__] = mod
    exec(compile(patched,mod.__file__,'exec'),mod.__dict__)
    mod.verify_flint320_tail(spec,phys,child,prec=320,workers=1)
    result = summarize(rows,parents,aggregate)
    require(result['passes']['828603'],'exact fallback cap failed')
    import flint
    transcript = {'schema':'exact-panel-export-v1','pins':PINS,'patched_sha256':hashlib.sha256(patched.encode()).hexdigest(),
                  'aggregate':aggregate,'flint_version':str(flint.__version__),'python_version':sys.version,'prec':320,'workers':1,'rows':rows,'summary':result,
                  'scope':'arithmetic transcript; independently authenticated execution needed; no native receipt'}
    tmp = out.with_name(out.name+'.tmp')
    with tmp.open('x', encoding='utf8') as f:
        json.dump(transcript,f,indent=2);f.write('\n')
    tmp.replace(out)
    return result


def check(base, transcript):
    b=read_pins(base)
    d=strict_json(transcript.read_bytes())
    require(d['schema']=='exact-panel-export-v1' and d['pins']==PINS and d['prec']==320 and d['workers']==1,'transcript profile')
    require(type(d['aggregate']) is bool, 'aggregate mode')
    patched=instrument(b['verify_c10a.py'].decode('utf8'),d['aggregate'])
    require(d['patched_sha256']==hashlib.sha256(patched.encode()).hexdigest(),'instrumented source digest')
    result=summarize(d['rows'],parents_from(strict_json(b['certificate/c10a_v2_tail.json'])),d['aggregate'])
    require(result['passes']['828603'],'exact fallback cap failed')
    require(result==d['summary'],'summary mismatch')
    return result


def selftest():
    p=[F(10**6)]*(N//2)
    rows=[[k,'824519',0] for k in range(N)]
    s=summarize(rows,p)
    require(all(s['passes'].values()) and s['rms_up_1e12']==str(824519*10**12),'exact threshold')
    rows[-1]=[N-1,'1649039',-1]
    require(not summarize(rows,p)['passes']['824519'],'half-unit boundary')
    rows=[[k,'1',-3] for k in range(N)]
    require(summarize(rows,p)['mean_square']=='1/64','fraction square')
    controls=[]
    for name,bad in [('missing',rows[:-1]),('duplicate',rows[:-1]+[rows[0]]),('negative',rows[:-1]+[[N-1,'-1',0]]),('parent exceed',rows[:-1]+[[N-1,'1000001',0]]),('noncanonical',rows[:-1]+[[N-1,'01',0]]),('bad exponent',rows[:-1]+[[N-1,'1',10001]])]:
        try:summarize(bad,p)
        except ValueError:controls.append(name)
        else:raise ValueError('bad control accepted: '+name)
    mock='def verify_flint320_tail():\n        require(bool(maj.upper() <= stored_ub_lo), f"Panel {k} upper bound exceeded exact stored Tier-1 endpoint")\n'+ANCHOR+'\ndef run_negative_controls():\n    pass\n'
    require(instrument(mock).count(HOOK)==1,'hook fixture')
    for bad in (mock.replace(ANCHOR,''),mock+ANCHOR,mock.replace('endpoint','other')):
        try:instrument(bad)
        except ValueError:controls.append('anchor mutation')
        else:raise ValueError('bad source accepted')
    # In aggregate mode a single parent exceedance is safe if the exact global cap holds.
    tiny_parents=[F(1,16)]*(N//2)
    ag=summarize(rows,tiny_parents,True)
    require(ag['parent_exceedances']==N and ag['mean_square']=='1/64','aggregate exact square')
    require(instrument(mock.replace(ANCHOR,ANCHOR+'    '+FINAL+'\n'),True).count('C4_spec = arb(828603)')==1,'aggregate patch fixture')
    return {'positive_checks':6,'negative_controls':controls,'physical_replay':False}


if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('mode',choices=['selftest','produce','check']);ap.add_argument('base',nargs='?',type=pathlib.Path);ap.add_argument('transcript',nargs='?',type=pathlib.Path);ap.add_argument('--aggregate',action='store_true');a=ap.parse_args()
    if a.mode=='selftest': result=selftest()
    else:
        require(a.base is not None and a.transcript is not None,'base and transcript required')
        result=produce(a.base,a.transcript,a.aggregate) if a.mode=='produce' else check(a.base,a.transcript)
    print(json.dumps(result,indent=2))
