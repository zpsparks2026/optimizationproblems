"""Fail-closed launcher for the pinned S101 ordinary replay; no native receipt.
Run only on the existing authorized host after actual reservation reconciliation.
The original source is acquired by link; never bundle or publish raw source/output.
"""
import argparse, hashlib, json, os, pathlib, re, subprocess, sys, tempfile
from fractions import Fraction as F

SOURCE_SHA = 'c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2'
SOURCE_BLOB = '7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc'
DRIVER_BLOB = '1b6c6f07ce8627c182d4437676ea4f1f7a246885'
PREPARE_BLOB = '7556c0a98030c8a340350b2c9ee3abb1aed18988'
MOMENT_BLOB = '76638d9d761ecfa3efa9327721281aeb5c216cd2'
ROOT_BLOB = '5ac6324bedd8d363db836c84ff88ed49a77c7d47'
SLACK = F('15581146445850529313047/51933253570000000000000000000000')
FINITE = F('5235411523793664306641/111210000000000000000000000000000')

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(b): return hashlib.sha256(b).hexdigest()
def blob(b): return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()

def clean_env(env):
    # The already-authorized host/toolchain and PATH remain trusted.
    keep = {'PATH', 'HOME', 'LANG', 'LC_ALL', 'LC_CTYPE', 'TZ', 'TMPDIR', 'SYSTEMROOT'}
    return {k:v for k,v in env.items() if k in keep}

def strict_json(raw):
    def unique(pairs):
        result = {}
        for key, val in pairs:
            require(key not in result, 'duplicate JSON key: '+key)
            result[key] = val
        return result
    def invalid(token): raise ValueError('nonfinite JSON: '+token)
    return json.loads(raw, object_pairs_hook=unique, parse_constant=invalid)

def pinned(b, git_id, sha_id=None):
    require(blob(b)==git_id and (sha_id is None or sha(b)==sha_id), 'input identity mismatch: '+git_id)
    return b

def check_moment(q):
    for name in ('sixth','V','L','gap'):
        x=q[name]
        require(x.get('pass') is True and type(x.get('sturm_roots')) is int and x['sturm_roots']==0, 'moment gate: '+name)
        require(F(x['min_bernstein'])>0, 'moment positivity: '+name)
    x=q['controls']
    require(F(x['sixth_gap'])<0 and F(x['rho_gap'])<0 and x.get('two_point_roots_positive_and_bracket_1') is True, 'moment red controls')
    require(q.get('identities')=='sextic expansion, sharp moment expression, old/new transfer differences, weighted square completion', 'moment identities scope')

def check_status(q, execute):
    require(q.get('candidate')=='1400951/1000000' and q.get('sourceSha256')==SOURCE_SHA, 'candidate/source')
    require(q.get('counts')=={'prices':1866,'integrations':864}, 'scope counts')
    require(F(q['scalarSlack'])==SLACK and F(q['finiteSlack'])==FINITE, 'slack scope')
    require(q.get('kernelCertified') is False and 'nativeReceipt' in q and q['nativeReceipt'] is None and 'governor' in q and q['governor'] is None, 'assurance scope')
    h=q.get('planSha256')
    require(isinstance(h,str) and len(h)==64 and all(c in '0123456789abcdef' for c in h), 'plan digest')
    require(q.get('physicalReplay') is execute and q.get('wickReplay') is execute, 'replay flags')
    if execute:
        require(q.get('state')=='COMPOSED_CONVENTIONAL_NUMERICAL_REPLAY_PASS' and q.get('pricesChecked')==1866 and q.get('integrationsChecked')==864, 'physical replay gate')
    else:
        require(q.get('state')=='PREFLIGHT_PASS', 'preflight gate')

def expected_roots(raw):
    keys=strict_json(raw)['result']['selection']['selection']
    require(type(keys) is list and all(type(k) is str and re.fullmatch(r'[0-9]+/[0-9]+/[0-9]+',k) for k in keys), 'root syntax')
    require(len(keys)==len(set(keys))==1866, 'root count')
    rows={}
    for k in keys:
        g,j,p=map(int,k.split('/'))
        require(k==f'{g}/{j}/{p}' and 0<=g<10 and g!=8 and 0<=p<28 and 0<=j<200, 'root scope')
        rows.setdefault(g,set()).add(j)
    require(sum(map(len,rows.values()))==864 and len({int(k.split('/')[2]) for k in keys})==22, 'row/profile count')
    return set(keys),rows

def readback(child, keys, rows):
    got=strict_json((child/'checked-keys.json').read_bytes())
    require(type(got) is list and len(got)==len(set(got))==1866 and set(got)==keys, 'exact checked root set')
    files={f.name for f in child.glob('group-*.json')}
    require(files=={f'group-{g:02}.json' for g in rows}, 'exact physical group files')
    evidence={}
    for g, indices in sorted(rows.items()):
        name=f'group-{g:02}.json'; b=(child/name).read_bytes(); q=strict_json(b)
        require(q.get('group')==g and q.get('indices')==sorted(indices), 'physical row identity: '+name)
        require(type(q.get('raw')) is list and len(q['raw'])==len(indices), 'physical row count: '+name)
        for line in q['raw']:
            vals=list(map(int,line.split()))
            require(len(vals)==254 and all(x>=0 for x in vals[1::2]), 'physical interval shape: '+name)
        h=q.get('engineInputSha256')
        require(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) is not None, 'physical input hash: '+name)
        require(type(q.get('tail')) is list and len(q['tail'])==7 and all(F(x)>=0 for x in q['tail']), 'physical tail shape: '+name)
        evidence[name]=sha(b)
    return evidence

def snapshot(dst, payloads):
    result={}
    for name, b in payloads.items():
        p=dst/name
        with p.open('xb') as f: f.write(b)
        p.chmod(0o400)
        result[name]=sha(b)
    return result

def intact(dst, digests):
    for name,h in digests.items():
        require(sha((dst/name).read_bytes())==h, 'snapshot changed: '+name)

def run(args):
    require(__debug__ and sys.flags.isolated==1, 'run with python3 -I -B (no optimization)')
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False,mode=0o700)
    def report(**q):
        t=out/'launcher-status.tmp'; t.write_text(json.dumps(q,indent=2)+'\n'); t.replace(out/'launcher-status.json')
    report(state='ACTIVE',nativeReceipt=None,governor=None)
    try:
        env=clean_env(os.environ)
        d=args.s101.resolve()
        src=pinned(args.source.read_bytes(),SOURCE_BLOB,SOURCE_SHA)
        driver=pinned((d/'verify-reduced.py').read_bytes(),DRIVER_BLOB)
        prepare=pinned((d/'prepare-reduced.mjs').read_bytes(),PREPARE_BLOB)
        priv,pub=args.private_clone.resolve(),args.public_clone.resolve()
        with tempfile.TemporaryDirectory(prefix='10b-s108-',dir=out) as td:
            work=pathlib.Path(td)
            m=subprocess.run(['git','-C',str(pub),'cat-file','blob',MOMENT_BLOB],env=env,cwd=work,check=True,capture_output=True).stdout
            moment=pinned(m,MOMENT_BLOB)
            root=subprocess.run(['git','-C',str(priv),'cat-file','blob',ROOT_BLOB],env=env,cwd=work,check=True,capture_output=True).stdout
            root=pinned(root,ROOT_BLOB); keys,rows=expected_roots(root)
            dig=snapshot(work,{'source.py':src,'verify-reduced.py':driver,'prepare-reduced.mjs':prepare,'moment_transfer.py':moment,'roots.json':root})
            cmd=[sys.executable,'-I','-B',str(work/'moment_transfer.py')]
            m=subprocess.run(cmd,cwd=work,env=env,check=True,capture_output=True).stdout
            check_moment(strict_json(m)); intact(work,dig)
            (out/'moment-precheck.json').write_bytes(m)
            child=out/'s101-replay'
            cmd=[sys.executable,'-I','-B',str(work/'verify-reduced.py'),'--source',str(work/'source.py'),'--private-clone',str(priv),'--public-clone',str(pub),'--out',str(child),'--execute' if args.execute else '--preflight']
            with (out/'child.stdout').open('xb') as so,(out/'child.stderr').open('xb') as se:
                subprocess.run(cmd,cwd=work,env=env,check=True,stdout=so,stderr=se)
            intact(work,dig)
            q=strict_json((child/'status.json').read_bytes()); check_status(q,args.execute)
            pinned((child/'pinned-source.py').read_bytes(),SOURCE_BLOB,SOURCE_SHA)
            physicalEvidence={}
            if args.execute:
                pinned((child/'moment_transfer.py').read_bytes(),MOMENT_BLOB)
                check_moment(strict_json((child/'moment-results.json').read_bytes()))
                physicalEvidence=readback(child,keys,rows)
            intact(work,dig)
            report(state='HARDENED_NUMERICAL_REPLAY_PASS' if args.execute else 'HARDENED_PREFLIGHT_PASS',candidate=q['candidate'],sourceSha256=SOURCE_SHA,planSha256=q['planSha256'],snapshotSha256=dig,physicalEvidenceSha256=physicalEvidence,physicalReplay=args.execute,wickReplay=args.execute,momentPrecheck=True,kernelCertified=False,nativeReceipt=None,governor=None,scope='ordinary numerical components only; analytic theorem and human review separate')
    except BaseException as e:
        report(state='FAILED',error=repr(e),nativeReceipt=None,governor=None,physicalReplayComplete=False)
        raise

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('source','s101','private-clone','public-clone','out'): p.add_argument('--'+k,type=pathlib.Path,required=True)
    m=p.add_mutually_exclusive_group(required=True); m.add_argument('--preflight',action='store_true'); m.add_argument('--execute',action='store_true')
    run(p.parse_args())

if __name__=='__main__': main()
