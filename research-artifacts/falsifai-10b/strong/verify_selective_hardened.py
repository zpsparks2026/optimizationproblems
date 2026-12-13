"""S113 source-pinned wrapper for strong 4378/3125 conditional bound.
No admission or authority to overlap actual reserved jobs. Trusted host/toolchain.
"""
import argparse, hashlib, json, os, pathlib, re, subprocess, sys, tempfile
from fractions import Fraction as F

PINS = {
    'verify-selective.py': '167fa5a9d4b36522fa6dcb60629039af967383d8',
    'prepare.mjs': '60829bb476cef371465a735f5a78036b9256300b',
    'build-plan.mjs': '68ddb6d12a9bd5cff42e01b8feb73c9776e67df3',
    'PINS.json': '9351fd99038f43df9f9eaf535baa2086ea30ddf4',
}
HELPER = '7fd52b239ee7c09769f6bbdb6502a10c272d1870'
SOURCE = '7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc'
SOURCE_SHA = 'c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2'
MOMENT = '76638d9d761ecfa3efa9327721281aeb5c216cd2'
TARGET = F(4378,3125)
SLACK = F('445731151101451/21890000000000000000000000')
COUNTS = {'prices':2523,'integrations':956,'increases':7,'decreases':2,'omittedPriceUses':650}
DONORS = {'7/87/13':(8,88,F('0.948549041086')), '7/91/26':(9,91,F('0.913245417659'))}

def require(ok,msg):
    if not ok: raise ValueError(msg)

def sha(b): return hashlib.sha256(b).hexdigest()
def blob(b): return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def pinned(b,h):
    require(blob(b)==h,'blob identity: '+h)
    return b

def plan_scope(plan):
    require(plan['schema']=='falsifai.10b.selective-conventional-plan.v1' and plan['candidate']=='4378/3125','plan scope')
    require(plan['sourceSha256']==SOURCE_SHA and F(plan['minStrictSlack'])==SLACK and plan['counts']==COUNTS,'plan constants')
    keys=set(); rows={}; donors={}; increases=0
    for r in plan['rows']:
        g,i,p,w,j=(r[k] for k in ('group','index','profile','weightGroup','weightIndex'))
        require(all(type(x) is int for x in (g,i,p,w,j)) and 0<=g<10 and 0<=w<10 and 0<=p<28 and 0<=i<200 and 0<=j<200,'locator')
        key=r['key']
        require(key==f'{g}/{i}/{p}' and key not in keys,'root identity')
        keys.add(key); rows.setdefault(w,set()).add(j)
        cap,old,scale,oscale=map(F,(r['cap'],r['originalCap'],r['scale'],r['originalScale']))
        require(F(1,4)<=scale<=4 and F(1,4)<=oscale<=4,'scale')
        if r['route']=='donor':
            require(cap<old and key in DONORS and (w,j,scale)==DONORS[key],'donor identity')
            donors[key]=(w,j,scale)
        else:
            require(r['route']=='original' and cap>=old and (w,j,scale)==(g,i,oscale),'original identity')
            increases+=int(cap>old)
    require(len(keys)==2523 and sum(map(len,rows.values()))==956 and donors==DONORS and increases==7,'coverage')
    return keys,rows

def status_scope(q,plan_digest,execute):
    require(q['candidate']=='4378/3125' and q['sourceSha256']==SOURCE_SHA and q['planSha256']==plan_digest and q['counts']==COUNTS,'status binding')
    upper=1/TARGET-SLACK
    require(F(q['minStrictSlack'])==SLACK and F(q['scalarUpper'])==upper and F(q['strictReciprocalGap'])==1/upper-TARGET>0,'exact transfer')
    require(q['kernelCertified'] is False and q['nativeReceipt'] is None and q['governor'] is None,'scope')
    require(q['physicalReplay'] is execute and q['wickReplay'] is execute,'replay flags')
    require(q['state']==('COMPOSED_CONVENTIONAL_NUMERICAL_REPLAY_PASS' if execute else 'PREFLIGHT_PASS'),'state')
    if execute:
        require(q['pricesChecked']==2523 and q['integrationsChecked']==956,'result counts')

def readback(child,keys,rows,parse):
    got=parse((child/'checked-keys.json').read_bytes())
    require(type(got) is list and len(got)==len(set(got))==2523 and set(got)==keys,'checked root identity')
    require({f.name for f in child.glob('group-*.json')}=={f'group-{g:02}.json' for g in rows},'group set')
    evidence={}
    for g,indices in sorted(rows.items()):
        name=f'group-{g:02}.json'; raw=(child/name).read_bytes(); q=parse(raw)
        require(type(q['group']) is int and q['group']==g and q['indices']==sorted(indices),'physical row identity')
        require(type(q['raw']) is list and len(q['raw'])==len(indices),'physical row count')
        for line in q['raw']:
            v=list(map(int,line.split()))
            require(len(v)==254 and all(x>=0 for x in v[1::2]),'interval shape')
        require(type(q['engineInputSha256']) is str and re.fullmatch('[0-9a-f]{64}',q['engineInputSha256']) is not None,'engine digest')
        require(type(q['tail']) is list and len(q['tail'])==7 and all(F(x)>=0 for x in q['tail']),'tail shape')
        evidence[name]=sha(raw)
    return evidence

def run(a):
    require(__debug__ and sys.flags.isolated==1,'use python3 -I -B, never -O')
    out=a.out.resolve(); out.mkdir(parents=True,exist_ok=False,mode=0o700)
    def report(**q):
        t=out/'launcher-status.tmp'; t.write_text(json.dumps(q,indent=2)+'\n'); t.replace(out/'launcher-status.json')
    report(state='ACTIVE',nativeReceipt=None,governor=None)
    try:
        h=pinned(a.helper.read_bytes(),HELPER)
        ns={'__name__':'pinned_s108_helpers'}; exec(compile(h,'<pinned-s108-helpers>','exec'),ns)
        parse=ns['strict_json']; env=ns['clean_env'](os.environ)
        src=pinned(a.source.read_bytes(),SOURCE)
        require(sha(src)==SOURCE_SHA,'source sha256')
        payload={name:pinned((a.driver_dir/name).read_bytes(),pin) for name,pin in PINS.items()}
        priv,pub=a.private_clone.resolve(),a.public_clone.resolve()
        with tempfile.TemporaryDirectory(prefix='10b-s113-',dir=out) as td:
            w=pathlib.Path(td)
            moment=pinned(subprocess.run(['git','-C',str(pub),'cat-file','blob',MOMENT],cwd=w,env=env,check=True,capture_output=True).stdout,MOMENT)
            payload.update({'source.py':src,'moment_transfer.py':moment,'s108-helper.py':h})
            dig=ns['snapshot'](w,payload)
            raw=subprocess.run(['node',str(w/'prepare.mjs'),str(w/'source.py'),str(priv),str(pub)],cwd=w,env=env,check=True,capture_output=True).stdout
            keys,rows=plan_scope(parse(raw)); plan_digest=sha(raw)
            ns['intact'](w,dig)
            m=subprocess.run([sys.executable,'-I','-B',str(w/'moment_transfer.py')],cwd=w,env=env,check=True,capture_output=True).stdout
            ns['check_moment'](parse(m)); (out/'moment-precheck.json').write_bytes(m)
            child=out/'selective-replay'
            cmd=[sys.executable,'-I','-B',str(w/'verify-selective.py'),'--source',str(w/'source.py'),'--private-clone',str(priv),'--public-clone',str(pub),'--out',str(child),'--execute' if a.execute else '--preflight']
            with (out/'child.stdout').open('xb') as so,(out/'child.stderr').open('xb') as se:
                subprocess.run(cmd,cwd=w,env=env,check=True,stdout=so,stderr=se)
            ns['intact'](w,dig)
            q=parse((child/'status.json').read_bytes()); status_scope(q,plan_digest,a.execute)
            evidence={}
            if a.execute:
                pinned((child/'moment_transfer.py').read_bytes(),MOMENT)
                ns['check_moment'](parse((child/'moment-results.json').read_bytes()))
                evidence=readback(child,keys,rows,parse)
            ns['intact'](w,dig)
            report(state='HARDENED_SELECTIVE_NUMERICAL_REPLAY_PASS' if a.execute else 'HARDENED_SELECTIVE_PREFLIGHT_PASS',
                   candidate='4378/3125',sourceSha256=SOURCE_SHA,planSha256=plan_digest,snapshotSha256=dig,
                   physicalEvidenceSha256=evidence,physicalReplay=a.execute,wickReplay=a.execute,momentPrecheck=True,
                   kernelCertified=False,nativeReceipt=None,governor=None,scope='ordinary numerical components; universal proof and human review separate')
    except BaseException as e:
        report(state='FAILED',error=repr(e),physicalReplayComplete=False,nativeReceipt=None,governor=None)
        raise

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('source','helper','driver-dir','private-clone','public-clone','out'):
        p.add_argument('--'+k,type=pathlib.Path,required=True)
    m=p.add_mutually_exclusive_group(required=True); m.add_argument('--preflight',action='store_true'); m.add_argument('--execute',action='store_true')
    run(p.parse_args())

if __name__=='__main__': main()
