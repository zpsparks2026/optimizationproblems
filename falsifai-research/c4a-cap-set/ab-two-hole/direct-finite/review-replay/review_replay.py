#!/usr/bin/env python3
"""Pinned-source reviewer replay for #4a. No source tables bundled.
This verifies finite certificates, not universal proof or human/native review.
Run in a disposable local environment; inspect the pinned checker code first.
"""
import argparse, ast, hashlib, json, os, pathlib, subprocess, sys, urllib.request

REPO = 'zpsparks2026/optimizationproblems'
ROOT = 'falsifai-research/c4a-cap-set/ab-two-hole/'
D = ROOT + 'direct-finite/'
SOURCES = {
    'flags.lean': ('deletfsi/cap-set-growth-constant','39a732e2b70092dc748e480d9ffdb79ef74fb9a7','versions/v4/FlagTable.lean','57f231d7846da6195f0bce23b5779efb80757313'),
    'gu.py': ('FireflySentinel/wp-open-math-problem-llm-experiment','f31ea166ae713a28124b59b8f9ae6d27719db3e9','cap-set-constant/verify.py','da9b944b0a9221bae547a89a6f5c4e0249f93be7'),
    'row_source.py': (REPO,'8e361dfc6896ddfbefcf2c4627e0a6d675da811d',ROOT+'self-contained-review/alternate-standalone/alternate_standalone.py','ad387d93b3bcf19ff5e1786672296eabef102b91'),
    'record_poly.cpp': (REPO,'192066f7c9949b9b32c74d562f22a08a13009715',ROOT+'gu-rate-transfer/record-cardinality/record_poly.cpp','7633a37e064e496e77acbdb9b708ebf5e649efc5'),
    'verify_window_mass.py': (REPO,'e441c894cac75b02c977b8a1b1403f9021993062',D+'independent-window-count/verify_window_mass.py','fe8fc392a3736c7c8088ec5982349cb9d6d7fbb3'),
    'window_expected.json': (REPO,'e441c894cac75b02c977b8a1b1403f9021993062',D+'independent-window-count/result.json','3f4f285a0c07d61c13db94a39677938655cb6ae7'),
    'verify_geometry.py': (REPO,'c89d0bd1e87f7d96a9205f489efcd68e63422f98',D+'cross-source-geometry/verify_geometry.py','d26b640dd485a00a60c8e1234eaf6f49c025a43c'),
    'geometry_expected.json': (REPO,'c89d0bd1e87f7d96a9205f489efcd68e63422f98',D+'cross-source-geometry/result.json','c49ba398141934583aa74f29aca0988a0483d2b7'),
    'check_finite_prefix.py': (REPO,'cc4d4315ecd276f55e0f7fafe03a85aa8ecd74e3',D+'finite-prefix-potential/check_finite_prefix.py','39b0114e81f65bbf6526a2d74bd7e0e258e8c0ca'),
    'prefix_expected.json': (REPO,'cc4d4315ecd276f55e0f7fafe03a85aa8ecd74e3',D+'finite-prefix-potential/result.json','d4d804fbdcc8ec719ba220214b54c4c4036e1d0f'),
    'verify_score_law.cjs': (REPO,'28fcbb5bea6e7aff39217a67d8daaf6ab669c327',D+'score-law/verify_score_law.cjs','ba1008315b07a342259b9823ffc7bc62888a2d50'),
    'score_expected.json': (REPO,'28fcbb5bea6e7aff39217a67d8daaf6ab669c327',D+'score-law/result.json','df49c631cc4b1132ac1077956f813bfefdc5bdb1'),
    'check_split_trace.py': (REPO,'d553ec589648a5273cfe016e5f8c23ff93dbd264',D+'split-trace-review/check_split_trace.py','722ca5cba68513b42bad0a6424e3177b2c2ffc77'),
    'split_expected.json': (REPO,'d553ec589648a5273cfe016e5f8c23ff93dbd264',D+'split-trace-review/result.json','4f5e647c45f5c40780ab52b4291e94c52dfcaf56'),
    'direct_capacity.py': (REPO,'098903126c261cec98a7427cac2140e9d5e5fd69',D+'direct_capacity.py','bc4ae86a7f18fe8860510125be79df1a8d4936d5'),
    'gu-proof.md': ('FireflySentinel/wp-open-math-problem-llm-experiment','f31ea166ae713a28124b59b8f9ae6d27719db3e9','cap-set-constant/PROOF.md','c14a271c6da6bcf23fc3562569209aa025161328'),
    'catalogue-4a.md': ('teorth/optimizationproblems','ae29142fee4c1d6ac01dfcafde242911108f2495','constants/4a.md','509dc982b0b6b5a85083ff6f6c867ba056046114'),
    'verify_sources.cjs': (REPO,'0e2c1721d387751c822f45d29be44d69f54917fb',D+'source-theorem-review/verify_sources.cjs','a9dba8d10933b845b815002a97f297feacde1ace'),
    'source_expected.json': (REPO,'0e2c1721d387751c822f45d29be44d69f54917fb',D+'source-theorem-review/source_review.json','b3373de50d3bb16693540cd80236859bc5684e6e'),
    'prices_expected.json': (REPO,'098903126c261cec98a7427cac2140e9d5e5fd69',D+'direct_results.json','43b0d892952ce578593b621fee7adba7b11854e3'),
}
ROW_SHA='57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65'
COEFF_SHA='37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840'
STAGES=('flags','geometry','trace','prices','source')
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(data): return hashlib.sha256(data).hexdigest()
def blob(data): return hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
def verify_blob(data,expected):
    require(blob(data)==expected,'Git blob mismatch: '+expected)
    return data

class Replay:
    def __init__(self,args):
        self.a=args; self.out=args.out.resolve(); self.cache=args.cache.resolve()
        self.out.mkdir(parents=True,exist_ok=False); self.cache.mkdir(parents=True,exist_ok=True)
        self.report={'scope':'finite certificate replay only; no human/native/kernel attestation','stages':{},'inputs':{},'derived':{},'commands':[],'complete':False}
    def save(self): (self.out/'REPORT.json').write_text(json.dumps(self.report,indent=2,sort_keys=True)+'\n')
    def get(self,name):
        repo,ref,path,digest=SOURCES[name]; local=self.cache/name
        if local.exists(): data=local.read_bytes()
        else:
            require(not self.a.offline,'missing offline input '+name)
            url=f'https://raw.githubusercontent.com/{repo}/{ref}/{path}'
            with urllib.request.urlopen(url,timeout=30) as response: data=response.read()
        verify_blob(data,digest)
        if not local.exists(): local.write_bytes(data)
        self.report['inputs'][name]={'repo':repo,'ref':ref,'path':path,'blob':digest,'sha256':sha(data)}; self.save()
        return local
    def run(self,name,argv,stdin=None):
        args=[str(x) for x in argv]; log=self.out/(name+'.stderr'); dest=self.out/(name+'.out')
        self.report['commands'].append({'stage':name,'argv':args,'stdin':str(stdin) if stdin else None,'status':'started'}); self.save()
        env=dict(os.environ); env.pop('PYTHONOPTIMIZE',None)
        with log.open('wb') as err:
            result=subprocess.run(args,input=stdin.read_bytes() if stdin else None,stdout=subprocess.PIPE,stderr=err,timeout=240,check=False,env=env,cwd=self.out)
        dest.write_bytes(result.stdout)
        self.report['commands'][-1].update({'returncode':result.returncode,'stdout_sha256':sha(result.stdout),'status':'exited'}); self.save()
        require(result.returncode==0,name+' failed; inspect '+str(log))
        return dest
    def compare(self,actual,expected):
        require(actual.read_bytes()==self.get(expected).read_bytes(),'replay mismatch: '+expected)
    def py(self,name,script,*argv):
        return self.run(name,[sys.executable,'-I','-B',self.get(script),*argv])
    def rows(self):
        if self.a.rows:
            raw=self.a.rows.read_bytes()
        else:
            tree=ast.parse(self.get('row_source.py').read_text())
            values=[ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in n.targets)]
            require(len(values)==1,'missing/ambiguous ROWS')
            raw=(' '.join(map(str,values[0]))+'\n').encode()
        require(sha(raw)==ROW_SHA,'normalized source rows digest mismatch')
        p=self.out/'rows.txt'; p.write_bytes(raw); self.report['derived']['rows']={'sha256':sha(raw),'origin':'supplied' if self.a.rows else 'pinned reconstruction'}; self.save(); return p
    def coeff(self,regenerate):
        p=self.out/'coefficients.json'
        if p.exists(): require(sha(p.read_bytes())==COEFF_SHA,'derived coefficients mismatch'); return p
        if self.a.coefficients and not regenerate: data=self.a.coefficients.read_bytes()
        else:
            exe=self.out/'record_poly'; self.run('compile',['g++','-O3','-std=c++17',self.get('record_poly.cpp'),'-o',exe]); data=self.run('generate',[exe],self.rows()).read_bytes()
        require(sha(data)==COEFF_SHA,'derived coefficients mismatch'); p.write_bytes(data); self.report['derived']['coefficients']={'sha256':sha(data),'origin':'supplied' if self.a.coefficients and not regenerate else 'fresh C++ reconstruction'}; self.save(); return p
    def stage(self,stage):
        self.report['stages'][stage]='RUNNING'; self.save()
        if stage=='flags':
            actual=self.py('window','verify_window_mass.py',self.get('flags.lean')); self.compare(actual,'window_expected.json')
            self.compare(self.py('prefix','check_finite_prefix.py',actual),'prefix_expected.json')
        elif stage=='geometry':
            gu=self.get('gu.py'); actual=json.loads(self.py('geometry','verify_geometry.py',gu).read_bytes()); expected=json.loads(self.get('geometry_expected.json').read_bytes())
            require(actual.pop('input_mode')=='full blob' and actual.pop('input_sha256')==sha(gu.read_bytes()),'geometry full-source identity')
            require(expected.pop('input_mode')=='connector-derived SEED extract','unexpected historical geometry input mode'); expected.pop('input_sha256')
            require(actual==expected,'geometry certificate mismatch')
        elif stage=='trace':
            rows=self.rows(); self.compare(self.run('score',['node',self.get('verify_score_law.cjs')],rows),'score_expected.json')
            coeff=self.coeff(regenerate=not self.a.coefficients)
            self.compare(self.py('split','check_split_trace.py',rows,coeff,'--controls'),'split_expected.json')
        elif stage=='prices':
            self.compare(self.py('prices','direct_capacity.py',self.coeff(regenerate=False)),'prices_expected.json')
        elif stage=='source':
            actual=self.out/'prices.out'
            if not actual.exists(): actual=self.get('prices_expected.json')
            self.compare(self.run('source',['node',self.get('verify_sources.cjs'),self.get('gu-proof.md'),self.get('catalogue-4a.md'),actual]),'source_expected.json')
        self.report['stages'][stage]='PASS'; self.save()

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--out',type=pathlib.Path,required=True); p.add_argument('--cache',type=pathlib.Path,required=True); p.add_argument('--offline',action='store_true'); p.add_argument('--stage',choices=(*STAGES,'all'),default='all'); p.add_argument('--rows',type=pathlib.Path); p.add_argument('--coefficients',type=pathlib.Path); a=p.parse_args()
    require(a.stage!='all' or (a.rows is None and a.coefficients is None),'full replay must reconstruct rows and coefficients from pinned sources')
    r=Replay(a)
    try:
        for stage in STAGES if a.stage=='all' else (a.stage,): r.stage(stage)
        r.report['complete']=a.stage=='all' and all(r.report['stages'].get(s)=='PASS' for s in STAGES)
    except Exception as exc:
        r.report['error']=str(exc)
        for stage,status in list(r.report['stages'].items()):
            if status=='RUNNING': r.report['stages'][stage]='FAILED'
        r.save(); raise
    finally: r.save()
    print(json.dumps(r.report,indent=2,sort_keys=True))
if __name__=='__main__': main()
