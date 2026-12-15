#!/usr/bin/env python3
'''Execute pinned upstream serializer only. No compile, pair replay, or native admission.
Requires the pinned upstream checkout, or a source-verified local excerpt plus pinned JSONs.
'''
import argparse, contextlib, hashlib, json, math, re
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from types import SimpleNamespace
PIN='ed68015ea7e61bdfcbac35adeb7af9b971d92245'
VERIFIER='cb290404ada6b733af3f0400b3331622a799d74e'
CPP='b85b1f21fe63503ed88449bc7b738b61030f18b3'
EXCERPT_SHA1='f89039befed330dbe0a1e48caff8aa8244ffd037'
EXCERPT_SHA256='67d5f1313c7f8f7e149c3f4d6abe38fe80712683ce7b11eb05bd04bc90cc4b1e'
PHYS='047483ec8440c8ce7e9f420874a43bdddf065df3'
SPEC='d004678ec512416f44a7a30973feeaa608a63425'
BIND_SHA256='8704ce98bc05f516c030e8ad96f42bc14f13e7d9079e48ff6cc8285c8546f516'
EXPECTED={'rat_params.txt':(2488,'c90d9e01cd1e632ff2b24196b532858a3c39e95a9466282f22c16dce8e72ddb0'), 'laurent.txt':(28540381,'11805c7722feb6decaac3f10c530eda27ba0e3d76aefb54f025a2aff9f871907')}

def need(t,msg):
    if not t: raise ValueError(msg)

def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def sha(b):return hashlib.sha256(b).hexdigest()

def extract(b):
    need(blob(b)==VERIFIER,'verifier source mismatch')
    s=b.decode('utf-8'); r=next(x for x in s.split('\n') if x.startswith('_RAT_RE'))
    chunks=[]
    for n in ('require','parse_exact_q','_exact_laurent_exp_outer'):
        a=s.index('def '+n+'('); chunks.append(s[a:s.index('\ndef ',a+1)])
    a=s.index('def recompute_head_cpp('); chunks.append(s[a:s.index('        c_res = subprocess.run',a)])
    return '\n'.join([r,*chunks]).encode()

def validate(excerpt,physical,spec,binding):
    need(len(excerpt)==4652 and hashlib.sha1(excerpt).hexdigest()==EXCERPT_SHA1 and sha(excerpt)==EXCERPT_SHA256,'excerpt mismatch')
    need(blob(physical)==PHYS,'physical source mismatch')
    need(blob(spec)==SPEC,'master certificate mismatch')
    need(sha(binding)==BIND_SHA256,'independent serializer mismatch')

def execute(excerpt,physical,spec,binding,work,checkout=None):
    validate(excerpt,physical,spec,binding)
    if checkout is not None:
        need(blob((checkout/'head_engine/c10a_head_feupward.cpp').read_bytes())==CPP,'C++ source mismatch')
        sourcepath=checkout/'verify_c10a.py'
    else: sourcepath=work/'verify_c10a.py'
    work.mkdir(exist_ok=False)
    if checkout is None:
        # The original prefix merely checks existence of the C++ path. This
        # marker is intentionally non-compilable; no upstream C++ is executed.
        (work/'head_engine').mkdir(); (work/'head_engine/c10a_head_feupward.cpp').write_text('NOT A COMPILABLE SOURCE: serializer-only marker\n')
    captured=[]; scope=[]
    def temp(*,prefix):
        need(prefix=='c10a_head_' and not scope,'unexpected temp scope');scope.append(prefix)
        (work/'inputs').mkdir(); return contextlib.nullcontext(str(work/'inputs'))
    def stop(command): captured.append(command); return 'SERIALIZATION_STOPPED_BEFORE_COMPILE'
    # Append only a return at the compiler boundary. Code after it is not loaded.
    env={'__file__':str(sourcepath),'re':re,'Q':Q,'math':math,'factorial':factorial,'Path':Path,'tempfile':SimpleNamespace(TemporaryDirectory=temp),'stop':stop}
    exec(compile(excerpt.decode()+'        return stop(base_cmd)\n','<pinned upstream serializer excerpt>','exec'),env)
    ret=env['recompute_head_cpp'](json.loads(physical),json.loads(spec),{},{})
    need(ret=='SERIALIZATION_STOPPED_BEFORE_COMPILE' and len(captured)==1,'failed boundary')
    rows={}
    for name,(size,digest) in EXPECTED.items():
        data=(work/'inputs'/name).read_bytes(); h=sha(data)
        need((len(data),h)==(size,digest),'input mismatch '+name)
        rows[name]={'bytes':len(data),'sha256':h}
    # Compare actual output bytes against the previously authored exact recurrence.
    b_env={'__name__':'_pinned_independent_serializer'}
    exec(compile(binding.decode(),'<pinned independent serializer>','exec'),b_env)
    physical_path=work/'physical.json'; physical_path.write_bytes(physical)
    rat,laur,stats=b_env['build'](physical_path)
    need(rat==(work/'inputs/rat_params.txt').read_bytes(),'independent rat bytes mismatch')
    need(laur==(work/'inputs/laurent.txt').read_bytes(),'independent Laurent bytes mismatch')
    controls=0
    for k in range(4):
        v=[excerpt,physical,spec,binding];v[k]+=b'\n'
        try: validate(*v)
        except ValueError: controls+=1
        else: raise AssertionError('corrupt source accepted')
    return {'source_commit':PIN,'verifier_blob':VERIFIER,'excerpt_sha1':EXCERPT_SHA1,'excerpt_bytes':len(excerpt),'excerpt_sha256':EXCERPT_SHA256,'physical_blob':PHYS,'spec_blob':SPEC,'binding_sha256':BIND_SHA256,'files':rows,'independent_byte_matches':2,'power_positions':stats['power_coefficient_comparisons'],'negative_source_controls':controls,'compiler_boundary_count':len(captured),'compiler_invocations':0,'physical_head_invocations':0,'native_receipt':False,'mode':'pinned checkout' if checkout else 'verified excerpt and noncompilable path marker','scope':'exact upstream serializer prefix executed, not full upstream module or physical head'}

def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--checkout',type=Path,help='upstream upper-bound-exact directory');g.add_argument('--excerpt',type=Path);p.add_argument('--physical',type=Path);p.add_argument('--spec',type=Path);p.add_argument('--binding',type=Path,required=True);p.add_argument('work',type=Path);a=p.parse_args()
    if a.checkout:
        c=a.checkout.resolve();e=extract((c/'verify_c10a.py').read_bytes());ph=(c/'certificate/c10a_v2_physical.json').read_bytes();sp=(c/'certificate/cert_exact.json').read_bytes()
    else:
        need(a.physical is not None and a.spec is not None,'excerpt requires --physical and --spec');c=None;e=a.excerpt.read_bytes();ph=a.physical.read_bytes();sp=a.spec.read_bytes()
    print(json.dumps(execute(e,ph,sp,a.binding.read_bytes(),a.work.resolve(),c),indent=2))
if __name__=='__main__':main()
