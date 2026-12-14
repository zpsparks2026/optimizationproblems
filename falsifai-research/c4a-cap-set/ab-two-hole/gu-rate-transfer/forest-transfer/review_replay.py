#!/usr/bin/env python3
"""Pinned human-review replay harness. Checks are not a human attestation.
Only author-produced checkers execute; the foreign FlagTable is read as data.
Default is offline source/certificate verification. --fetch retrieves only
missing pinned files; --run explicitly invokes the selected local checkers.
"""
import argparse, hashlib, json, os, pathlib, subprocess, sys, urllib.request
assert __debug__
REF='b5527deefa45581947032cbf689b4b43f21fbe41'
NEW='a2266f5857b0426684062ec1e234965e687a2048'
TRACE='b69ee4fa2c0d030041befb30ea063fc3e25c8403'
ROOT='https://raw.githubusercontent.com/zpsparks2026/optimizationproblems/'
PREFIX='falsifai-research/c4a-cap-set/ab-two-hole/'
# name : (pinned commit, relative path, Git blob)
FILES={
'actual_subspace_audit.cjs':(REF,'gu-rate-transfer/finite-node-law/actual_subspace_audit.cjs','73d1ca44154dae65032bbe8e995194c128aa64af'),
'ACTUAL_SUBSPACE_RESULTS.json':(REF,'gu-rate-transfer/finite-node-law/ACTUAL_SUBSPACE_RESULTS.json','aef377c48d37b3f53a7d029bdf9c43b4072012de'),
'actual_reader_stress.cjs':(REF,'gu-rate-transfer/finite-node-law/actual_reader_stress.cjs','4dbe44d2fc7847adedd58669ed4965a9eae61232'),
'ACTUAL_READER_RESULTS.json':(REF,'gu-rate-transfer/finite-node-law/ACTUAL_READER_RESULTS.json','4bde8bf31d77eb565d96e6fa3b21b35977515f22'),
'finite_node_rule.cjs':(REF,'gu-rate-transfer/finite-node-law/finite_node_rule.cjs','0b0bc14710e711df0da8d5b98d786ec6261d75a7'),
'FINITE_RULE_RESULTS.json':(REF,'gu-rate-transfer/finite-node-law/FINITE_RULE_RESULTS.json','632adb5fd2d551c15c293762fdea73e905f334b4'),
'cycle_window_audit.cjs':(REF,'gu-rate-transfer/cycle-window/cycle_window_audit.cjs','fe93269a731a4533b7f4225660a23c1520df990a'),
'CYCLE_WINDOW_RESULTS.json':(REF,'gu-rate-transfer/cycle-window/CYCLE_WINDOW_RESULTS.json','10fb8e04942cce9998a9f3c2977408cbf43a024f'),
'window_bijection.py':(REF,'gu-rate-transfer/window-bijection/window_bijection.py','f85d9d6903c6deaa4b72ce0656fe47cb77916843'),
'window_results.json':(REF,'gu-rate-transfer/window-bijection/results.json','873d8fa85d561a21341d9df4959e444b9de2f70b'),
'geometry_reconstruct.py':(REF,'self-contained-review/source-geometry/geometry_reconstruct.py','05c98c84c9abce8ed41282029efc957dcfb793b3'),
'geometry_results.json':(REF,'self-contained-review/source-geometry/results.json','304a05dbd5f7a43b4bf38b80359d552bc3a8389d'),
'alternate_standalone.py':(REF,'self-contained-review/alternate-standalone/alternate_standalone.py','ad387d93b3bcf19ff5e1786672296eabef102b91'),
'frontier_check.py':(REF,'gu-rate-transfer/frontier_check.py','7fbf5d16d565feff65d80fac91c1f8cca19b9187'),
'binary_bootstrap.py':(REF,'gu-rate-transfer/finite-node-law/binary_bootstrap.py','0a453d6feddf0005a0a1fe92ee4d059808a1c7e4'),
'binary_bootstrap_results.json':(REF,'gu-rate-transfer/finite-node-law/binary_bootstrap_results.json','6abf4d7817180a81d21d7d9485ca90550eeeb63d'),
'forest_binding.py':(NEW,'gu-rate-transfer/forest-transfer/forest_binding.py','9fb7a802089293d3cea3e267076dd885e2c0bd46'),
'forest_results.json':(NEW,'gu-rate-transfer/forest-transfer/results.json','816689f614052ece75702c7be1beb27d30efa221'),
 'trace_source_binding.py':(TRACE,'gu-rate-transfer/forest-transfer/trace_source_binding.py','a77613ebe19f86d6be290a723de61df994514fc0'),
 'trace_binding_results.json':(TRACE,'gu-rate-transfer/forest-transfer/trace_binding_results.json','aabe84329ff3a572938e2b8a72a871cca44c9c5f'),
}
FLAG_URL='https://raw.githubusercontent.com/deletfsi/cap-set-growth-constant/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean'
FLAG_BLOB='57f231d7846da6195f0bce23b5779efb80757313'
GEOMETRY_SHA='01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44'
NUMERIC={
'old_results.json':'34e2a25427945f1a2653c9eef19b414dec4e3eaf96826562f78a6211b789d16a',
'gu_results.json':'b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc',
}
TASKS={
'flag-count':('actual_subspace_audit.cjs','ACTUAL_SUBSPACE_RESULTS.json','flag'),
'flag-reader':('actual_reader_stress.cjs','ACTUAL_READER_RESULTS.json','flag'),
'flag-rule':('finite_node_rule.cjs','FINITE_RULE_RESULTS.json','flag'),
'flag-cycle':('cycle_window_audit.cjs','CYCLE_WINDOW_RESULTS.json','flag'),
'flag-bijection':('window_bijection.py','window_results.json','flag'),
'geometry':('geometry_reconstruct.py','geometry_results.json','geometry'),
'forest':('forest_binding.py','forest_results.json',None),
 'trace-source':('trace_source_binding.py','trace_binding_results.json',None),
'old-numerical':('alternate_standalone.py','old_results.json',None),
'gu-numerical':('frontier_check.py','gu_results.json',None),
'binary-bootstrap':('binary_bootstrap.py','binary_bootstrap_results.json',None),
}
def sha256(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def checked(path,expected,func):
    b=path.read_bytes()
    if func(b)!=expected:raise ValueError(f'digest mismatch: {path}')
    return b

def obtain(path,url,expected,allow_fetch):
    if not path.exists():
        if not allow_fetch:raise FileNotFoundError(f'missing {path}; supply locally or use --fetch')
        with urllib.request.urlopen(url,timeout=30) as f:b=f.read(4_000_001)
        if len(b)>4_000_000 or blob(b)!=expected:raise ValueError(f'invalid pinned download: {url}')
        path.write_bytes(b)
    checked(path,expected,blob)

def parse_args():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=pathlib.Path,required=True,help='local scratch directory, not a repository')
    p.add_argument('--component',choices=TASKS,action='append',help='default all components')
    p.add_argument('--flag',type=pathlib.Path,help='pinned original FlagTable.lean; otherwise cache/FlagTable.lean')
    p.add_argument('--table4',type=pathlib.Path,help='manually transcribed Lu Table 4, 27 hexadecimal tokens')
    p.add_argument('--fetch',action='store_true',help='download missing pinned source/checker files (never execute foreign source)')
    p.add_argument('--run',action='store_true',help='run author checkers after source review; default verify-only')
    p.add_argument('--timeout',type=int,default=600,help='wall timeout per local checker, seconds')
    return p.parse_args()

def main():
    a=parse_args();cache=a.cache.resolve();cache.mkdir(parents=True,exist_ok=True)
    if not 1<=a.timeout<=3600:raise ValueError('timeout must be between 1 and 3600')
    names=set(a.component or TASKS)
    # A complete binary bootstrap requires the earlier exact outputs.
    # In verify-only mode require cached numerical outputs, not a new computation.
    if 'binary-bootstrap' in names or 'gu-numerical' in names:names.add('old-numerical')
    if 'binary-bootstrap' in names:names.add('gu-numerical')
    selected=[k for k in TASKS if k in names]
    need={name for k in selected for name in TASKS[k][:2] if name in FILES}
    if 'trace-source' in selected:need.update(('alternate_standalone.py','frontier_check.py'))
    for name in sorted(need):
        ref,path,dig=FILES[name];obtain(cache/name,ROOT+ref+'/'+PREFIX+path,dig,a.fetch)
    flag=None;geom=None
    if any(TASKS[k][2]=='flag' for k in selected):
        flag=(a.flag or cache/'FlagTable.lean').resolve();obtain(flag,FLAG_URL,FLAG_BLOB,a.fetch)
    if 'geometry' in selected:
        if a.table4 is None:raise ValueError('--table4 is required for geometry; transcribe Lu Table 4 locally')
        geom=a.table4.resolve();tokens=[int(s,16) for s in geom.read_text().split()]
        if len(tokens)!=27 or sha256(' '.join(f'{n:x}' for n in tokens).encode())!=GEOMETRY_SHA:raise ValueError('Table 4 transcription mismatch')
    env=dict(os.environ);env.pop('PYTHONOPTIMIZE',None);env['PYTHONHASHSEED']='0'
    results=[]
    for k in selected:
        script,expected,typ=TASKS[k]
        if not a.run:
            if expected in NUMERIC:checked(cache/expected,NUMERIC[expected],sha256)
            results.append({'component':k,'status':'PIN_VERIFIED_NOT_REPLAYED'});continue
        command=[sys.executable if script.endswith('.py') else 'node',script]
        if typ=='flag':command.append(str(flag))
        if typ=='geometry':command.append(str(geom))
        proc=subprocess.run(command,cwd=cache,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=a.timeout,check=False)
        (cache/(k+'.stderr.log')).write_bytes(proc.stderr)
        (cache/(k+'.replay.json')).write_bytes(proc.stdout)
        if proc.returncode:raise RuntimeError(f'{k} failed, exit {proc.returncode}; see {k}.stderr.log')
        if expected in NUMERIC:
            if sha256(proc.stdout)!=NUMERIC[expected]:raise ValueError(f'{k}: exact output mismatch')
            (cache/expected).write_bytes(proc.stdout)
        else:
            got,want=json.loads(proc.stdout),json.loads((cache/expected).read_bytes())
            if k=='flag-count':
                if want.pop('source_blob',None)!=FLAG_BLOB:raise ValueError('flag result source mismatch')
            if got!=want:raise ValueError(f'{k}: JSON result mismatch')
        results.append({'component':k,'status':'REPLAY_MATCHED','stdout_sha256':sha256(proc.stdout)})
    print(json.dumps({'scope':'pinned source/replay harness; no human or native certification','results':results},indent=2))
if __name__=='__main__':main()
