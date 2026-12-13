"""Synthetic controls only; no physical replay or proof certificate."""
import copy, json, os, pathlib, runpy, subprocess, sys, tempfile, types
from fractions import Fraction as F
P=pathlib.Path(__file__).resolve().parent/'verify_reduced_hardened.py'
m=runpy.run_path(str(P),run_name='test_module')
# Functions use the same dictionary as their globals (runpy returns a copy).
g=m['run'].__globals__
report={'classification':'SYNTHETIC_LAUNCHER_TESTS_ONLY','passed':[],'rejected':[],'physicalIntegrations':0,'priceCertificates':0,'nativeReceipt':None}
def ok(name, fn):
    fn(); report['passed'].append(name)
def reject(name,fn):
    try: fn()
    except (ValueError,KeyError,TypeError,subprocess.CalledProcessError,FileNotFoundError): report['rejected'].append(name)
    else: raise AssertionError('accepted negative control: '+name)
def gitblob(repo,b):
    return subprocess.check_output(['git','-C',str(repo),'hash-object','-w','--stdin'],input=b).decode().strip()

with tempfile.TemporaryDirectory() as t:
    t=pathlib.Path(t); repo=t/'repo';repo.mkdir();subprocess.run(['git','init','-q',str(repo)],check=True)
    src=t/'upstream.py'; src.write_text('# synthetic source\n')
    d=t/'s101';d.mkdir();(d/'prepare-reduced.mjs').write_text('// synthetic\n')
    rows={g:list(range(96)) for g in list(range(8))+[9]}
    keys=[]
    for i,(group,indices) in enumerate(rows.items()):
        keys.extend(f'{group}/{j}/{p}' for j in indices for p in (2*i,2*i+1))
    for i,n in enumerate((35,35,34,34)): keys.extend(f'{i}/{j}/{18+i}' for j in range(n))
    root={'result':{'selection':{'selection':keys}}}
    root_b=json.dumps(root).encode()
    q={n:{'pass':True,'sturm_roots':0,'min_bernstein':'1'} for n in ('sixth','V','L','gap')}
    q['controls']={'sixth_gap':'-1','rho_gap':'-1','two_point_roots_positive_and_bracket_1':True}
    q['identities']='sextic expansion, sharp moment expression, old/new transfer differences, weighted square completion'
    moment_b=('import json\nprint(json.dumps('+repr(q)+'))\n').encode()
    # Fixture has test-only fake raw values, never used as real mathematical evidence.
    driver_template='''import argparse,json,pathlib,shutil,os,subprocess
p=argparse.ArgumentParser()
for k in ('source','private-clone','public-clone','out'):p.add_argument('--'+k,type=pathlib.Path,required=True)
p.add_argument('--execute',action='store_true');p.add_argument('--preflight',action='store_true');a=p.parse_args()
assert not any(k.startswith(('NODE_','PYTHON')) for k in os.environ)
assert subprocess.check_output(['node','-e','process.stdout.write("clean")']).decode()=='clean'
a.out.mkdir()
shutil.copy(a.source,a.out/'pinned-source.py')
q=STATUS.copy();q.update(state='COMPOSED_CONVENTIONAL_NUMERICAL_REPLAY_PASS' if a.execute else 'PREFLIGHT_PASS',physicalReplay=a.execute,wickReplay=a.execute)
if a.execute:
 q.update(pricesChecked=1866,integrationsChecked=864)
 (a.out/'moment_transfer.py').write_bytes(MOMENT)
 (a.out/'moment-results.json').write_text(json.dumps(MOMENT_RESULT))
 (a.out/'checked-keys.json').write_text(json.dumps(KEYS))
 for group,indices in ROWS.items():
  (a.out/f'group-{group:02}.json').write_text(json.dumps(dict(group=group,indices=indices,raw=['0 '*254 for i in indices],engineInputSha256='0'*64,tail=['0']*7)))
 (a.out/'status.json').write_text(json.dumps(q))
else: (a.out/'status.json').write_text(json.dumps(q))
'''
    status=dict(candidate='1400951/1000000',sourceSha256=m['sha'](src.read_bytes()),counts={'prices':1866,'integrations':864},scalarSlack=str(m['SLACK']),finiteSlack=str(m['FINITE']),kernelCertified=False,nativeReceipt=None,governor=None,planSha256='a'*64)
    driver_b=('STATUS='+repr(status)+'\nMOMENT='+repr(moment_b)+'\nMOMENT_RESULT='+repr(q)+'\nKEYS='+repr(keys)+'\nROWS='+repr(rows)+'\n'+driver_template).encode()
    (d/'verify-reduced.py').write_bytes(driver_b)
    for k,b in [('SOURCE_BLOB',src.read_bytes()),('DRIVER_BLOB',driver_b),('PREPARE_BLOB',(d/'prepare-reduced.mjs').read_bytes()),('MOMENT_BLOB',moment_b),('ROOT_BLOB',root_b)]: g[k]=gitblob(repo,b)
    g['SOURCE_SHA']=m['sha'](src.read_bytes())
    counter=[0]
    def invoke(execute=False):
        counter[0]+=1; out=t/f'out{counter[0]}'
        m['run'](types.SimpleNamespace(out=out,s101=d,source=src,private_clone=repo,public_clone=repo,execute=execute))
        res=json.loads((out/'launcher-status.json').read_text());assert res['physicalReplay'] is execute
        return out
    # Demonstrate real Node environment injection on harmless synthetic program.
    preload=t/'preload.cjs';preload.write_text('process.stdout.write("injected");process.exit(0)')
    os.environ['NODE_OPTIONS']='--require='+str(preload);os.environ['PYTHONOPTIMIZE']='2'
    ok('unfiltered Node preload demonstrably replaces normal output',lambda: (_ for _ in ()).throw(AssertionError()) if subprocess.check_output(['node','-e','process.stdout.write("clean")']).decode()!='injected' else None)
    ok('isolated sanitized preflight fixture',invoke)
    out=invoke(True);report['passed'].append('isolated sanitized execution fixture and exact root/row readback')
    keys_set,row_set=m['expected_roots'](root_b)
    ok('readback repeat on synthetic output',lambda:m['readback'](out/'s101-replay',keys_set,row_set))
    for name,bad in [('duplicate JSON',b'{"a":1,"a":2}'),('nonfinite JSON',b'{"a":NaN}')]: reject(name,lambda bad=bad:m['strict_json'](bad))
    for name,mut in [('false moment pass',lambda v:v['V'].update(pass_=False,**{'pass':False})),('boolean Sturm count',lambda v:v['V'].update(sturm_roots=False)),('zero moment margin',lambda v:v['gap'].update(min_bernstein='0')),('wrong red control',lambda v:v['controls'].update(rho_gap='0')),('wrong moment identity',lambda v:v.update(identities='wrong'))]:
        x=copy.deepcopy(q);mut(x);reject(name,lambda x=x:m['check_moment'](x))
    st=json.loads((out/'s101-replay'/'status.json').read_text())
    for k,v in [('candidate','1.40096'),('sourceSha256','0'*64),('counts',{'prices':1865,'integrations':864}),('scalarSlack','0'),('finiteSlack','0'),('nativeReceipt','fake'),('governor','fake'),('kernelCertified',True),('physicalReplay',False),('wickReplay',False),('planSha256','x'*64),('pricesChecked',1865)]:
        x=st.copy();x[k]=v;reject('status '+k,lambda x=x:m['check_status'](x,True))
    child=out/'s101-replay';p=child/'checked-keys.json';saved=p.read_bytes();bad=keys.copy();bad[-1]='9/99/17';p.write_text(json.dumps(bad));reject('same-count wrong root set',lambda:m['readback'](child,keys_set,row_set));p.write_bytes(saved)
    p=child/'group-00.json';saved=p.read_bytes();v=json.loads(saved);v['indices'][0]=100; p.write_text(json.dumps(v));reject('same-count wrong integration row',lambda:m['readback'](child,keys_set,row_set));p.write_bytes(saved)
    v=json.loads(saved);v['raw'][0]='0 -1 '+'0 '*252;p.write_text(json.dumps(v));reject('negative error radius',lambda:m['readback'](child,keys_set,row_set));p.write_bytes(saved)
    v=json.loads(saved);v['tail']=['0']*6;p.write_text(json.dumps(v));reject('truncated tail',lambda:m['readback'](child,keys_set,row_set));p.write_bytes(saved)
    (child/'group-08.json').write_text('{}');reject('unexpected physical group',lambda:m['readback'](child,keys_set,row_set));(child/'group-08.json').unlink()
    for p in [src,d/'verify-reduced.py',d/'prepare-reduced.mjs']:
        saved=p.read_bytes();p.write_bytes(saved+b'\n# mutation\n');reject('input mutation '+p.name,invoke);p.write_bytes(saved)
    root_bad=copy.deepcopy(root);root_bad['result']['selection']['selection'][-1]=keys[0];reject('duplicate manifest root',lambda:m['expected_roots'](json.dumps(root_bad)))
    temp=t/'snap';temp.mkdir();digest=m['snapshot'](temp,{'x':b'a'});(temp/'x').chmod(0o600);(temp/'x').write_bytes(b'b');reject('snapshot changed',lambda:m['intact'](temp,digest))
report['passed_count']=len(report['passed']);report['rejected_count']=len(report['rejected'])
print(json.dumps(report,indent=2))
