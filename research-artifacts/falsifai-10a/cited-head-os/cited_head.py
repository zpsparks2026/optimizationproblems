#!/usr/bin/env python3
"""Source-pinned OS replay with only Peng's published conservative head floor.
Conditional on the cited head theorem and archived panel/analytic validity.
No upstream third-party data is bundled or any native certification claimed.
"""
import hashlib, json, subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path

PINS = {
    'direct_replay.mjs': '4addd5bd7333a52bf0cf8a7bcd03b20dfa70018e',
    'gate_input.json': '9420e0247d760b1b8afef48d1e40f041417590c6',
    'results.json': 'c551ecc298954b331a662ed82a7ce06c9b974936',
}
HEAD = Q(88263349, 10**8)
K = Q(1779706022902, 10**12)
PI = Q(3141592653589794, 10**15)
OLD = b'require(head.cmp(q(88263349,10n**8n))>0,"head floor");'
NEW = b'require(head.cmp(q(88263349,10n**8n))>=0,"head floor");'

def require(value, message):
    if not value:
        raise ValueError(message)

def blob(data):
    return hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()

def pin(name, data):
    require(blob(data)==PINS[name], 'source identity: '+name)
    return data

def specialize(source):
    require(source.count(OLD)==1, 'one exact head guard')
    return source.replace(OLD,NEW,1)

def main(paths):
    require(len(paths)==3, 'usage: cited_head.py direct_replay.mjs gate_input.json results.json')
    data = {name:pin(name,Path(path).read_bytes()) for name,path in zip(PINS,paths)}
    src=data['direct_replay.mjs']; gate=json.loads(data['gate_input.json'])
    archive=json.loads(data['results.json'])['result']
    patched=specialize(src)
    controls=[]
    for name,raw in data.items():
        try: pin(name,raw+b' ')
        except ValueError: controls.append('byte mutation '+name)
        else: raise ValueError('source mutation accepted')
    with tempfile.TemporaryDirectory() as d:
        root=Path(d); s=root/'direct.mjs'; g=root/'gate.json'
        s.write_bytes(patched)
        def run(head, script=patched):
            s.write_bytes(script)
            g.write_text(json.dumps({**gate,'head':str(head)},indent=2)+'\n')
            return subprocess.run(['node',str(s),str(g)],capture_output=True,text=True,timeout=120)
        proc=run(HEAD)
        require(proc.returncode==0, 'specialized replay failed: '+proc.stderr)
        out=json.loads(proc.stdout)
        for label,h,script in [('unmodified guard at cited floor',HEAD,src),('below cited floor',HEAD-Q(1,10**18),patched)]:
            p=run(h,script)
            require(p.returncode!=0 and 'Error: head floor' in p.stderr, 'control accepted or wrong failure: '+label)
            controls.append(label)
    keys=sorted(set(archive)-{'gamma','slack','scope'})
    require(all(out[k]==archive[k] for k in keys),'head changed a tail field')
    near,far=Q(out['near_out']),Q(out['far_out'])
    gamma=HEAD-near-far; margin=2*K*gamma-PI
    require(Q(out['gamma'])==gamma and Q(out['slack'])==margin and margin>0,'strict rational endpoint')
    # Exact maximum extra head loss/tail increase before endpoint inequality ceases to be strict.
    budget=gamma-PI/(2*K)
    require(budget>0 and 2*K*budget==margin,'loss budget identity')
    require(2*K*(gamma-budget)-PI==0,'strictness boundary')
    require(2*K*(gamma-budget-Q(1,10**18))-PI<0,'excess loss control')
    controls+=['strict equality rejected','loss beyond boundary rejected']
    print(json.dumps({'scope':'Actual OS Node subprocess; cited head only, archived caps. Conditional on underlying analytical/source validity; no native/independent review.',
       'source_blobs':PINS,'patched_blob':blob(patched),'one_guard_change':True,'process_exit':proc.returncode,
       'unchanged_tail_fields':keys,'near':str(near),'far':str(far),'head':str(HEAD),'gamma':str(gamma),
       'strict_margin':str(margin),'loss_budget_exclusive':str(budget),'controls_rejected':controls,
       'node':subprocess.check_output(['node','--version'],text=True).strip(),'python':sys.version.split()[0]},indent=2))

if __name__=='__main__':
    main(sys.argv[1:])
