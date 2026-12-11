# Supplementary author-side CLI replay, 11 December 2026

This addendum does not change the bound or constitute independent certification. It records execution of the **unchanged** public Node.js command-line verifier from [the original release](https://github.com/zpsparks2026/optimizationproblems/tree/299d5c0aa9937e8c3c4b5fce71db942a59e25c5f/research-artifacts/falsifai-c49). The original disclosure that its CLI was not separately executed *at the time of that release* remains historically accurate.

- Catalogue PR [#680](https://github.com/teorth/optimizationproblems/pull/680), merged 11 December 2026; verification asterisk retained.
- Frozen bound: C49 > 1.5678684781350837082, 30,326,721,422 sets on 54 points.
- Node v22.16.0; Python 3.13.5 (control harness); execution on 11 December 2026 UTC. Direct raw-GitHub DNS failed in this environment, so the exact upstream bytes and exact public checker and delta were retrieved via the GitHub connector, transferred losslessly to a private local directory and checked against their Git blob digests before executing. This was author-side reproducibility work, not a new native falsIF.ai receipt, full Lean kernel verification, Governor release or external review.
- Source [Röhrig certificate, pinned commit](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json): blob 38bd6333b242a63ee301e3c09f71071bdb4c0308, SHA-256 f7b72bce9e93dd3d06d15270594cec65e3ea8beb8a67c0450fe7b055f35087b4.
- Original verify.cjs: blob 363194fbd664a35063070300a888cd24bcef233c, SHA-256 c06abaf43579a18ef70e7e4af1bd710b7a93c6ec49bbdb765153bb7cc9dc64a5.
- Original delta.json: blob e1f883ce4e109fabee136bb15120491f1a3f2275, SHA-256 9b0d2626a51cd34431b3855680facb68b7109d14dfb5e924f55a5c4519bfb769.

No inherited certificate bytes are included in this addendum. The existing attribution and source-linked reconstruction remain unchanged.

## Reproduction

Obtain the original files using the pinned links as described in the original README. In the directory containing verify.cjs, delta.json and base-c49.json, run:

```sh
node --version
/usr/bin/time -f 'elapsed=%e user=%U sys=%S maxrss_kib=%M exit=%x' timeout 90 node verify.cjs base-c49.json > cli.stdout 2> cli.stderr
# Save the Python harness in the final section below as check_cli.py
python check_cli.py
```

The unchanged CLI returned exit code 0. Its parsed output exactly matches all 15 fields of the original results.json result object. Eight deliberately failing CLI inputs were refused (each exit 1 with no stdout), including a one-byte change to the upstream raw file, a false source digest in the delta, duplicate products and deletions, forbidden core bits, wrong port counts, wrong rational endpoint, and missing argument. Negative controls were repeated after correcting a display-only count typo in the test harness (14 to 15). There was no mathematical or public checker change.

## Exact stdout

SHA-256 ddcc420484cdcb017eddb6904101fb9b535f346db65dcf5c804f91422fba3dc3

```json
{
  "products": 458,
  "pendants": 20,
  "halfPairs": 6142,
  "halfTriples": 127190,
  "productPairs": 104653,
  "productTriples": 16116562,
  "counts": [
    "4397947596",
    "7212127346",
    "7211954490",
    "11504691990"
  ],
  "total": "30326721422",
  "q": "15678684781350837082",
  "den": "10000000000000000000",
  "squarings": 59,
  "chainLength": "576460752303423489",
  "scaledCountLower": "40468605334392659952695118451570827772971249141344799511615542031773225630164340527774301007655310794",
  "strict": true,
  "limitBracket": {
    "lower": "1.5678684781350837082",
    "upper": "1.5678684781350837083"
  }
}
```

## Exact timed stderr

SHA-256 fdfd70b778b78d83f656d305473e295668abd3153d76e459ddb161ac04308df2

```text
elapsed=0.77 user=0.79 sys=0.05 maxrss_kib=34696 exit=0
```

## Exact second negative-control log

SHA-256 c11e13a0ce176bf01192e74cc3c88b08c91f9b065d944369a3dcdbd3d23a19f0. Temporary paths and runtime timings may differ on other executions.

```json
[
  {
    "control": "missing_argument",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/verify.cjs:83\n  if (process.argv.length !== 3) throw new Error(\"usage: node verify.cjs base-c49.json\");\n                                 ^\n\nError: usage: node verify.cjs base-c49.json\n    at Object.<anonymous> (/tmp/c49-s077/verify.cjs:83:40)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n    at node:internal/main/run_main_module:36:49\n\nNode.js v22.16.0\n",
    "expected_error": "usage: node verify.cjs base-c49.json"
  },
  {
    "control": "one_byte_raw_source_mutation",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:87\n  if(blob!==\"38bd6333b242a63ee301e3c09f71071bdb4c0308\"||blob!==patch.source.gitBlob)throw new Error(\"upstream source pin mismatch\");\n                                                                                    ^\n\nError: upstream source pin mismatch\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:87:91)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n    at node:internal/main/run_main_module:36:49\n\nNode.js v22.16.0\n",
    "expected_error": "upstream source pin mismatch"
  },
  {
    "control": "wrong_delta_source_pin",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:87\n  if(blob!==\"38bd6333b242a63ee301e3c09f71071bdb4c0308\"||blob!==patch.source.gitBlob)throw new Error(\"upstream source pin mismatch\");\n                                                                                    ^\n\nError: upstream source pin mismatch\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:87:91)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n    at node:internal/main/run_main_module:36:49\n\nNode.js v22.16.0\n",
    "expected_error": "upstream source pin mismatch"
  },
  {
    "control": "duplicate_product",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3\n  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};\n                            ^\n\nError: product containment 428,457\n    at A (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3:35)\n    at verify (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:62:5)\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:88:30)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n\nNode.js v22.16.0\n",
    "expected_error": "product containment 428,457"
  },
  {
    "control": "deleted_core_bit",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3\n  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};\n                            ^\n\nError: bad core\n    at A (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3:35)\n    at verify (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:47:9)\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:88:30)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n\nNode.js v22.16.0\n",
    "expected_error": "bad core"
  },
  {
    "control": "incorrect_port_count",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3\n  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};\n                            ^\n\nError: port counts differ\n    at A (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3:35)\n    at verify (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:68:3)\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:88:30)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n\nNode.js v22.16.0\n",
    "expected_error": "port counts differ"
  },
  {
    "control": "wrong_endpoint",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3\n  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};\n                            ^\n\nError: unexpected endpoint or certificate parameters\n    at A (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3:35)\n    at verify (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:70:3)\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:88:30)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n\nNode.js v22.16.0\n",
    "expected_error": "unexpected endpoint or certificate parameters"
  },
  {
    "control": "duplicate_deletion",
    "exit": 1,
    "stdout": "",
    "stderr": "/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3\n  const A=(ok,msg)=>{if(!ok)throw new Error(msg)};\n                            ^\n\nError: invalid deletion indices\n    at A (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:3:35)\n    at verify (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:8:3)\n    at Object.<anonymous> (/tmp/c49-s077/tmps7lgx4xq/verify.cjs:88:30)\n    at Module._compile (node:internal/modules/cjs/loader:1730:14)\n    at Object..js (node:internal/modules/cjs/loader:1895:10)\n    at Module.load (node:internal/modules/cjs/loader:1465:32)\n    at Function._load (node:internal/modules/cjs/loader:1282:12)\n    at TracingChannel.traceSync (node:diagnostics_channel:322:14)\n    at wrapModuleLoad (node:internal/modules/cjs/loader:235:24)\n    at Function.executeUserEntryPoint [as runMain] (node:internal/modules/run_main:171:5)\n\nNode.js v22.16.0\n",
    "expected_error": "invalid deletion indices"
  }
]
```

## Exact control harness

SHA-256 d32f0a2d2d57089d691f2762892499c0ca8e98a8fd9aaa1bf4e3f21be41ba54a

```python
import json, subprocess, tempfile, pathlib, shutil, hashlib
p=pathlib.Path.cwd(); base=p/'base-c49.json'; checker=p/'verify.cjs'; patch=json.loads((p/'delta.json').read_bytes()); observed=json.loads((p/'cli.stdout').read_bytes()); expected={"products":458,"pendants":20,"halfPairs":6142,"halfTriples":127190,"productPairs":104653,"productTriples":16116562,"counts":["4397947596","7212127346","7211954490","11504691990"],"total":"30326721422","q":"15678684781350837082","den":"10000000000000000000","squarings":59,"chainLength":"576460752303423489","scaledCountLower":"40468605334392659952695118451570827772971249141344799511615542031773225630164340527774301007655310794","strict":True,"limitBracket":{"lower":"1.5678684781350837082","upper":"1.5678684781350837083"}}
assert observed==expected
print('Published results.json result object: exact equality across all 15 top-level fields (including nested interval and four counts). Fields:',len(expected))
controls=[]
def run(label,cmd,reason):
    z=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
    assert z.returncode!=0 and not z.stdout and 'Error: '+reason in z.stderr,(label,z.returncode,z.stdout,z.stderr)
    controls.append({'control':label,'exit':z.returncode,'stdout':z.stdout,'stderr':z.stderr,'expected_error':reason})
    print(label, z.returncode, reason)
run('missing_argument',['node',str(checker)],'usage: node verify.cjs base-c49.json')
with tempfile.TemporaryDirectory(dir=p) as t:
    d=pathlib.Path(t); shutil.copyfile(checker,d/'verify.cjs'); shutil.copyfile(p/'delta.json',d/'delta.json'); (d/'bad.json').write_bytes(base.read_bytes()+b'\n')
    run('one_byte_raw_source_mutation',['node',str(d/'verify.cjs'),str(d/'bad.json')],'upstream source pin mismatch')
    from copy import deepcopy
    def mutate(label,fn,reason):
        x=deepcopy(patch);fn(x);(d/'delta.json').write_text(json.dumps(x));run(label,['node',str(d/'verify.cjs'),str(base)],reason)
    mutate('wrong_delta_source_pin',lambda x:x['source'].__setitem__('gitBlob','0'*40),'upstream source pin mismatch')
    mutate('duplicate_product',lambda x:x['add'].__setitem__(-1,x['add'][0]),'product containment 428,457')
    mutate('deleted_core_bit',lambda x:x['add'][0][0][0].__setitem__(0,x['add'][0][0][0][0]|2),'bad core')
    mutate('incorrect_port_count',lambda x:x['counts'].__setitem__(0,str(int(x['counts'][0])+1)),'port counts differ')
    mutate('wrong_endpoint',lambda x:x.__setitem__('q',str(int(x['q'])+1)),'unexpected endpoint or certificate parameters')
    mutate('duplicate_deletion',lambda x:x['remove'].__setitem__(0,x['remove'][1]),'invalid deletion indices')
(p/'controls.json').write_text(json.dumps(controls,indent=2)+'\n')
print('Passed',len(controls),'negative controls.')
print('stdout sha256',hashlib.sha256((p/'cli.stdout').read_bytes()).hexdigest())
print('stderr sha256',hashlib.sha256((p/'cli.stderr').read_bytes()).hexdigest())
print('controls sha256',hashlib.sha256((p/'controls.json').read_bytes()).hexdigest())
```

Original proof credit: Zach Sparks (falsIF.ai), GPT-6.2 and Claude Opus 5.5 assistance as disclosed in the original release; Tilley, Canli, Röhrig, and Deuber–Erdős–Gunderson–Kostochka–Meyer credited for the inherited construction and gluing method. This supplementary CLI replay was carried out by GPT-6.2. Qualifying third-party and full formal verification remain pending.
