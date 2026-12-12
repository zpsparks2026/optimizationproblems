#!/usr/bin/env python3
"""Hash-pinned author-side replay launcher; never an attestation of review."""
import argparse, hashlib, json, subprocess, sys, tempfile, urllib.request
from pathlib import Path

PUBLIC = ('https://raw.githubusercontent.com/zpsparks2026/optimizationproblems/'
          '98b85ff2bf4cb2706125f7552cd2ae3be7fe9e29/falsifai-research/c4a-cap-set/')
UPSTREAM = ('https://raw.githubusercontent.com/Jacklinge12/capset-capacity-bound/'
            '9e6632aea4ba76622e99885651350e9079aebe4c/certs/')
PINS = {
    'c3.json': (UPSTREAM, '1d9d4ff8c875a97d1369a4a84d3115ce37a845ab'),
    'ordinary-short-replay.py': (PUBLIC, '33f608b7b64b1011df85c9b3235162c092815a58'),
    'SHORT_REPLAY_RESULTS.json': (PUBLIC, '908287b7cd43cc36f4b8ec8b5fa14d33b173b0b6'),
}

def checked(data, wanted):
    actual = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    if actual != wanted:
        raise ValueError('Git blob mismatch: '+actual+' != '+wanted)
    return data

def compare(got, expected):
    # Interpreter version may vary. Every mathematical/provenance field must match.
    g, e = dict(got), dict(expected)
    if not isinstance(g.pop('python', None), str) or not isinstance(e.pop('python', None), str):
        raise ValueError('missing interpreter provenance')
    # Canonical JSON distinguishes Boolean values from integers (True != 1 here).
    canon = lambda v: json.dumps(v, sort_keys=True, separators=(',', ':'))
    if canon(g) != canon(e):
        changed = sorted(k for k in g.keys() | e.keys() if k not in g or k not in e or canon(g[k]) != canon(e[k]))
        raise ValueError('replay differs from archived result: '+str(changed))


def launch(source_dir=None):
    with tempfile.TemporaryDirectory(prefix='cap4a-review-') as tmp:
        t = Path(tmp)
        for name, (base, digest) in PINS.items():
            if source_dir is None:
                with urllib.request.urlopen(base+name, timeout=30) as response:
                    data = response.read(1000001)
            else:
                data = (source_dir/name).read_bytes()
            if len(data)>1000000:
                raise ValueError('unexpected oversized input: '+name)
            (t/name).write_bytes(checked(data, digest))
        checker, source = t/'ordinary-short-replay.py', t/'c3.json'
        expected = json.loads((t/'SHORT_REPLAY_RESULTS.json').read_bytes())
        if hashlib.sha256(checker.read_bytes()).hexdigest() != expected['source_sha256']:
            raise ValueError('checker SHA256 mismatch')
        command = [sys.executable, '-I', '-B', str(checker)]
        result = subprocess.run(command+[str(source)], capture_output=True, timeout=120)
        if result.returncode:
            raise RuntimeError(result.stderr.decode(errors='replace'))
        actual = json.loads(result.stdout)
        compare(actual, expected)
        corrupt = t/'corrupt.json'
        corrupt.write_bytes(source.read_bytes()+b' ')
        rejected = subprocess.run(command+[str(corrupt)], capture_output=True, timeout=120)
        if rejected.returncode == 0 or b'source blob mismatch' not in rejected.stderr:
            raise ValueError('corrupted input was not rejected at source hash check')
        return {'scope': 'author-side cited-theorem replay only; not human review, native certification, or verification of Lu Appendix C',
                'pins': {n:p[1] for n,p in PINS.items()}, 'input_mode': 'online' if source_dir is None else 'offline',
                'archived_fields_match_except_python_version': True, 'corrupted_source_rejected': True,
                'stdout_sha256': hashlib.sha256(result.stdout).hexdigest(), 'replay': actual}


def self_test():
    data = b'hello\n'
    checked(data, 'ce013625030ba8dba906f756967f9e9ca394464a')
    try:
        checked(data+b' ', 'ce013625030ba8dba906f756967f9e9ca394464a')
    except ValueError:
        pass
    else:
        raise RuntimeError('hash control failed')
    compare({'python':'3.13.5','rounds':[True]}, {'python':'3.12.0','rounds':[True]})
    for altered in ({'python':'3.13.5','rounds':[False]}, {'python':'3.13.5','rounds':[1]}, {'python':'3.13.5'}, {'rounds':[True]}):
        try:
            compare(altered, {'python':'3.12.0','rounds':[True]})
        except ValueError:
            pass
        else:
            raise RuntimeError('comparison control failed')
    print('Wrapper helper tests passed; mathematical replay not run by self-test.')

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--fetch', action='store_true')
    mode.add_argument('--input-dir', type=Path)
    mode.add_argument('--self-test', action='store_true')
    a = p.parse_args()
    if a.self_test:
        self_test()
    else:
        print(json.dumps(launch(a.input_dir), indent=2))
