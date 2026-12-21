"""Pinned 0.62582 arithmetic replay; not a universal theorem checker."""
import ast
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PINS = {
    'angular/verify.cjs': '55d33a81a3cab928b964cd7004f1cda53e4d77cc',
    'angular/RESULT.json': 'a421664c90a3e582cfa48b3c439b50523d18c1c9',
    'bonus/check.py': 'e41a9cba47dfee95ffc6d141b8096d8b6aa2704d',
    'bonus/RESULT.json': '89166e1938f12b5ae2ca66f0b5fd54cc285b96d4',
}

def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def blob(data):
    return hashlib.sha1(b'blob ' + str(len(data)).encode('ascii') + b'\0' + data).hexdigest()

def run(command, expected):
    output = subprocess.run(command, cwd=ROOT, check=True, capture_output=True).stdout
    need(output == (ROOT / expected).read_bytes(), 'byte mismatch: ' + expected)
    return json.loads(output)

def bind(source, angular):
    wanted = {'U': 'u', 'T': 't', 'R': 'p'}
    count = 0
    for stmt in ast.parse(source).body:
        if not isinstance(stmt, ast.Assign) or len(stmt.targets) != 1:
            continue
        target = stmt.targets[0]
        if isinstance(target, ast.Name) and target.id in wanted:
            actual = ast.literal_eval(stmt.value)
            floor = angular['floors'][wanted.pop(target.id)]
            expected = [int(floor[k]) for k in sorted(floor, key=int)]
            need(actual == expected, 'unbound coefficient: ' + target.id)
            count += len(actual)
    need(not wanted and count == 33, 'incomplete input binding')
    return count

def main():
    need(not sys.flags.optimize, 'do not disable assertions')
    for name, sha in PINS.items():
        need(blob((ROOT / name).read_bytes()) == sha, 'blob mismatch: ' + name)
    a = run(['node', 'angular/verify.cjs'], 'angular/RESULT.json')
    need(a['coefficientFloors'] == a['oneUnitOvershootsExcluded'] == 33, 'angular coverage')
    source = (ROOT / 'bonus/check.py').read_text()
    matches = bind(source, a)
    for old, new in [('843775272478878', '843775272478879'),
                     ('720495566241476', '720495566241477'),
                     ('785398163397448', '785398163397449')]:
        need(source.count(old) == 1, 'control setup')
        try:
            bind(source.replace(old, new), a)
        except RuntimeError:
            pass
        else:
            raise RuntimeError('tampered coefficient accepted')
    s = run([sys.executable, '-I', 'bonus/check.py'], 'bonus/RESULT.json')
    need(s['alpha'] == '31291/50000', 'wrong endpoint')
    need(s['low']['degree'] == s['high']['degree'] == 62, 'degree')
    need(s['low']['coefficients'] + s['high']['coefficients'] == 315, 'coverage')
    need(min(s['low']['min_floor'], s['high']['min_floor']) > 0, 'strict polynomial margin')
    need(len(s['other_floors']) == 5 and min(s['other_floors']) > 10**9, 'other regions')
    need(Fraction(s['finite_residual']) == Fraction(s['slack'])/2 - 11*Fraction(1,10**8) > 0, 'finite loss arithmetic')
    print(json.dumps({'pinned_files': len(PINS), 'byte_identical_outputs': 2,
                      'coefficient_matches': matches, 'binding_negative_controls': 3,
                      'positive_bernstein_coefficients': 315, 'other_regions': 5,
                      'alpha': s['alpha'], 'finite_residual': s['finite_residual'],
                      'scope': 'author-side arithmetic replay only'}, indent=2))

if __name__ == '__main__':
    main()
