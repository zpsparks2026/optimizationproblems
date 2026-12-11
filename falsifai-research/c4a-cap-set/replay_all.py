#!/usr/bin/env python3
"""Offline orchestration of the pinned 4a author-side certificate programs.
No network, Lean, native receipt, or mathematical judgment is implied.
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def git_blob(data):
    return hashlib.sha1(b'blob ' + str(len(data)).encode('ascii') + b'\0' + data).hexdigest()


def verify_file(root, item):
    name = item['file']
    require(Path(name).name == name, 'unsafe filename: ' + name)
    path = root / name
    raw = path.read_bytes()
    require(len(raw) == item['bytes'], 'byte length mismatch: ' + str(path))
    require(git_blob(raw) == item['blob'], 'Git blob mismatch: ' + str(path))
    return path.resolve()


def selected(value, fields):
    return {name: value[name] for name in fields}


def run_json(command, cwd, output, timeout):
    p = subprocess.run(command, cwd=cwd, capture_output=True, timeout=timeout, check=False)
    output.write_bytes(p.stdout)
    output.with_suffix('.stderr').write_bytes(p.stderr)
    require(p.returncode == 0, 'nonzero return: ' + ' '.join(command))
    return json.loads(p.stdout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--node', default='node')
    parser.add_argument('--timeout', type=int, default=180, help='per-command seconds')
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    archive = args.archive.resolve()
    manifest_raw = (archive / 'SOURCE_MANIFEST.json').read_bytes()
    require(git_blob(manifest_raw) == 'b942900c9b24f1954aec531c1fb295d57e93deba', 'manifest blob mismatch')
    manifest = json.loads(manifest_raw)
    require(manifest['schema'] == 'falsifai.cap-set-public-reproduction.v1', 'manifest schema')
    require(manifest['archiveCommit'] == '0524d074aac537f55dcb2df2d87ddaa32e5b612d', 'archive commit')
    require(len(manifest['files']) == 39, 'archive file count')
    require(len({f['file'] for f in manifest['files']}) == 39, 'duplicate archive names')
    require(len(manifest['sources']) == 4, 'source count')
    for f in manifest['files']:
        verify_file(archive, f)
    inputs = {f['key']: verify_file(args.sources.resolve(), f) for f in manifest['sources']}
    require(set(inputs) == {'gadget', 'geometry', 'matching', 'readers'}, 'source keys')
    print('39 archived files and 4 external sources: byte/hash checks passed', flush=True)
    if args.check_only:
        return
    require(args.out is not None, '--out required for actual replay')
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    def read(name):
        return json.loads((archive / name).read_bytes())
    def run(name, *argv):
        print('running ' + name, flush=True)
        return run_json([args.node, str(archive / name), *map(str, argv)], archive,
                        out / (name + '.json'), args.timeout)
    def compare(actual, expected, label):
        require(actual == expected, 'replay mismatch: ' + label)
    compare(run('minimal-certificate.cjs', inputs['gadget']), read('CLI_REPLAY.json'), 'minimal')
    compare(run('coordinator_replay.cjs', inputs['gadget']), read('COORDINATOR_CLI_REPLAY.json'), 'coordinator')
    compare(run('finite-witness.cjs', archive), read('FINITE_WITNESS_RESULTS.json'), 'finite witness')
    compare(run('sync-automaton.cjs', inputs['gadget']), read('SYNC_AUTOMATON_RESULTS.json'), 'synchronization')
    compare(run('geometry-certificate.cjs', inputs['geometry']), read('GEOMETRY_RESULTS.json')['results'], 'geometry')
    compare(run('matching-graph-audit.cjs', inputs['matching']), read('MATCHING_GRAPH_RESULTS.json')['tables'], 'matching')
    compare(run('rank-reader-audit.cjs'), read('RANK_READER_RESULTS.json')['results'], 'rank reader')
    eta = run('orientation-free-eta.cjs', inputs['matching'])
    eta_fields = ['sourceRows', 'coefficients', 'shortRanks', 'uniformForAllIntegerAritiesAtLeast', 'statedArities', 'worstCaseB144']
    compare(selected(eta, eta_fields), selected(read('ORIENTATION_FREE_ETA_RESULTS.json'), eta_fields), 'eta')
    require(all(eta['controls'].values()) and 'undetected' not in eta['mutation'], 'eta controls')
    hist = run('source-syndrome.cjs', inputs['matching'], inputs['readers'])
    expected = read('ROW_NULLSPACE_RESULTS.json')['out']
    compare(selected(hist, expected), expected, 'histogram summary')
    hist_path = out / 'source-syndrome.cjs.json'
    raw = hist_path.read_bytes()
    require(git_blob(raw.removesuffix(b'\n')) == '997f842a207420570ceae3cc4d907198942e27a2', 'full histogram output blob')
    occ = run('positive-occupancy-count.cjs', hist_path, archive / 'ORIENTATION_PATHS.json')
    fields = ['specs', 'evals', 'maxStates', 'tinyTests', 'tinyTuples', 'edges', 'results']
    compare(selected(occ, fields), selected(read('POSITIVE_OCCUPANCY_RESULTS.json'), fields), 'occupancy')
    report = {'status': 'PASS', 'commands': 10, 'archive_files': 39, 'external_sources': 4,
              'scope': 'author-side exact computational replay only; not human review or native/kernel certification'}
    (out / 'REPORT.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
