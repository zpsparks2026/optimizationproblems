#!/usr/bin/env python3
"""Reconstruct the pinned local-law source; replace only its final kernel proof.

The row list is not distributed. The generated source is a draft to be compiled
on an independently admitted Lean 4.36.0 execution route.
"""
import hashlib
import json
import pathlib
import subprocess
import sys

ROW_SHA = '57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65'
EMITTER_SHA = '35507e5aafedfe260bc1c35bb13af239155ad7235d01900c80247b357f2d0991'
ORIGINAL_SHA = 'eb5e0d73d1ea93b5a77df7a9d86aa11d15a548139e40e0f8468c1764001d5cbc'
OLD_END = '''set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem sourceLocalLaw : allGood = true := by decide +kernel

#print axioms sourceLocalLaw

end Tao4aPairCompletion
'''


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def generate(rows_bytes, original_source):
    require(sha(rows_bytes) == ROW_SHA, 'row input hash mismatch')
    require(sha(original_source) == ORIGINAL_SHA, 'generated original source hash mismatch')
    rows = [int(r) for r in rows_bytes.split()]
    require(len(rows) == len(set(rows)) == 27, 'not the 27-row input')
    require(all(0 <= r < 256 for r in rows), 'invalid row')
    original = original_source.decode('utf-8')
    require(original.endswith(OLD_END), 'unexpected original theorem suffix')
    prefix = original[:-len(OLD_END)]
    chunks = [prefix]
    shard_names = []
    for layout in (0, 1):
        for row in rows:
            name = f'localShard_{layout}_{row}'
            shard_names.append(name)
            chunks.append(f'''set_option maxRecDepth 100000 in
set_option maxHeartbeats 2000000 in
theorem {name} :
    rows.all (fun b => rows.all (fun c => localGood {layout} {row} b c)) = true := by
  decide +kernel

''')
    chunks.append('''theorem sourceLocalLaw : allGood = true := by
  unfold allGood
  apply List.all_eq_true.mpr
  intro l hl
  apply List.all_eq_true.mpr
  intro a ha
  have hL : l = 0 ∨ l = 1 := by simpa using hl
  simp [rows] at ha
  rcases hL with rfl | rfl
''')
    for layout in (0, 1):
        chunks.append('  · rcases ha with ' + ' | '.join(['rfl']*len(rows)) + '\n')
        for row in rows:
            chunks.append(f'    · exact localShard_{layout}_{row}\n')
    chunks.append('\n#print axioms sourceLocalLaw\n\nend Tao4aPairCompletion\n')
    output = ''.join(chunks).encode('utf-8')
    require(output.startswith(prefix.encode()), 'definition preservation failed')
    require(len(shard_names) == len(set(shard_names)) == 54, 'shard partition failed')
    require(output.count(b'decide +kernel') == 54, 'unexpected kernel leaf count')
    for name in shard_names:
        require(output.count(f'theorem {name} '.encode()) == 1, 'missing/duplicate shard')
        require(output.count(f'exact {name}\n'.encode()) == 1, 'missing/duplicate assembly reference')
    return output, dict(original_source_sha256=sha(original_source),
                        definitions_sha256=sha(prefix.encode()),
                        sharded_source_sha256=sha(output),
                        shard_count=len(shard_names), checks_per_shard=27**2,
                        exact_domain_size=2*27**3,
                        changed_only_final_theorem=True,
                        lean_compiled=False)


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: shard_signature.py ORIGINAL_EMITTER.py rows.txt > SyncSignature.lean')
    emitter = pathlib.Path(sys.argv[1])
    rows = pathlib.Path(sys.argv[2]).read_bytes()
    require(sha(emitter.read_bytes()) == EMITTER_SHA, 'pinned emitter hash mismatch')
    require(sha(rows) == ROW_SHA, 'row input hash mismatch')
    original = subprocess.check_output([sys.executable, str(emitter)], input=rows)
    output, report = generate(rows, original)
    print(json.dumps(report, sort_keys=True), file=sys.stderr)
    sys.stdout.buffer.write(output)


if __name__ == '__main__':
    main()
