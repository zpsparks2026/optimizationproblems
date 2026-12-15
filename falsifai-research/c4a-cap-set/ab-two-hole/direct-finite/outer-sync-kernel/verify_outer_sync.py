#!/usr/bin/env python3
"""Author-side exact source/assembly and finite-state proof controls.

Uses the already verified local signature artifact. Does not re-enumerate rows
or count actual cap points, and does not compile Lean.
"""
import hashlib
import itertools
import json
import pathlib
import re
import sys

ROW_SHA = '57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65'
SIGNATURE_SHA = '9fa982dc214e873aa322167756b3e86ada25c56df314feb7b8b47027b7d9150a'
ORIGINAL_SHA = 'eb5e0d73d1ea93b5a77df7a9d86aa11d15a548139e40e0f8468c1764001d5cbc'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit_shards(rows, original, sharded):
    require(sha(original) == ORIGINAL_SHA, 'original source hash')
    original = original.decode()
    sharded = sharded.decode()
    prefix = original.split('set_option maxRecDepth 100000 in', 1)[0]
    require(sharded.startswith(prefix), 'definitions changed')
    rest = sharded[len(prefix):]
    pattern = (r'theorem localShard_(\d+)_(\d+) :\n'
               r'    rows\.all \(fun b => rows\.all \(fun c => localGood (\d+) (\d+) b c\)\) = true := by\n'
               r'  decide \+kernel\n')
    parsed = [tuple(map(int, m.groups())) for m in re.finditer(pattern, rest)]
    expected = [(l, r, l, r) for l in (0, 1) for r in rows]
    require(parsed == expected, 'shard label/body partition')
    assembly = rest.split('theorem sourceLocalLaw : allGood = true := by\n', 1)[1]
    refs = [tuple(map(int, m.groups())) for m in re.finditer(r'exact localShard_(\d+)_(\d+)\n', assembly)]
    require(refs == [(l,r) for l in (0,1) for r in rows], 'assembly order')
    require(assembly.count('rcases ha with ' + ' | '.join(['rfl']*len(rows))) == 2, 'membership cases')
    require(rest.count('decide +kernel') == 54, 'kernel leaves')
    return {'independently_parsed_shards': len(parsed), 'assembly_references': len(refs),
            'all_actual_layout_row_pairs': True, 'definition_bytes_preserved': len(prefix.encode())}


def rank(i):
    return 0 if i == 2 else 2 if i == 1 else 1


def macro_certificate(signatures):
    # This uses the previous exact local table, not fresh row enumeration.
    layouts = []
    for l in ('0','1'):
        cell = {}
        for edge, v in signatures[l].items():
            i, o = map(int, edge.split('->'))
            require(0 <= i <= 3 and 0 <= o <= 3, 'bad count')
            require(rank(i) <= rank(o), 'decreasing rank')
            if rank(i) == rank(o):
                if i in (0,3):
                    require(v['nonidentical'] == 0, 'nonidentical diagonal')
                else:
                    require(i == o and v['blocker'] == 0, 'offdiag blocker or count change')
                    require(v[f'max_S{i}'] <= 0, 'positive offdiag score')
            cell[(i,o)] = v
        layouts.append(cell)
    reports = []
    for root in range(4):
        # Aggregate count walks, deliberately not actual row words.
        ways = {root: 1}
        for l in [0]*14 + [1]*14:
            nxt = {}
            for (i,o) in layouts[l]:
                if rank(i) == rank(o) == rank(root):
                    nxt[o] = nxt.get(o, 0) + ways.get(i, 0)
            ways = nxt
        require(ways.get(root,0) > 0, 'unexpected empty root class')
        if root in (1,2):
            bound = 14*(layouts[0][root,root][f'max_S{root}'] +
                        layouts[1][root,root][f'max_S{root}'])
            require(bound <= 0, 'bad closed score bound')
            reports.append({'root_count':root,'constant_rank_count_walks':ways[root],
                            'blockers_possible':False,'aggregate_relevant_score_upper':bound,
                            'admission_impossible':True})
        else:
            reports.append({'root_count':root,'constant_rank_count_walks':ways[root],
                            'all_rows_diagonal':True})
    return reports


def puncture_closure(drop=None):
    # The weakest abstract premises in the Lean two-pass proof. E=True means
    # all three macros agree. Equality is only required to exclude count 1,
    # not count 2; this is deliberately weaker than actual equality.
    local = []
    for L,R,E in itertools.product(range(4),range(4),(False,True)):
        if drop != 'local' and L != 2 and R != 2 and not E:
            continue
        if drop != 'equal_left' and E and L == 1:
            continue
        if drop != 'equal_right' and E and R == 1:
            continue
        local.append((L,R,E))
    witnesses = {}
    for L,R,E in local:
        if L != 2 or drop == 'left':
            witnesses.setdefault((R,not E), [(L,R,E)])
    initial = len(witnesses)
    rounds = 0
    transitions = 0
    while True:
        nxt = dict(witnesses)
        for (prev,bad),path in witnesses.items():
            for L,R,E in local:
                linked = (L == prev) if drop == 'complement' else (L+prev == 3)
                if linked:
                    transitions += 1
                    nxt.setdefault((R,bad or not E),path+[(L,R,E)])
        rounds += 1
        if set(nxt) == set(witnesses):
            break
        witnesses = nxt
        require(rounds <= 8, 'finite-state closure failed')
    bad = [path for (R,nonidentical),path in witnesses.items()
           if nonidentical and (R != 2 or drop == 'right')]
    return {'local_states':len(local),'initial_states':initial,
            'reachable_states':sorted([list(s) for s in witnesses]),
            'closure_rounds':rounds,'transition_checks':transitions,
            'bad_terminal_reachable':bool(bad),
            'counterexample':min(bad,key=lambda p:(len(p),p)) if bad else None}


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: verify_outer_sync.py rows.txt original.lean sharded.lean pair-results.json')
    rows_b, original, sharded, sig_b = [pathlib.Path(x).read_bytes() for x in sys.argv[1:]]
    require(sha(rows_b)==ROW_SHA and sha(sig_b)==SIGNATURE_SHA, 'pinned inputs changed')
    rows = list(map(int,rows_b.split()))
    audit = audit_shards(rows,original,sharded)
    controls = {}
    s = sharded.decode()
    first = rows[0]
    second = rows[1]
    variants = {
        'definition_mutation': s.replace('def bit (r k : Nat)', 'def bit (r q : Nat)',1),
        'wrong_row_in_shard_body': s.replace(f'localGood 0 {first} b c',f'localGood 0 {second} b c',1),
        'wrong_assembly_reference': s.replace(f'exact localShard_0_{first}',f'exact localShard_0_{second}',1),
        'missing_kernel_leaf': s.replace('decide +kernel','decide',1),
    }
    for name,mutant in variants.items():
        try:
            audit_shards(rows,original,mutant.encode())
        except (ValueError,IndexError):
            controls[name] = True
        else:
            raise ValueError('mutation survived: '+name)
    macro = macro_certificate(json.loads(sig_b)['signatures'])
    closure = puncture_closure()
    require(not closure['bad_terminal_reachable'], 'global recovery counterexample')
    negative = {name:puncture_closure(name) for name in ('left','right','complement','local','equal_left','equal_right')}
    require(all(v['bad_terminal_reachable'] for v in negative.values()),'negative control did not fail')
    print(json.dumps({'assembly':audit,'assembly_controls':controls,'macro_root_classes':macro,
                      'global_finite_state_proof':closure,'global_negative_controls':negative,
                      'scope':'conditional local-law interface; not a Lean receipt or finite cap bound',
                      'lean_compiled':False},indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
