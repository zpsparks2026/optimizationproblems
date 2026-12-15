#!/usr/bin/env python3
"""Independent source-bound replay; obtain Wu's original table separately."""
import hashlib
import itertools
import json
import re
import sys
from functools import lru_cache
from pathlib import Path

EXPECTED_BLOB = '57f231d7846da6195f0bce23b5779efb80757313'
EXPECTED_SHA256 = '735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52'
WIDTHS = (1, 2, 2, 1, 1)
SHIFTS = (0, 1, 3, 5, 6)
RADICES = (1, 2, 10, 50, 100)
BASES = (0, 1, 4, 7, 8)
LOCAL = ({1: 0, 3: 1}, {1: 0, 3: 1, 5: 2, 9: 3, 15: 4})
DIMS = (0, 1, 1, 1, 2)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_edges(raw):
    check(hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest() == EXPECTED_BLOB, 'Git blob mismatch')
    check(hashlib.sha256(raw).hexdigest() == EXPECTED_SHA256, 'SHA256 mismatch')
    masks = list(map(int, re.findall(r'\d+', re.search(r'def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]', raw.decode())[1])))
    check(len(masks) == 200, 'mask count')
    edges = []
    for p, mask in enumerate(masks):
        ds = tuple((p // r) % (2 if w == 1 else 5) for r, w in zip(RADICES, WIDTHS))
        row, blocks = set(), set()
        for d in range(9):
            if not mask & (1 << d):
                continue
            j = max(i for i, base in enumerate(BASES) if base <= d)
            e = ds[j]
            check(sum(DIMS[x] for x in ds) <= 3 and DIMS[e] < WIDTHS[j] and (e == 0 or d == BASES[j]), 'invalid selected edge')
            high = d - BASES[j] + 1 if e == 0 else 4
            row.add(p + (high - e) * RADICES[j])
            blocks.add(j)
        check(mask < 512 and len(row) <= 2 and len(blocks) <= 1, 'row conditions')
        edges.append(row)
    check(sum(map(len, edges)) == 114, 'edge count')
    return edges


@lru_cache(None)
def profile(vectors):
    # Actual vectors vanishing on the earlier rows; no symbolic profile joins.
    p = 0
    for w, s, r in zip(WIDTHS, SHIFTS, RADICES):
        labels = {v >> s & ((1 << w) - 1) for v in vectors if v & ((1 << s) - 1) == 0}
        p += r * LOCAL[w - 1][sum(1 << v for v in labels)]
    return p


def quotient(k):
    remaining = set(range(128)) - k
    cosets, representatives, labels = [], [], {}
    while remaining:
        a = min(remaining)
        coset = frozenset(a ^ v for v in k)
        representatives.append(a)
        for v in coset:
            labels[v] = len(cosets)
        cosets.append(coset)
        remaining.difference_update(coset)
    return cosets, representatives, labels


def run(edges):
    spaces = {frozenset((0,))}
    summary = []
    for rank in range(3):
        nxt = set()
        stats = dict(rank=rank, spaces=len(spaces), vertices=0, unorderedPairs=0,
                     selectedArcs=0, cycleIntersectionTests=0, cycles=0)
        for k in spaces:
            cosets, reps, labels = quotient(k)
            n = len(cosets)
            stats['vertices'] += n
            lower = [profile(k | a) for a in cosets]
            if rank < 2:
                nxt.update(k | a for a in cosets)
            out = [set() for _ in cosets]
            incoming = [set() for _ in cosets]
            # Each quotient plane has 3 nonzero cosets. Visit the plane once,
            # then test its six ordered pairs. This differs from the JS pair loop.
            for i, j in itertools.combinations(range(n), 2):
                h = labels[reps[i] ^ reps[j]]
                if h <= j:
                    continue
                upper = profile(k | cosets[i] | cosets[j] | cosets[h])
                for a, b in itertools.permutations((i, j, h), 2):
                    if upper in edges[lower[a]]:
                        out[a].add(b)
                        incoming[b].add(a)
                        stats['selectedArcs'] += 1
                stats['unorderedPairs'] += 3
            check(stats['unorderedPairs'] >= 0, 'pair count')
            for a, neighbors in enumerate(out):
                for b in neighbors:
                    stats['cycleIntersectionTests'] += 1
                    hit = out[b] & incoming[a]
                    if hit:
                        raise ValueError(('cyclic witness', sorted(k), reps[a], reps[b], reps[min(hit)]))
        summary.append(stats)
        spaces = nxt
    check([r['spaces'] for r in summary] == [1,127,2667], 'subspace coverage')
    for row in summary:
        n = (1 << (7-row['rank']))-1
        check(row['vertices'] == row['spaces']*n and row['unorderedPairs'] == row['spaces']*n*(n-1)//2, 'quotient coverage')
    return summary


def main():
    raw = Path(sys.argv[1]).read_bytes()
    rows = run(read_edges(raw))
    # Exact finite counterexample if every quotient-plane transition is admitted.
    try:
        run([set(range(200)) for _ in range(200)])
    except ValueError as e:
        check('cyclic witness' in str(e), 'unexpected control failure')
        control = str(e)
    else:
        raise ValueError('all-transitions mutation was accepted')
    print(json.dumps({'source_blob': EXPECTED_BLOB, 'source_sha256': EXPECTED_SHA256,
                      'summary': rows, 'unique_profiles': profile.cache_info().currsize,
                      'all_transitions_control': control}, indent=2))


if __name__ == '__main__':
    main()
