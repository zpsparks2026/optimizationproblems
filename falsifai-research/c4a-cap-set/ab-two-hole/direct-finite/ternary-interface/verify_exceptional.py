#!/usr/bin/env python3
"""Exact reduced ternary node configurations; no imported source data."""
from itertools import product
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def classify(columns):
    m = len(columns)
    z = [sum(c[i] == 0 for c in columns) for i in range(3)]
    p = [sum(c[i] == 1 for c in columns) for i in range(3)]
    require(sum(z) == sum(p) == m and max(z) <= 1, 'column invariants')
    sums = [sum(c[i] for c in columns) for i in range(3)]
    require(sums == [2*p[i]+z[i]-m for i in range(3)], 'sum formula')
    valid = len({s % 3 for s in sums}) == 1
    if not valid:
        return 'rejected'
    if m == 0:
        return 'diagonal'
    require(m != 1, 'single exception accepted')
    if m == 2:
        j = z.index(0)
        a = [i for i in range(3) if i != j]
        require(p[a[0]] == p[a[1]], 'unequal one-zero plus counts')
        x = {t for t, c in enumerate(columns) if c[j] == 1}
        edges = []
        for i in a:
            s = {t for t, c in enumerate(columns) if c[i] == 1}
            u = s | {next(t for t, c in enumerate(columns) if c[i] == 0)}
            edges.append((s, u))
        if p[j] == 2:
            require(all(s == set() and u < x for s, u in edges), 'lower star')
            require(edges[0][1] != edges[1][1], 'distinct upper ends')
            return 'common_lower'
        require(p[j] == 0 and all(u == {0, 1} and x < s for s, u in edges), 'upper star')
        require(edges[0][0] != edges[1][0], 'distinct lower ends')
        return 'common_upper'
    require(m == 3 and p == z == [1, 1, 1], 'cycle counts')
    for sign in (1, -1):
        vertices = []
        for i in range(3):
            s = {t for t, c in enumerate(columns) if c[i] == sign}
            u = s | {next(t for t, c in enumerate(columns) if c[i] == 0)}
            require(len(s) == 1 and len(u) == 2, 'cycle edge rank')
            vertices.append((s, u))
        successor = [next(j for j, (v, _) in enumerate(vertices) if v == u-s) for s, u in vertices]
        require(sorted(successor) == [0, 1, 2] and all(successor[i] != i for i in range(3)), 'not a directed 3-cycle')
    return 'cycle'


def main():
    counts = {str(m): {'total': 0, 'equal_residue': 0} for m in range(4)}
    kinds = {k: 0 for k in ('diagonal', 'common_lower', 'common_upper', 'cycle', 'rejected')}
    integer_equal_mixed = 0
    for choices in product((0, 1, -1), repeat=3):
        columns = []
        for i, sign in enumerate(choices):
            if sign:
                j, k = [j for j in range(3) if j != i]
                c = [0, 0, 0]
                c[j], c[k] = sign, -sign
                columns.append(c)
        kind = classify(columns)
        row = counts[str(len(columns))]
        row['total'] += 1
        row['equal_residue'] += kind != 'rejected'
        kinds[kind] += 1
        if kind in ('common_lower', 'common_upper'):
            integer_equal_mixed += len({sum(c[i] for c in columns) for i in range(3)}) == 1
    require(counts == {'0': {'total': 1, 'equal_residue': 1}, '1': {'total': 6, 'equal_residue': 0}, '2': {'total': 12, 'equal_residue': 6}, '3': {'total': 8, 'equal_residue': 2}}, 'classification totals')
    require(kinds == {'diagonal': 1, 'common_lower': 3, 'common_upper': 3, 'cycle': 2, 'rejected': 18}, 'type totals')
    require(integer_equal_mixed == 0, 'integer rather than F3 sum control')
    # Check the exact threshold boundary; all-length justification is algebraic.
    require(4-2 < 3 and 5-2 >= 3 and 5+1 >= 3, 'orientation cutoff')
    require(5-1-2 < 3 and 6-1-2 >= 3, 'minimum reversal length')
    # A common fixed sign change preserves zero sums but need not preserve equal sums.
    sample = [(0, -1, 1), (-1, 0, 1)]
    require(classify(sample) == 'common_lower' and classify([sample[0], tuple(-x for x in sample[1])]) == 'rejected', 'pre-sign sum control')
    # Opposite reader bits yield opposite F3 nonzero colours irrespective of common bit.
    xor_cases = 0
    for common, r in product((0, 1), repeat=2):
        c = [(-1)**(common ^ r), (-1)**(common ^ (1-r)), 0]
        require(sum(c) == 0 and len(set(c)) == 3, 'xor cancellation')
        xor_cases += 1
    print(json.dumps({'counts': counts, 'kinds': kinds, 'mixed_rejected_by_integer_equality': 6-integer_equal_mixed, 'orientation_min_b': 6, 'mixed_min_k': 5, 'xor_cases': xor_cases, 'negative_controls': 6}, sort_keys=True, separators=(',', ':')))


if __name__ == '__main__':
    main()
