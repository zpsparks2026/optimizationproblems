#!/usr/bin/env python3
"""Lift a failed Boolean-edge condition to actual ternary node words.
This is a witness interface, not a claim that the source table fails.
"""
from itertools import product
import json


def check(ok, message):
    if not ok:
        raise ValueError(message)


def word(b, plus, zero=None):
    plus = set(plus)
    check(plus <= set(range(b)) and (zero is None or (0 <= zero < b and zero not in plus)), 'invalid edge')
    return tuple(0 if j == zero else 1 if j in plus else -1 for j in range(b))


def edge(w):
    check(w.count(0) == 1 and len(w) >= 6, 'not an oriented edge word')
    v = tuple(-x for x in w) if w.count(1) < 3 else w
    s = frozenset(i for i, x in enumerate(v) if x == 1)
    return s, s | {v.index(0)}


def line(ws):
    check(len(ws) == 3 and len(set(ws)) == 3, 'not three distinct words')
    check(all(sum(c) % 3 == 0 for c in zip(*ws)), 'not coordinatewise zero sum')
    check(len({sum(w) % 3 for w in ws}) == 1, 'block sums differ')


def cycle(b, a, i, j, k):
    a = frozenset(a)
    check(len(a) >= 2 and len({i, j, k}) == 3 and not (a & {i,j,k}), 'invalid cycle')
    ws = tuple(word(b, a | {u}, v) for u,v in ((i,j),(j,k),(k,i)))
    line(ws)
    expected = tuple((a | {u}, a | {u,v}) for u,v in ((i,j),(j,k),(k,i)))
    check(tuple(map(edge, ws)) == expected, 'cycle edge lift')
    return ws


def mixed(b, x, i, j):
    x = frozenset(x)
    check(len(x) >= 5 and i != j, 'invalid mixed pair')
    if {i,j} <= x:
        s = x - {i,j}
        ws = (word(b,s,i), word(b,s,j), word(b,x))
        check(edge(ws[0]) == (s,s|{i}) and edge(ws[1]) == (s,s|{j}), 'common-lower lift')
    else:
        check(not (x & {i,j}), 'mixed signs')
        u = x | {i,j}
        ws = (word(b,u-{i},i), word(b,u-{j},j), word(b,x))
        check(edge(ws[0]) == (u-{i},u) and edge(ws[1]) == (u-{j},u), 'common-upper lift')
    line(ws)
    return ws


def lawful_colours(cs):
    return sum(cs)%3 == 0 and len(set(cs)) > 1


def main():
    # Every possible common-plus cardinality at the real minimum source width.
    b = 131
    cycles = reversals = stars = 0
    for n in range(2,b-2):
        ws = cycle(b, range(n), n, n+1, n+2)
        cycles += 1
        if b-2-n < 3:
            rev = tuple(tuple(-x for x in w) for w in ws)
            line(rev)
            check(tuple(map(edge,rev)) == tuple(map(edge,ws)), 'flip normalization')
            reversals += 1
    for k in range(5,b-4):
        mixed(b,range(k),0,1)
        mixed(b,range(k),k,k+1)
        stars += 2
    # Every possible nonzero-colour assignment on a distinct cyclic triple fails.
    cyclic_colour_failures = 0
    for cs in product((1,-1), repeat=3):
        check(not lawful_colours(cs), 'cycle cannot be coloured')
        cyclic_colour_failures += 1
    # For either star, common bit cancels; the varying bit separation is necessary and sufficient.
    mixed_good = mixed_bad = 0
    for side,common,a,bbit in product((0,1), repeat=4):
        cs = ((-1)**(common ^ a), (-1)**(common ^ bbit), 0)
        check(lawful_colours(cs) == (a != bbit), 'mixed iff')
        if a != bbit: mixed_good += 1
        else: mixed_bad += 1
    print(json.dumps({'source_width':131,'cycle_cardinalities':cycles,'orientation_reversal_cardinalities':reversals,'mixed_star_cardinalities':stars,'cycle_colour_failures':cyclic_colour_failures,'mixed_separated_assignments':mixed_good,'mixed_unseparated_assignments':mixed_bad},sort_keys=True,separators=(',',':')))


if __name__ == '__main__':
    main()
