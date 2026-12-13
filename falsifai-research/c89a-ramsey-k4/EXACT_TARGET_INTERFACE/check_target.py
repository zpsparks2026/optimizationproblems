#!/usr/bin/env python3
"""Conditional scalar comparison only; no graphon data or witness verification."""
import argparse
from fractions import Fraction
import json

# Public mathematical values in catalogue 89a and PR #697.
B = 43133078093193858132940512814247320603077851983207056817218843229588995277024
W = 503316504
D = 2**24
H = W**4 * D**6
BASE = Fraction(B, H)
TARGETS = ('0.0301388301229194', '0.0301388301229195')


def assess(target, upper_correction=None):
    """upper_correction is an independently established upper bound on F_new-F_base."""
    q = Fraction(target)
    if not 0 < q < BASE:
        raise ValueError('Target must be positive and strictly below exact published base density')
    gap = BASE - q
    # If F_new <= BASE + d/H, the largest integer d sufficient is this floor.
    cap = (q.numerator * H // q.denominator) - B
    out = {'target': target, 'exact_base': str(BASE),
           'required_correction_upper_bound': str(-gap),
           'largest_sufficient_integer_correction_at_public_normalization': str(cap)}
    if upper_correction is not None:
        out['supplied_correction_upper_bound'] = str(upper_correction)
        out['conditional_arithmetic_pass'] = BASE + upper_correction <= q
    return out


def self_test():
    assert BASE == Fraction(1347908690412308066654391025445228768846182874475220525538088850924656102407,
                           44723324857499088630017415751205910180002103085636290898536363352672413155328)
    checks = 1
    for t in TARGETS:
        r = assess(t)
        cap = int(r['largest_sufficient_integer_correction_at_public_normalization'])
        exact_boundary = Fraction(t) - BASE
        for d, expected in ((Fraction(cap, H), True), (Fraction(cap+1, H), False),
                            (exact_boundary, True), (exact_boundary+Fraction(1,H), False),
                            (Fraction(0), False)):
            assert assess(t,d)['conditional_arithmetic_pass'] == expected
            checks += 1
    for invalid in ('0', '-0.01', '0.0301388301229196'):
        try:
            assess(invalid)
        except ValueError:
            checks += 1
        else:
            raise AssertionError('accepted noncompetitive target')
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target', choices=TARGETS)
    parser.add_argument('--correction-upper', type=Fraction,
                        help='exact rational upper bound on density correction; not verified by this tool')
    args = parser.parse_args()
    if args.correction_upper is not None and args.target is None:
        parser.error('--correction-upper requires --target')
    print(json.dumps({'scope': 'conditional arithmetic, no witness or record assertion',
                      'self_tests_passed': self_test(),
                      'normalization': str(H),
                      'comparisons': [assess(t,args.correction_upper) for t in
                                      ((args.target,) if args.target else TARGETS)]}, indent=2))
