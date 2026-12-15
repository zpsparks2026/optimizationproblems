#!/usr/bin/env python3
"""Exact arithmetic for the new non-strict-capacity transfer only.
Does not verify the inherited alphabet theorem, paths, coefficient semantics,
prior spectral certificates, or the final cap-set record.
"""
from fractions import Fraction as F
import json


def slack(slot_count, denominator):
    # Bernoulli lower bound for (1-1/denominator)^slot_count.
    return (1-F(slot_count, denominator))*(1+F(1,100000))-(1+F(1,200000))


def require(p, msg):
    if not p:
        raise ValueError(msg)


s = slack(138, 10**8)
require(s > 0, 'insufficient shrink margin')
# Two deliberate overstatements of the guaranteed margin must fail.
controls = [slack(138,10**6),slack(994,10**8)]
require(all(x<=0 for x in controls),'control not rejected')
print(json.dumps({'slot_count':138,'shrink':'99999999/100000000',
    'old_slack_factor':'100001/100000','new_slack_factor':'200001/200000',
    'strict_slack':str(s),'overstatement_controls':[str(x) for x in controls],
    'status':'conditional transfer arithmetic only'},sort_keys=True,indent=2))
