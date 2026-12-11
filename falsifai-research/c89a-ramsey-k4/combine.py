#!/usr/bin/env python3
"""Cross-check freshly generated evaluator outputs; no input totals assumed."""
import json,sys
from fractions import Fraction
def need(x,msg):
    if not x: raise ValueError(msg)
base,delta,book=[json.load(open(f)) for f in sys.argv[1:4]]
r,b=[int(base[c]["S"]) for c in ("red","blue")]
H=int(base["H"])
x=book["replay"]
d=int(delta["delta_numerator"])
need(H==3840**4*1048576**6,"normalization")
need(base["base_sha256"]=="c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e","base hash")
need(base["aut_sha256"]=="37826c5a19b345c332c3c7c570da2d58328b0b78f8bd0b426af63463ad1d4fa7","automorphism hash")
for c,total in (("red",r),("blue",b)):
    rows=base[c]["per_orbit"]
    need(len(rows)==128 and len(set(row[0] for row in rows))==128 and sum(row[1] for row in rows)==3840,"orbit coverage")
    need(sum(row[1]*int(row[2]) for row in rows)==total,"orbit aggregation")
need(delta["capacity_ok"] is True and delta["modes"]==1920 and x["mode_checks"]==1920,"capacity and coverage")
need(int(x["cubic"])+int(x["quartic"])==d==int(x["delta"]),"independent delta disagreement")
need(x["center_matching_vertices"]==3840 and int(x["child_classes"])==1859836,"witness geometry")
endpoint=Fraction(r+b+d,H)
target=Fraction(544415968719034969018282985262847925446787823673,18063603610809804744643931800845172819844136960000)
need(endpoint==target and endpoint<Fraction("0.03013883499930435"),"endpoint")
print("Exact refined graphon density:",endpoint)
print("Exact improvement over base:",Fraction(-d,H))
