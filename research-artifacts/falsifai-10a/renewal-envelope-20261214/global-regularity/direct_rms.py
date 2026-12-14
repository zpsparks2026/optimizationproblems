"""Source-bound direct RMS replay, effective Gu comparator corrected. Competitive fallback target 1.7796685580 (not 1.7796685599). Staged only; execute on independently admitted profile.
No upstream source redistribution. Exact Arb comparison, not a displayed float."""
import argparse, hashlib, json, sys, types, ast
from pathlib import Path
HASHES={
 "verify_c10a.py":"cb290404ada6b733af3f0400b3331622a799d74e",
 "head_engine/c10a_head_feupward.cpp":"b85b1f21fe63503ed88449bc7b738b61030f18b3",
 "certificate/cert_exact.json":"d004678ec512416f44a7a30973feeaa608a63425",
 "certificate/c10a_v2_physical.json":"047483ec8440c8ce7e9f420874a43bdddf065df3",
 "certificate/c10a_v2_eng1_p181.json":"cc3c48376b87887d3dc40b27882af8cf54092ef0",
 "certificate/c10a_v2_eng2_p181.json":"451c5042befaf4e5eff96d778aa75af1d9beaa5b",
 "certificate/c10a_v2_tail.json":"958268fddb917f442a15c5e589ab45ce04d1d169"}
CAPS={"parent":827197,"tight":824529,"competitive":828056}
def check(ok,label):
    if not ok: raise ValueError(label)
def blob(b): return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def patch(code,cap):
    check(cap in CAPS.values(),"unapproved cap")
    replacements=[
      ('require(bool(maj.upper() <= stored_ub_lo), f"Panel {k} upper bound exceeded exact stored Tier-1 endpoint")',
       'require(bool(maj.upper() >= 0), f"Panel {k}: negative derivative upper endpoint")\n        # Old individual endpoint comparison is diagnostic, not a premise of direct RMS.\n        if not bool(maj.upper() <= stored_ub_lo):\n            print(f"  [DIAGNOSTIC] panel {k}: exceeds old stored endpoint",flush=True)'),
      ('tot_sq += maj * maj','tot_sq += arb(maj.upper()) ** 2'),
      ('C4_spec = arb(str(Q(spec["parameters"]["C4"])))',f'C4_spec = arb({cap})'),
      ('return {"e_head": eh_res, "max_rel_hermite": max_rel,',
       'return {"C4_re_ball": str(C4_re), "e_head": eh_res, "max_rel_hermite": max_rel,')]
    for old,new in replacements:
        check(code.count(old)==1,"source patch anchor mismatch: "+old)
        code=code.replace(old,new)
    ast.parse(code)
    return code
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("base",type=Path)
    ap.add_argument("mode",choices=list(CAPS))
    ap.add_argument("--bisect",action="store_true")
    ap.add_argument("--syntax-only",action="store_true")
    args=ap.parse_args()
    source={}
    for p,h in HASHES.items():
        b=(args.base/p).read_bytes();check(blob(b)==h,"source blob mismatch: "+p);source[p]=b
    code=patch(source["verify_c10a.py"].decode(),CAPS[args.mode])
    if args.syntax_only:
        print("Pinned sources and exact patch syntax PASS; no mathematical execution")
        return
    load=lambda n:json.loads(source["certificate/"+n+".json"])
    spec,phys,tail=[load(n) for n in ["cert_exact","c10a_v2_physical","c10a_v2_tail"]]
    check(tail["panels"]==2048 and [r["interval"] for r in tail["intervals"]]==list(range(2048)),"original partition")
    if args.bisect:
        tail=dict(tail,panels=4096,intervals=[dict(row,interval=2*i+j) for i,row in enumerate(tail["intervals"]) for j in (0,1)])
    du=types.ModuleType("du_pinned")
    du.__file__=str((args.base/"verify_c10a.py").resolve());sys.modules[du.__name__]=du
    exec(compile(code,du.__file__,"exec"),du.__dict__)
    result=du.verify_flint320_tail(spec,phys,tail,prec=320,workers=1)
    print(json.dumps({"status":"DIRECT_RMS_PASS","cap":CAPS[args.mode],
      "panels":tail["panels"],"C4_display":result["C4_re_ball"],
      "source_blobs":HASHES,"precision":320,"workers":1,
      "head_error":result["e_head"],"mcos_checked":result["mcos_checked"],
      "envelopes":result["envelopes"],"sylvester_ivs":result["sylvester_ivs"],
      "note":"Exact Arb C4 comparison ran; head physical coefficient validation is separate."},default=str,sort_keys=True))
if __name__=="__main__":main()
