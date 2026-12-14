"""Staged upstream validation command. Not run in this invocation.
Use only a qualified, independently admitted existing execution route.
Reads the pinned Du checkout; does not copy or redistribute upstream files.
"""
import argparse, hashlib, json, sys, types
from pathlib import Path
from fractions import Fraction as Q

HASHES = {
 "verify_c10a.py":"cb290404ada6b733af3f0400b3331622a799d74e",
 "head_engine/c10a_head_feupward.cpp":"b85b1f21fe63503ed88449bc7b738b61030f18b3",
 "certificate/cert_exact.json":"d004678ec512416f44a7a30973feeaa608a63425",
 "certificate/c10a_v2_physical.json":"047483ec8440c8ce7e9f420874a43bdddf065df3",
 "certificate/c10a_v2_eng1_p181.json":"cc3c48376b87887d3dc40b27882af8cf54092ef0",
 "certificate/c10a_v2_eng2_p181.json":"451c5042befaf4e5eff96d778aa75af1d9beaa5b",
 "certificate/c10a_v2_tail.json":"958268fddb917f442a15c5e589ab45ce04d1d169",
}
def check(ok,label):
    if not ok:raise ValueError(label)
def blob(raw):return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("base",type=Path,help="upper-bound-exact at Du commit ed68015ea7e61bdfcbac35adeb7af9b971d92245")
    ap.add_argument("mode",choices=["head","tail-parent","tail-tight"])
    ap.add_argument("--threads",type=int,default=1)
    ap.add_argument("--fresh-out",type=Path,default=Path("fresh-head.json"))
    args=ap.parse_args()
    check(1<=args.threads<=4,"bounded worker count")
    source={}
    for p,h in HASHES.items():
        raw=(args.base/p).read_bytes();check(blob(raw)==h,"source blob mismatch: "+p);source[p]=raw
    load=lambda n:json.loads(source["certificate/"+n+".json"])
    spec,phys,eng1,eng2,tail=[load(n) for n in ["cert_exact","c10a_v2_physical","c10a_v2_eng1_p181","c10a_v2_eng2_p181","c10a_v2_tail"]]
    code=source["verify_c10a.py"].decode()
    if args.mode=="tail-tight":
        old='C4_spec = arb(str(Q(spec["parameters"]["C4"])))'
        check(code.count(old)==1,"exact C4 patch anchor")
        code=code.replace(old,"C4_spec = arb(824519)")
    du=types.ModuleType("du_pinned")
    du.__file__=str((args.base/"verify_c10a.py").resolve())
    sys.modules[du.__name__]=du
    exec(compile(code,du.__file__,"exec"),du.__dict__)
    if args.mode=="head":
        fresh=du.recompute_head_cpp(phys,spec,eng1,eng2,cpp_threads=args.threads)
        with args.fresh_out.open("x") as f:json.dump(fresh,f)
        a,b,c=[[du.hex_pair_to_q(pair) for pair in obj["coefficients_hex"]] for obj in [eng1,eng2,fresh]]
        check(len(a)==len(b)==len(c)==1604,"fresh degree count")
        # Overlap alone is not sufficient: use fresh interval containment in the stored hull.
        bad=[k for k,((l,u),(v,w),(x,y)) in enumerate(zip(a,b,c)) if not (min(l,v)<=x<=y<=max(u,w))]
        check(not bad,"fresh intervals extend outside stored hull: "+str(bad))
        print("ALL 1604 fresh intervals contained in stored hull")
    else:
        check(tail["panels"]==2048 and [r["interval"] for r in tail["intervals"]]==list(range(2048)),"original panel partition")
        refined=dict(tail,panels=4096,intervals=[dict(row,interval=2*i+j) for i,row in enumerate(tail["intervals"]) for j in (0,1)])
        du.verify_flint320_tail(spec,phys,refined,prec=320,workers=1)
        print("All 4096 child panels PASS; exact requested C4 comparison PASS")
if __name__=="__main__":main()
