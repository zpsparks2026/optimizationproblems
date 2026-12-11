"""Run the pinned upstream price and Wick certificates, not a replacement native receipt."""
import base64, hashlib, json, pathlib, runpy, subprocess, sys, zlib
if not __debug__: raise RuntimeError("assertions must remain enabled")
if len(sys.argv)!=2: raise SystemExit("usage: python3 verify_all.py /path/to/pinned/verify_r3.py")
source=pathlib.Path(sys.argv[1]).resolve()
here=pathlib.Path(__file__).resolve().parent
pin="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"
assert hashlib.sha256(source.read_bytes()).hexdigest()==pin
# The new proof checks use the very same byte-pinned upstream source.
subprocess.run(["node",str(here/"verify_new.mjs"),str(source)],check=True)
subprocess.run([sys.executable,str(here/"moment_transfer.py")],check=True)
d=runpy.run_path(str(source),run_name="falsifai_pinned_source")
decode=lambda x:json.loads(zlib.decompress(base64.b85decode(x)))
groups=decode(d["PRICE_DATA"]); extra=decode(d["EXTRA_PRICES"]); old=dict(decode(d["OLD_POLYS"]))
for i,g in enumerate(groups):
    g["polys"]=old.get(i,[])
    if g["polys"]: g["transfer"]=True
assert len(extra)==19 and sum(bool(g["polys"]) for g in groups)==9
assert sum(len(g["nodes"]) for g in groups)==1116
assert sum(len(g["nodes"]) for g in groups+extra if g["polys"])==3173
d["cubic_check"]()
d["check_prices"](groups,extra)
print("COMPOSED_NUMERICAL_REPLAY_PASS: source price/Wick checks and new exact checks; mathematical argument in README; NOT a native/kernel/Governor receipt.")
