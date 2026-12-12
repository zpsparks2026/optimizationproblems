"""Synthetic integration and red controls ONLY; never a physical price replay."""
import base64, importlib.util, json, os, pathlib, subprocess, sys, tempfile, zlib
from fractions import Fraction

here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("hardened", here / "verify_all_hardened.py")
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)
assert __debug__ and sys.flags.isolated

new_template = {
    "status": "PASS_NEW_EXACT_COMPONENTS_ONLY", "target": "1.40096", "source_sha256": "FILL",
    "physical_price_replay": False, "unconditional_claim": False,
    "cover": {"pass": True, "leaves": 135, "chainEndpoints": 2684, "usedPolys": 420, "minStrictSlack": str(w.SLACK)},
    "audit": {"pass": True, "profiles": 28, "polys": 420, "price_node_uses": 3173, "chords": 46584, "bernstein_leaves": 50480, "matrix_gates": 168, "principal_minors": 840},
}
moment_template = {n: {"pass": True, "sturm_roots": 0, "min_bernstein": "1/17"} for n in ("sixth", "V", "L", "gap")}
moment_template.update(controls={"sixth_gap": "-1/19", "rho_gap": "-1/23", "two_point_roots_positive_and_bracket_1": True}, identities="sextic expansion, sharp moment expression, old/new transfer differences, weighted square completion")

def enc(obj):
    return base64.b85encode(zlib.compress(json.dumps(obj).encode()))

def upstream(*, wrong_count=False, fail_cubic=False, fail_price=False):
    groups = [{"nodes": [None] * n} for n in [100]*8 + [197, 119]]
    extra = [{"nodes": [None] * n, "polys": [1]} for n in [110]*18 + [196]]
    if wrong_count:
        groups[0]["nodes"].pop()
    old = [[i, [1]] for i in range(9)]
    return f'''PRICE_DATA={enc(groups)!r}\nEXTRA_PRICES={enc(extra)!r}\nOLD_POLYS={enc(old)!r}\n_cubic=False\ndef cubic_check():\n    global _cubic\n    assert not {fail_cubic!r}, "synthetic cubic failure"\n    _cubic=True\ndef check_prices(groups,extra):\n    assert _cubic, "cubic not called"\n    assert not {fail_price!r}, "synthetic price failure"\n    assert sum(len(g["nodes"]) for g in groups+extra if g["polys"])==3173\n'''.encode()

results = []

def run_case(name, *, expect=None, execute=False, source_bytes=None, node_prefix="", node_mut=None, moment_prefix="", moment_mut=None, post=None):
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td)
        source = p / "upstream.py"
        source.write_bytes(source_bytes if source_bytes is not None else upstream())
        raw = source.read_bytes()
        s = w.sha256(raw)
        packet = p / "packet"; packet.mkdir()
        n = json.loads(json.dumps(new_template)); n["source_sha256"] = s
        if node_mut: node_mut(n)
        js = 'import fs from "node:fs";\n' + node_prefix.replace("ORIGINAL_SOURCE", json.dumps(str(source))).replace("ORIGINAL_MOMENT", json.dumps(str(packet / "moment_transfer.py"))) + '\nconsole.log(JSON.stringify(' + json.dumps(n) + '));\n'
        (packet / "verify_new.mjs").write_text(js)
        m = json.loads(json.dumps(moment_template))
        if moment_mut: moment_mut(m)
        (packet / "moment_transfer.py").write_text('import json\nassert __debug__\n' + moment_prefix + '\nprint(json.dumps(' + repr(m) + '))\n')
        assets = {f.name: w.blob(f.read_bytes()) for f in packet.iterdir()}
        if post: post(source, packet)
        try:
            out = w.run_bound(source, packet, execute=execute, source_sha=s, source_blob=w.blob(raw), assets=assets)
        except Exception as ex:
            if expect is None or expect not in str(ex):
                raise AssertionError((name, expect, str(ex))) from ex
            results.append({"name": name, "outcome": "rejected", "expected": expect})
            return
        if expect is not None:
            raise AssertionError((name, "unexpected pass"))
        assert out["physical_replay"] is execute
        assert out["native_receipt"] is None and out["governor"] is None
        results.append({"name": name, "outcome": "passed (synthetic)"})

# Real isolated Python and Node child processes, but synthetic proof payloads.
os.environ["PYTHONOPTIMIZE"] = "1"
os.environ["NODE_OPTIONS"] = "--require /definitely/missing/module"
run_case("valid preflight, upstream functions deliberately fail if called", source_bytes=upstream(fail_cubic=True))
run_case("synthetic full dispatch and ordered cubic/price calls", execute=True)
run_case("upstream digest changed", expect="upstream identity mismatch", post=lambda s,p:s.write_bytes(b"bad"))
run_case("packet digest changed", expect="packet blob mismatch", post=lambda s,p:(p/"moment_transfer.py").write_text("bad"))
run_case("packet file missing", expect="No such file", post=lambda s,p:(p/"moment_transfer.py").unlink())
run_case("original source/packet mutated after snapshot", execute=True, node_prefix='fs.writeFileSync(ORIGINAL_SOURCE,"bad");fs.writeFileSync(ORIGINAL_MOMENT,"bad");')
run_case("snapshot mutation", expect="snapshot changed", node_prefix='fs.chmodSync(process.argv[2],0o600);fs.appendFileSync(process.argv[2],"#changed");')
run_case("assertion in child with inherited optimize env", expect="synthetic child assertion", moment_prefix='assert False, "synthetic child assertion"')
run_case("Node exit failure", expect="component failed", node_prefix='process.exit(2);')
run_case("malformed JSON", expect="Expecting value", node_prefix='console.log("bad");process.exit(0);')
run_case("wrong status", expect="wrong exact component status", node_mut=lambda n:n.update(status="PASS"))
run_case("wrong target", expect="wrong target/source", node_mut=lambda n:n.update(target="1.40097"))
run_case("wrong source", expect="wrong target/source", node_mut=lambda n:n.update(source_sha256="bad"))
run_case("false physical replay claim", expect="wrong scope", node_mut=lambda n:n.update(physical_price_replay=True))
run_case("false analytic claim", expect="wrong scope", node_mut=lambda n:n.update(unconditional_claim=True))
run_case("cover failure", expect="component failure", node_mut=lambda n:n["cover"].update({"pass":False}))
run_case("wrong coverage", expect="cover scope", node_mut=lambda n:n["cover"].update(leaves=134))
run_case("missing strict slack", expect="minStrictSlack", node_mut=lambda n:n["cover"].pop("minStrictSlack"))
run_case("nonpositive strict slack", expect="strict slack mismatch", node_mut=lambda n:n["cover"].update(minStrictSlack="0"))
run_case("wrong original price count", expect="price scope", node_mut=lambda n:n["audit"].update(price_node_uses=3172))
run_case("wrong majorant count", expect="majorant scope", node_mut=lambda n:n["audit"].update(chords=46583))
run_case("moment gate false", expect="moment gate", moment_mut=lambda n:n["sixth"].update({"pass":False}))
run_case("moment wrong Sturm count", expect="moment gate", moment_mut=lambda n:n["V"].update(sturm_roots=1))
run_case("moment nonpositive Bernstein", expect="moment positivity", moment_mut=lambda n:n["L"].update(min_bernstein="0"))
run_case("moment red control false", expect="moment red controls", moment_mut=lambda n:n["controls"].update(rho_gap="1"))
run_case("moment identity scope mismatch", expect="moment identities scope", moment_mut=lambda n:n.update(identities="other"))
run_case("upstream wrong integration count", execute=True, expect="original integration scope", source_bytes=upstream(wrong_count=True))
run_case("upstream cubic asserts fail", execute=True, expect="synthetic cubic failure", source_bytes=upstream(fail_cubic=True))
run_case("upstream price asserts fail", execute=True, expect="synthetic price failure", source_bytes=upstream(fail_price=True))
# Production CLI uses fixed identities, not the synthetic internal arguments.
for label, flags, msg in [("optimized parent",["-I","-O"],"no optimization"),("nonisolated parent",["-E"],"no optimization"),("mandatory explicit execution mode",["-I"],"one of the arguments")]:
    cp=subprocess.run([sys.executable,*flags,str(here/"verify_all_hardened.py"),"missing-source","missing-packet"],capture_output=True,text=True)
    assert cp.returncode!=0 and msg in cp.stderr and "COMPOSED_NUMERICAL_REPLAY_PASS" not in cp.stdout,(label,cp.stderr)
    results.append({"name":label,"outcome":"rejected","expected":msg})
with tempfile.TemporaryDirectory() as td:
    p=pathlib.Path(td); s=p/"synthetic.py"; s.write_bytes(upstream())
    cp=subprocess.run([sys.executable,"-I",str(here/"verify_all_hardened.py"),str(s),str(p),"--execute"],capture_output=True,text=True)
    assert cp.returncode!=0 and "upstream identity mismatch" in cp.stderr and "COMPOSED_NUMERICAL_REPLAY_PASS" not in cp.stdout
    results.append({"name":"production CLI refuses synthetic source pin","outcome":"rejected","expected":"upstream identity mismatch"})
print(json.dumps({"scope":"synthetic subprocess, pin, output and sequencing controls; no upstream physical data executed", "positive":sum(x["outcome"].startswith("passed") for x in results),"rejected":sum(x["outcome"]=="rejected" for x in results),"cases":results},indent=2))
