"""Source-pinned ordinary replay wrapper; not a native, kernel or Governor receipt.
Usage: python3 -I -B verify_all_hardened.py UPSTREAM.py PACKET_DIR --execute
Use --preflight instead of --execute for the two new exact components only.
The original source is obtained by the operator; no upstream bytes are bundled.
"""
import argparse, base64, hashlib, json, os, pathlib, runpy, subprocess, sys, tempfile, zlib
from fractions import Fraction

SOURCE_SHA256 = "c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"
SOURCE_BLOB = "7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc"
PACKET_COMMIT = "d2c03041e81112d0070615995fb774179a6906bb"
ASSETS = {
    "verify_new.mjs": "802a23fb80421ba0e74c5f038d7f80d56f2617e1",
    "extract-r3-nodes.mjs": "65c665f8b5097d13a329823794f79b380814d88c",
    "replay-frozen-cover.mjs": "9527a2f231ac0841f7169876f6a6d957ecf860e8",
    "audit-r3-majorants.mjs": "2aef72e7fb1ac30e90a11d5ff73729a9a15f3a6b",
    "composition.mjs": "6eb594015123e70a23b273cb9010ece8b26050d4",
    "packet.json": "f0dfc58b5015f5fff902fcdd9435f7f0387908f5",
    "leaves-a.json": "b40712b6945f8536d8fa4d37fb096227b24b8ca3",
    "leaves-b.json": "03a68eb3d3c39e9ce34ad14de7c20219b66dde5d",
    "moment_transfer.py": "76638d9d761ecfa3efa9327721281aeb5c216cd2",
}
SLACK = Fraction(445731151101451, 21890000000000000000000000)

def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def sha256(b):
    return hashlib.sha256(b).hexdigest()

def blob(b):
    return hashlib.sha1(b"blob " + str(len(b)).encode("ascii") + b"\0" + b).hexdigest()

def snapshot(source, packet, dst, *, source_sha, source_blob, assets):
    """Read each input once, verify immutable identities, then use only these bytes."""
    b = source.read_bytes()
    need(sha256(b) == source_sha and blob(b) == source_blob, "upstream identity mismatch")
    payloads = {"verify_r3.py": b}
    for name, expected in assets.items():
        v = (packet / name).read_bytes()
        need(blob(v) == expected, "packet blob mismatch: " + name)
        payloads[name] = v
    digests = {}
    for name, v in payloads.items():
        p = dst / name
        p.write_bytes(v)
        p.chmod(0o400)
        digests[name] = sha256(v)
    return digests

def intact(dst, digests):
    for name, expected in digests.items():
        need(sha256((dst / name).read_bytes()) == expected, "snapshot changed: " + name)

def run_json(cmd, dst, env):
    cp = subprocess.run(cmd, cwd=dst, env=env, text=True, capture_output=True, check=False)
    if cp.returncode != 0:
        raise RuntimeError(f"component failed ({cp.returncode}): {cmd[0]}\n{cp.stderr}\n{cp.stdout}")
    return json.loads(cp.stdout)

def check_new(out, source_sha):
    need(out.get("status") == "PASS_NEW_EXACT_COMPONENTS_ONLY", "wrong exact component status")
    need(out.get("target") == "1.40096" and out.get("source_sha256") == source_sha, "wrong target/source")
    need(out.get("physical_price_replay") is False and out.get("unconditional_claim") is False, "wrong scope")
    c, a = out["cover"], out["audit"]
    need(c.get("pass") is True and a.get("pass") is True, "component failure")
    need(c.get("leaves") == 135 and c.get("chainEndpoints") == 2684 and c.get("usedPolys") == 420, "cover scope")
    need(Fraction(c["minStrictSlack"]) == SLACK and SLACK > 0, "strict slack mismatch")
    need(a.get("profiles") == 28 and a.get("polys") == 420 and a.get("price_node_uses") == 3173, "price scope")
    need(a.get("chords") == 46584 and a.get("bernstein_leaves") == 50480 and a.get("matrix_gates") == 168 and a.get("principal_minors") == 840, "majorant scope")

def check_moments(out):
    for name in ("sixth", "V", "L", "gap"):
        q = out[name]
        need(q.get("pass") is True and type(q.get("sturm_roots")) is int and q["sturm_roots"] == 0, "moment gate: " + name)
        need(Fraction(q["min_bernstein"]) > 0, "moment positivity: " + name)
    q = out["controls"]
    need(Fraction(q["sixth_gap"]) < 0 and Fraction(q["rho_gap"]) < 0 and q.get("two_point_roots_positive_and_bracket_1") is True, "moment red controls")
    need(out.get("identities") == "sextic expansion, sharp moment expression, old/new transfer differences, weighted square completion", "moment identities scope")

def original_checks(src):
    need(__debug__, "assertions disabled in upstream interpreter")
    d = runpy.run_path(str(src), run_name="falsifai_pinned_source")
    def decode(x):
        return json.loads(zlib.decompress(base64.b85decode(x)))
    groups, extra, old = decode(d["PRICE_DATA"]), decode(d["EXTRA_PRICES"]), dict(decode(d["OLD_POLYS"]))
    for i, g in enumerate(groups):
        g["polys"] = old.get(i, [])
        if g["polys"]:
            g["transfer"] = True
    need(len(groups) == 10 and len(extra) == 19 and sum(bool(g["polys"]) for g in groups) == 9, "original profile scope")
    need(sum(len(g["nodes"]) for g in groups) == 1116, "original integration scope")
    need(sum(len(g["nodes"]) for g in groups + extra if g["polys"]) == 3173, "original price scope")
    d["cubic_check"]()
    d["check_prices"](groups, extra)

def run_bound(source, packet, *, execute, source_sha, source_blob, assets):
    """Internal testable implementation; production CLI supplies fixed pins only."""
    need(__debug__ and sys.flags.isolated == 1, "run with python3 -I -B (no optimization)")
    with tempfile.TemporaryDirectory(prefix="falsifai-10b-") as td:
        dst = pathlib.Path(td)
        digests = snapshot(source, packet, dst, source_sha=source_sha, source_blob=source_blob, assets=assets)
        src = dst / "verify_r3.py"
        env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON") and k not in {"NODE_OPTIONS", "NODE_PATH", "NODE_V8_COVERAGE"}}
        new = run_json(["node", str(dst / "verify_new.mjs"), str(src)], dst, env)
        check_new(new, source_sha)
        intact(dst, digests)
        moment = run_json([sys.executable, "-I", "-B", str(dst / "moment_transfer.py")], dst, env)
        check_moments(moment)
        intact(dst, digests)
        if execute:
            original_checks(src)
            intact(dst, digests)
        return {"status": "COMPOSED_NUMERICAL_REPLAY_PASS" if execute else "PREFLIGHT_COMPONENTS_ONLY", "source_sha256": source_sha, "packet_commit": PACKET_COMMIT, "snapshot_sha256": digests, "strict_slack": str(SLACK), "physical_replay": execute, "native_receipt": None, "kernel_certified": False, "governor": None, "scope": "ordinary numerical components; analytic theorem and human review separate"}

def main():
    need(__debug__ and sys.flags.isolated == 1, "run with python3 -I -B (no optimization)")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=pathlib.Path)
    ap.add_argument("packet", type=pathlib.Path)
    m = ap.add_mutually_exclusive_group(required=True)
    m.add_argument("--preflight", action="store_true")
    m.add_argument("--execute", action="store_true")
    a = ap.parse_args()
    print(json.dumps(run_bound(a.source.resolve(), a.packet.resolve(), execute=a.execute, source_sha=SOURCE_SHA256, source_blob=SOURCE_BLOB, assets=ASSETS), indent=2))

if __name__ == "__main__":
    main()
