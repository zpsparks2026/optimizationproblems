#!/usr/bin/env python3
"""Source-linked replay of original Uyar price proposition O only.
Run only with lawfully obtained pinned source, on authorized isolated host.
Does not execute the upper proof, strong altered caps, or native validation.
"""
import argparse
import base64
import hashlib
import json
import pathlib
import runpy
import time
import zlib

EXPECTED = "c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"


def main():
    if not __debug__:
        raise RuntimeError("do not run with -O")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()
    source = args.source.resolve(strict=True)
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != EXPECTED:
        raise ValueError("pinned source SHA256 mismatch")
    args.out.mkdir(parents=True, exist_ok=False)
    t = time.monotonic()
    # Execute only the exact pinned bytes, not an independently editable path.
    # The original checker uses __file__ to place its temporary compiler files.
    pinned = args.out.resolve() / "private-pinned-source.py"
    pinned.write_bytes(raw)
    try:
        ns = runpy.run_path(str(pinned), run_name="_uyar_pinned_O_only")
        decode = lambda blob: json.loads(zlib.decompress(base64.b85decode(blob)))
        groups = decode(ns["PRICE_DATA"])
        extra = decode(ns["EXTRA_PRICES"])
        old = dict(decode(ns["OLD_POLYS"]))
        for i, group in enumerate(groups):
            group["polys"] = old.get(i, [])
            if group["polys"]:
                group["transfer"] = True
        profiles = [g for g in groups + extra if g["polys"]]
        counts = {"groups": len(groups), "profiles": len(profiles),
                  "physical_rows": sum(len(g["nodes"]) for g in groups),
                  "price_uses": sum(len(g["nodes"]) for g in profiles),
                  "majorants": sum(len(g["polys"]) for g in profiles)}
        if counts != {"groups": 10, "profiles": 28, "physical_rows": 1116,
                      "price_uses": 3173, "majorants": 883}:
            raise RuntimeError(f"unexpected scope: {counts}")
        ns["check_prices"](groups, extra)
        result = {"status": "ORIGINAL_SOURCE_PRICE_CHECK_PASSED", "source_sha256": EXPECTED,
                  "counts": counts, "elapsed_seconds": time.monotonic() - t,
                  "scope": "original Uyar price and original majorant checks only; no native receipt"}
        (args.out / "RESULT.json").write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result), flush=True)
    finally:
        pinned.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
