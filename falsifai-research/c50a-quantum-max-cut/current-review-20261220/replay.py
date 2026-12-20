"""Reproduce the current C50 arithmetic certificates; not a universal theorem checker."""
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

def need(condition, message):
    if not condition:
        raise RuntimeError(message)

def git_blob(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()

def run(command, cwd, expected):
    result = subprocess.run(command, cwd=cwd, check=True, capture_output=True, text=True)
    actual = json.loads(result.stdout)
    need(actual == json.loads(expected.read_text()), f"result mismatch: {expected}")
    return actual

def main():
    manifest = json.loads((HERE / "PINS.json").read_text())
    for name, sha in manifest.items():
        path = ROOT / name
        need(git_blob(path.read_bytes()) == sha, f"blob mismatch: {name}")
    angular = HERE / "angular"
    scalar = ROOT / "uniform-slack-20261219"
    a = run(["node", "verify.cjs"], angular, angular / "RESULT.json")
    s = run([sys.executable, "-I", "check.py"], scalar, scalar / "RESULT.json")
    need(a["coefficientFloors"] == a["oneUnitOvershootsExcluded"] == 33, "angular coverage")
    need(s["positive_coefficients"] == s["inverse_identities"] == 315, "scalar coverage")
    wanted = {"U": "u", "T": "t", "R": "p"}
    matches = 0
    for stmt in ast.parse((scalar / "check.py").read_text()).body:
        if not isinstance(stmt, ast.Assign) or len(stmt.targets) != 1:
            continue
        target = stmt.targets[0]
        if isinstance(target, ast.Name) and target.id in wanted:
            actual = ast.literal_eval(stmt.value)
            floor = a["floors"][wanted.pop(target.id)]
            expected = [int(floor[k]) for k in sorted(floor, key=int)]
            need(actual == expected, "unbound coefficient input: " + target.id)
            matches += len(actual)
    need(not wanted and matches == 33, "incomplete input binding")
    print(json.dumps({"pinned_files": len(manifest), "coefficient_matches": matches,
                      "scalar_positive_coefficients": s["positive_coefficients"],
                      "remaining_slack": s["remaining_slack"],
                      "scope": "arithmetic replay only"}, indent=2))

if __name__ == "__main__":
    main()
