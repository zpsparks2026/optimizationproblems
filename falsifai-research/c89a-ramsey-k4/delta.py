#!/usr/bin/env python3
"""Claude S003 independent replay of the GPT S001 book-mode refinement delta (generic closed-walk evaluator).

Refined step graphon: every base block i is split into equiprobable children by independent Rademacher bits
sigma_r, one per mode r; refined red numerator on (x,y) is R_ij + sum_r A^r_ij sigma_r(x) sigma_r(y).
Claim checked (self-test against a LITERAL refined step graphon by brute force, not assumed):
  S'(red)+S'(blue) = 2^(4m) * (S(R)+S(B) + sum_r Delta_r),  where for a zero-diagonal symmetric A
  Delta(A) = 4 * sum_{closed 3-walks i,j,k} A_ij A_jk A_ki * q_ijk + 3 * sum_{closed 4-walks i,j,k,l} A_ij A_jk A_kl A_li * C_ik,jl,
  q_ijk = sum_l R_il R_jl R_kl - B_il B_jl B_kl,  C_ik,jl = R_ik R_jl + B_ik B_jl,  B = D - R.
Walks are enumerated generically on the support graph of each mode (no book-specific closed form).
Validity: integrality, symmetric zero diagonal, and joint capacity sum_r |A^r_ij| <= min(R_ij, D-R_ij) for all i,j.
Usage: delta.py selftest | delta.py run BASE.json.gz WITNESS_DIR OUT.json
"""
import sys, json, gzip, hashlib, glob, itertools, random, time
from fractions import Fraction
import numpy as np
sys.path.insert(0, __import__("os").path.dirname(__file__))
from recount import S_vertex, D, MASK, BASE_SHA, GPT_DELTA, REPORTED_RED, REPORTED_BLUE

GPT_DELTA_NUM = -155086525571212647257133777661411236585072


def mode_matrix(mode):
    a, b, x = mode["a"], mode["b"], mode["x"]
    E = {}
    def put(i, j, v):
        assert i != j and type(v) is int
        key = (min(i, j), max(i, j))
        assert key not in E, "duplicate edge inside a mode"
        E[key] = v
    put(a, b, x)
    for c, u, v in mode["tips"]:
        put(a, c, u); put(b, c, v)
    return E


def dot3(Rr, i, j, k):
    """exact sum_l R_il R_jl R_kl with int64 digit splitting (rows <= 2^20)."""
    p = Rr[i] * Rr[j]                # <= 2^40
    hi, lo = p >> 20, p & MASK
    return (int(np.dot(hi, Rr[k])) << 20) + int(np.dot(lo, Rr[k]))   # each dot < 2^52


def delta_of_mode(E, R, B, cyc_coef=3):
    adj = {}
    for (i, j), v in E.items():
        if v:
            adj.setdefault(i, {})[j] = v
            adj.setdefault(j, {})[i] = v
    tri = 0
    qcache = {}
    for i in adj:
        for j, aij in adj[i].items():
            for k, ajk in adj[j].items():
                aki = adj[k].get(i)
                if aki is None:
                    continue
                key = tuple(sorted((i, j, k)))
                if key not in qcache:
                    qcache[key] = dot3(R, *key) - dot3(B, *key)
                tri += aij * ajk * aki * qcache[key]
    cyc = 0
    for i in adj:
        for j, aij in adj[i].items():
            for k, ajk in adj[j].items():
                for l, akl in adj[k].items():
                    ali = adj[l].get(i)
                    if ali is None:
                        continue
                    cyc += aij * ajk * akl * ali * (int(R[i, k]) * int(R[j, l]) + int(B[i, k]) * int(B[j, l]))
    return 4 * tri + cyc_coef * cyc


def check_capacity(modes_E, R):
    load = {}
    for E in modes_E:
        for key, v in E.items():
            load[key] = load.get(key, 0) + abs(v)
    worst = None
    for (i, j), s in load.items():
        cap = min(int(R[i, j]), D - int(R[i, j]))
        if s > cap:
            return False, (i, j, s, cap), len(load)
        slack = cap - s
        if worst is None or slack < worst[0]:
            worst = (slack, i, j)
    return True, worst, len(load)


def literal_refined_total(R, modes_E):
    """Build the literal refined step graphon (n * 2^m equal children) and count exactly by brute vertex sums."""
    n, m = R.shape[0], len(modes_E)
    kids = [(i, s) for i in range(n) for s in itertools.product((1, -1), repeat=m)]
    N = len(kids)
    W = np.zeros((N, N), dtype=np.int64)
    for p, (i, s) in enumerate(kids):
        for q, (j, t) in enumerate(kids):
            v = int(R[i, j])
            if i != j:
                key = (min(i, j), max(i, j))
                for r, E in enumerate(modes_E):
                    v += E.get(key, 0) * s[r] * t[r]
            assert 0 <= v <= D
            W[p, q] = v
    return sum(S_vertex(W, p, D) for p in range(N)) + sum(S_vertex(D - W, p, D) for p in range(N))


def selftest():
    rng = random.Random(11)
    done = 0
    wrong_detected = 0
    for trial in range(10):
        n = rng.choice([4, 5, 6])
        L = [[0] * n for _ in range(n)]
        for a in range(n):
            L[a][a] = rng.choice([0, D])
            for b in range(a + 1, n):
                L[a][b] = L[b][a] = rng.choice([rng.randrange(D // 4, 3 * D // 4), D // 2, rng.randrange(D + 1)])
        R = np.array(L, dtype=np.int64); B = D - R
        modes = []
        m = rng.choice([1, 2, 3])
        for _ in range(m):
            a, b = rng.sample(range(n), 2)
            tips = [c for c in range(n) if c not in (a, b)]
            rng.shuffle(tips)
            tips = tips[:rng.randrange(1, len(tips) + 1)]
            modes.append({"a": a, "b": b, "x": rng.randrange(-D // 40, D // 40),
                          "tips": [[c, rng.randrange(-D // 40, D // 40), rng.randrange(-D // 40, D // 40)] for c in tips]})
        Es = [mode_matrix(md) for md in modes]
        ok, _, _ = check_capacity(Es, R)
        if not ok:
            continue
        base = sum(S_vertex(R, i, D) + S_vertex(B, i, D) for i in range(n))
        pred = base + sum(delta_of_mode(E, R, B) for E in Es)
        lit = literal_refined_total(R, Es)
        assert lit == 2 ** (4 * m) * pred, (trial, lit, pred)
        wrong = base + sum(delta_of_mode(E, R, B, cyc_coef=4) for E in Es)
        wrong_detected += (lit != 2 ** (4 * m) * wrong)
        done += 1
    assert done >= 6 and wrong_detected == done
    # negative control: an over-capacity mode is rejected
    R = np.full((4, 4), D // 2, dtype=np.int64)
    bad = [mode_matrix({"a": 0, "b": 1, "x": D // 2 + 1, "tips": []})]
    assert not check_capacity(bad, R)[0]
    return {"literal_refined_graphon_agreements": done, "wrong_cycle_coefficient_rejected": wrong_detected,
            "overcapacity_rejected": True}


def run(base_path, wdir, out_path):
    t0 = time.time()
    bb = open(base_path, "rb").read()
    assert hashlib.sha256(bb).hexdigest() == BASE_SHA
    R = np.array(json.loads(gzip.decompress(bb))["red_probability_numerators"], dtype=np.int64)
    B = D - R
    files = sorted(glob.glob(wdir + "/book_witness_*.json"))
    assert len(files) == 8
    modes = []
    for f in files:
        modes += json.load(open(f))
    Es = [mode_matrix(md) for md in modes]
    ok, info, nedges = check_capacity(Es, R)
    print(f"modes {len(modes)}; distinct perturbed edges {nedges}; joint capacity {'OK' if ok else 'VIOLATED'} {info}", flush=True)
    assert ok
    deltas = [delta_of_mode(E, R, B) for E in Es]
    total = sum(deltas)
    res = {"modes": len(modes), "perturbed_edges": nedges, "capacity_ok": ok, "min_slack": list(info),
           "delta_numerator": str(total), "matches_GPT_S013_delta": total == GPT_DELTA_NUM,
           "positive_modes": sum(1 for d in deltas if d > 0), "seconds": round(time.time() - t0, 1)}
    H = 3840 ** 4 * D ** 6
    E = Fraction(REPORTED_RED + REPORTED_BLUE + total, H)   # base numerators independently recounted in run 48190747938
    res["endpoint_fraction"] = f"{E.numerator}/{E.denominator}"
    res["endpoint_decimal_30"] = str(E.numerator * 10 ** 30 // E.denominator)
    res["endpoint_lt_Iqbal_exact_base"] = E < Fraction(REPORTED_RED + REPORTED_BLUE, H)
    res["endpoint_lt_0.0301388350"] = E < Fraction("0.0301388350")
    json.dump(res, open(out_path, "w"), indent=1)
    for k, v in res.items():
        print(f"RESULT {k} = {v}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        t = time.time(); print("SELFTEST", json.dumps(selftest()), f"{time.time()-t:.1f}s", flush=True)
    else:
        run(*sys.argv[2:5])
