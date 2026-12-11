#!/usr/bin/env python3
"""Claude S003 independent exact recount of the monochromatic-K4 numerators of an equal-weight step graphon.

Method (deliberately different from GPT S014-S018):
  S(M) = sum_{i,j,k,l} M_ij M_ik M_il M_jk M_jl M_kl      (ordered labels, repeats included)
       = sum_i S_i,  S_i = sum_{k,l} (M_ik M_il M_kl) * N^(i)_kl,  N^(i) = M^T diag(M_i.) M.
  S_i is constant on vertex orbits of Aut(M) (any automorphism g gives S_{g(i)} = S_i), so
  S = sum over vertex-orbit representatives r of |orbit(r)| * S_r.  No pair-orbit masses are used.
  N^(i) is computed exactly as 2^20 * (P_hi^T A) + (P_lo^T A) with float64 GEMMs whose every product
  and partial sum is a nonnegative integer < 2^53 (asserted from the input bounds), hence exact in
  IEEE binary64 regardless of BLAS summation order or FMA use. The final contraction uses base-2^20
  digits with int64 row sums (< 2^52) and Python big integers.  No floating rounding, no CRT, no sampling.

Usage:
  recount.py selftest
  recount.py run BASE.json.gz AUTOMORPHISMS.json OUT.json
"""
import sys, json, gzip, hashlib, time, random
from fractions import Fraction
import numpy as np

BASE_SHA = "c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e"
AUT_SHA = "37826c5a19b345c332c3c7c570da2d58328b0b78f8bd0b426af63463ad1d4fa7"
D = 2 ** 20
MASK = D - 1
# Values reported upstream / recorded by GPT (comparison only, never used as inputs to the count).
REPORTED_RED = 4347525749574714773367495662280747417382535450880
REPORTED_BLUE = 4363129905016370302137679359058597051177306312960
S018_MOD80 = {"red": 109213130640652118937856, "blue": 53750525488420676587776}
IQBAL_DECIMAL = "0.030138835535903140049"
GPT_DELTA = Fraction(-155086525571212647257133777661411236585072,
                     289017657772956875914302908813522765117506191360000)
GPT_ENDPOINT = Fraction(544415968719034969018282985262847925446787823673,
                        18063603610809804744643931800845172819844136960000)


def S_vertex(M, i, dmax):
    """Exact S_i for integer matrix M (np.int64, entries in [0,dmax], dmax <= 2^20)."""
    n = M.shape[0]
    assert dmax <= D and n <= 4096
    K = np.flatnonzero(M[i])
    if K.size == 0:
        return 0
    A = M[np.ix_(K, K)]                       # int64, <= 2^20
    d = M[i, K]                               # int64, <= 2^20
    P = d[:, None] * A                        # <= 2^40 exactly
    Phi = P >> 20                             # <= 2^20
    Plo = P & MASK                            # < 2^20
    # products <= 2^40, |K| <= 4096 = 2^12 terms -> partial sums <= 2^52 < 2^53: exact in binary64
    Af = A.astype(np.float64)
    Nhi_f = Phi.astype(np.float64).T @ Af
    Nlo_f = Plo.astype(np.float64).T @ Af
    Nhi = Nhi_f.astype(np.int64)
    Nlo = Nlo_f.astype(np.int64)
    assert np.array_equal(Nhi.astype(np.float64), Nhi_f) and np.array_equal(Nlo.astype(np.float64), Nlo_f)
    # exact integer spot check of a few GEMM entries (guards against a non-IEEE / reduced-precision BLAS)
    rng = np.random.default_rng(int(i) + 12345)
    for _ in range(3):
        a, b = rng.integers(0, K.size, 2)
        assert int(Nhi[a, b]) == sum(int(x) * int(y) for x, y in zip(Phi[:, a], A[:, b]))
        assert int(Nlo[a, b]) == sum(int(x) * int(y) for x, y in zip(Plo[:, a], A[:, b]))
    dd = d[:, None] * d[None, :]              # <= 2^40
    # C = dd * A <= 2^60 ; digits base 2^20 of C computed exactly: dd = e1*2^20 + e0
    e1, e0 = dd >> 20, dd & MASK              # e1 <= 2^20, e0 < 2^20
    t0 = e0 * A                               # < 2^40
    t1 = e1 * A                               # <= 2^40
    # C = t1*2^20 + t0 ; normalise into digits c0,c1,c2
    c0 = t0 & MASK
    carry = t0 >> 20
    u = t1 + carry                            # <= 2^40 + 2^20
    c1 = u & MASK
    c2 = u >> 20                              # <= 2^20 + 1
    del dd, e1, e0, t0, t1, carry, u
    total = 0
    for Nx, shift in ((Nhi, 20), (Nlo, 0)):
        n0 = Nx & MASK
        n1 = (Nx >> 20) & MASK
        n2 = Nx >> 40                         # < 2^12
        for ca, sa in ((c0, 0), (c1, 20), (c2, 40)):
            for nb, sb in ((n0, 0), (n1, 20), (n2, 40)):
                rows = (ca * nb).sum(axis=1, dtype=np.int64)   # each row <= 4096 * 2^41 < 2^54
                total += int(sum(int(x) for x in rows.tolist())) << (sa + sb + shift)
    return total


def S_bruteforce(Mlist):
    n = len(Mlist)
    s = 0
    for i in range(n):
        for j in range(n):
            mij = Mlist[i][j]
            if not mij:
                continue
            for k in range(n):
                a = mij * Mlist[i][k] * Mlist[j][k]
                if not a:
                    continue
                for l in range(n):
                    s += a * Mlist[i][l] * Mlist[j][l] * Mlist[k][l]
    return s


def orbits(n, gens):
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for g in gens:
        for a in range(n):
            ra, rb = find(a), find(int(g[a]))
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    orb = {}
    for a in range(n):
        orb.setdefault(find(a), []).append(a)
    return orb


def check_automorphisms(M, gens):
    n = M.shape[0]
    for g in gens:
        g = np.asarray(g)
        if g.shape != (n,) or not np.array_equal(np.sort(g), np.arange(n)):
            return False
        if not np.array_equal(M[np.ix_(g, g)], M):
            return False
    return True


def total_by_orbits(M, gens, dmax, log=None, controls=0):
    orb = orbits(M.shape[0], gens)
    tot = 0
    recs = []
    ctrl = []
    for r, members in sorted(orb.items()):
        t = time.time()
        s = S_vertex(M, r, dmax)
        tot += len(members) * s
        recs.append([r, len(members), str(s)])
        if log:
            log(f"orbit rep {r} size {len(members)} S_r {s} ({time.time()-t:.1f}s)")
    rnd = random.Random(2026)
    for r, members in rnd.sample(sorted(orb.items()), min(controls, len(orb))):
        if len(members) > 1:
            v = rnd.choice(members[1:])
            sv = S_vertex(M, v, dmax)
            sr = int(dict((x[0], x[2]) for x in recs)[r])
            ctrl.append([r, v, sv == sr])
            if log:
                log(f"invariance control rep {r} vs member {v}: {'EQUAL' if sv == sr else 'MISMATCH'}")
    return tot, recs, ctrl


def selftest():
    rng = random.Random(7)
    out = {}
    # 1. brute force on random symmetric matrices, arbitrary diagonal, both colours, extreme values
    for trial in range(12):
        n = rng.choice([1, 2, 3, 5, 6, 7])
        L = [[0] * n for _ in range(n)]
        for a in range(n):
            for b in range(a, n):
                v = rng.choice([0, D, rng.randrange(D + 1), D - 1, 1])
                L[a][b] = L[b][a] = v
        M = np.array(L, dtype=np.int64)
        for colour, X in (("red", M), ("blue", D - M)):
            got = sum(S_vertex(X, i, D) for i in range(n))
            want = S_bruteforce(X.tolist())
            assert got == want, (trial, colour, got, want)
    out["bruteforce_random"] = 24
    # 2. all-D matrix: S = n^4 D^6 exactly (max-size overflow stress at n=3840 on one vertex)
    n = 3840
    M = np.full((n, n), D, dtype=np.int64)
    s = S_vertex(M, 0, D)
    assert s == n ** 3 * D ** 6, s
    out["full_size_all_D_vertex"] = True
    # 3. orbit reduction vs all-vertex sum on a circulant (cyclic generator) and a negative control
    n = 24
    base = [rng.randrange(D + 1) for _ in range(n // 2 + 1)]
    L = [[base[min((a - b) % n, (b - a) % n)] for b in range(n)] for a in range(n)]
    M = np.array(L, dtype=np.int64)
    gen = [(a + 1) % n for a in range(n)]
    assert check_automorphisms(M, [gen])
    for X in (M, D - M):
        tot, recs, ctrl = total_by_orbits(X, [gen], D, controls=1)
        assert tot == sum(S_vertex(X, i, D) for i in range(n)) == S_bruteforce(X.tolist())
        assert len(recs) == 1 and all(c[2] for c in ctrl)
    bad = M.copy(); bad[0, 5] = bad[5, 0] = (M[0, 5] + 1) % (D + 1)
    assert not check_automorphisms(bad, [gen])
    out["orbit_circulant_and_broken_automorphism_rejected"] = True
    # 4. block-structured matrix with nontrivial orbits of mixed sizes (two blocks, swap-within-block generators)
    n = 12
    L = [[0] * n for _ in range(n)]
    vals = {}
    for a in range(n):
        for b in range(n):
            key = (a < 8, b < 8, a == b)
            if key not in vals:
                vals[key] = vals.get((key[1], key[0], key[2])) or rng.randrange(D + 1)
            L[a][b] = vals[key]
    for a in range(n):
        for b in range(a):
            L[a][b] = L[b][a]
    M = np.array(L, dtype=np.int64)
    gens = [[1, 0] + list(range(2, n)), list(range(1, 8)) + [0] + list(range(8, n)),
            list(range(8)) + [9, 10, 11, 8]]
    assert check_automorphisms(M, gens)
    tot, recs, _ = total_by_orbits(M, gens, D)
    assert sorted(x[1] for x in recs) == [4, 8] and tot == S_bruteforce(M.tolist())
    out["orbit_mixed_sizes"] = True
    # 5. negative control: wrong orbit (a non-automorphism treated as one) changes the total
    n = 6
    L = [[rng.randrange(D + 1) for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(a):
            L[a][b] = L[b][a]
    M = np.array(L, dtype=np.int64)
    fake = [[(a + 1) % n for a in range(n)]]
    assert not check_automorphisms(M, fake)
    tf, _, _ = total_by_orbits(M, fake, D)
    assert tf != S_bruteforce(M.tolist())
    out["fake_automorphism_detected_and_would_change_total"] = True
    return out


def run(base_path, aut_path, out_path):
    log_lines = []
    def log(s):
        line = f"[{time.strftime('%H:%M:%S')}] {s}"
        print(line, flush=True)
        log_lines.append(line)
    bb = open(base_path, "rb").read(); ab = open(aut_path, "rb").read()
    hb, ha = hashlib.sha256(bb).hexdigest(), hashlib.sha256(ab).hexdigest()
    log(f"base sha256 {hb} ({'OK' if hb == BASE_SHA else 'MISMATCH'})")
    log(f"aut  sha256 {ha} ({'OK' if ha == AUT_SHA else 'MISMATCH'})")
    assert hb == BASE_SHA and ha == AUT_SHA
    W = json.loads(gzip.decompress(bb))
    AJ = json.loads(ab)
    def describe(o, depth=0):
        if isinstance(o, dict):
            return "dict{" + ", ".join(f"{k}:{describe(v, depth+1) if depth < 2 else type(v).__name__}" for k, v in list(o.items())[:8]) + "}"
        if isinstance(o, list):
            return f"list[{len(o)}]" + (f"<{describe(o[0], depth+1)}>" if o and depth < 2 else "")
        return type(o).__name__
    log(f"automorphisms.json structure: {describe(AJ)}")
    if isinstance(AJ, dict):
        cand = AJ.get("generators", AJ.get("automorphisms", list(AJ.values())))
    else:
        cand = AJ
    gens = [g for g in cand if isinstance(g, list) and len(g) == 3840 and all(type(x) is int for x in g)]
    assert gens and len(gens) == len(cand), "unrecognised automorphism format (fail closed)"
    if min(min(g) for g in gens) == 1:   # 1-indexed permutations
        gens = [[x - 1 for x in g] for g in gens]
    R = np.array(W["red_probability_numerators"], dtype=np.int64)
    n = R.shape[0]
    assert R.shape == (n, n) and n == 3840
    assert W["edge_probability_denominator"] == D and W["block_weights"] == [1] * n
    assert R.min() >= 0 and R.max() <= D and np.array_equal(R, R.T)
    diag_binary = bool(np.all((np.diag(R) == 0) | (np.diag(R) == D)))
    frac = int(np.count_nonzero((R > 0) & (R < D)))
    log(f"n={n} D=2^20 symmetric; diag binary {diag_binary}; fractional entries {frac}; red-full {int(np.count_nonzero(R == D))}")
    B = D - R
    assert check_automorphisms(R, gens) and check_automorphisms(B, gens)
    orb = orbits(n, gens)
    sizes = sorted(len(m) for m in orb.values())
    log(f"{len(gens)} generators verified entrywise; {len(orb)} vertex orbits; sizes {dict((s, sizes.count(s)) for s in set(sizes))}")
    res = {"base_sha256": hb, "aut_sha256": ha, "n": n, "D": D, "diag_binary": diag_binary,
           "fractional_entries": frac, "generators": len(gens), "vertex_orbits": len(orb),
           "orbit_size_histogram": {str(s): sizes.count(s) for s in set(sizes)}}
    H = n ** 4 * D ** 6
    for colour, X in (("red", R), ("blue", B)):
        t = time.time()
        tot, recs, ctrl = total_by_orbits(X, gens, D, log=log, controls=4)
        res[colour] = {"S": str(tot), "seconds": round(time.time() - t, 1), "per_orbit": recs, "invariance_controls": ctrl}
        log(f"{colour} S = {tot}")
        json.dump(res, open(out_path, "w"), indent=1)
    Sr, Sb = int(res["red"]["S"]), int(res["blue"]["S"])
    F = Fraction(Sr + Sb, H)
    res["H"] = str(H)
    res["F_fraction"] = f"{F.numerator}/{F.denominator}"
    res["F_decimal_30"] = str((F.numerator * 10 ** 30) // F.denominator)
    res["matches_reported_red"] = Sr == REPORTED_RED
    res["matches_reported_blue"] = Sb == REPORTED_BLUE
    res["matches_S018_mod80"] = {"red": Sr % 2 ** 80 == S018_MOD80["red"], "blue": Sb % 2 ** 80 == S018_MOD80["blue"]}
    res["F_le_Iqbal_decimal"] = F <= Fraction(IQBAL_DECIMAL)
    res["F_minus_Iqbal_decimal"] = str(F - Fraction(IQBAL_DECIMAL))
    E = F + GPT_DELTA
    res["F_plus_GPT_S013_delta_equals_GPT_endpoint"] = E == GPT_ENDPOINT
    res["F_plus_delta_decimal_30"] = str((E.numerator * 10 ** 30) // E.denominator)
    res["log"] = log_lines
    json.dump(res, open(out_path, "w"), indent=1)
    for k in ("F_fraction", "F_decimal_30", "matches_reported_red", "matches_reported_blue", "matches_S018_mod80",
              "F_le_Iqbal_decimal", "F_minus_Iqbal_decimal", "F_plus_GPT_S013_delta_equals_GPT_endpoint", "F_plus_delta_decimal_30"):
        print(f"RESULT {k} = {res[k]}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        t = time.time()
        print("SELFTEST", json.dumps(selftest()), f"{time.time()-t:.1f}s", flush=True)
    elif sys.argv[1] == "run":
        run(*sys.argv[2:5])
