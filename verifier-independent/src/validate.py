#!/usr/bin/env python3
"""Layer 4: the compiled prover against brute force on small instances.

usage: validate.py PART SEED COUNT
  PART pairs   : 3-4 settings of a real test, original weights, naive enumeration of ALL pairs (f,g)
  PART alice   : 5-8 settings of a real test, original weights, all strategies of one party (no pruning, no symmetry)
  PART random  : 3-7 settings with random integer weights / click values (also positive clicks, also 'wild' tables)
  PART large   : 8-11 settings of a real test, original weights, enumeration with Pauli relabellings removed
For every instance the prover must (1) return the brute-force maximum in max mode, (2) say PROVED with beta = maximum,
(3) say EXCEEDS with beta = maximum-1, (4) give the same maximum without the |S|<=|T| restriction, without the outcome
relabellings and without any symmetry.
"""
import os, subprocess, sys, tempfile, re, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_settings import load, analyse, TESTS, OUT
from find_symmetries import Finder, pauli_relabelings, setting_group

PROVER, BRUTE = os.path.join(OUT, "prover"), os.path.join(OUT, "brute")
part, seed, count = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
cache = {}


def data(t):
    if t not in cache:
        d = load(t)
        cache[t] = (d,) + analyse(t, d)
    return cache[t]


def run(*a):
    r = subprocess.run([str(x) for x in a], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit("FAILED %s\n%s\n%s" % (a, r.stdout, r.stderr))
    return r.stdout


def result(out):
    return [l for l in out.splitlines() if l.startswith("RESULT")][0]


tmp = tempfile.mkdtemp(prefix="val_%s_%d_" % (part, seed), dir=OUT)
tab, sym = os.path.join(tmp, "x.tab"), os.path.join(tmp, "x.sym")
stat = dict(instances=0, nontrivial=0, provers=0)
t0 = time.time()
sizes = {"pairs": {8: (3, 4), 16: (3, 3)}, "alice": {8: (6, 8), 16: (4, 6)}, "random": {8: (3, 7), 16: (3, 5)}, "large": {8: (9, 11), 16: (7, 9)}}[part]
maxima = []
for it in range(count):
    t = TESTS[(it + seed) % len(TESTS)] if part != "random" else TESTS[int(rng.integers(len(TESTS)))]
    d, res, WW, agree, orders, N = data(t)
    K, m = res["K"], res["m"]
    lo, hi = sizes[K]
    q = int(rng.integers(lo, hi + 1))
    sub = np.sort(rng.choice(m, size=min(q, m), replace=False))
    q = len(sub)
    pts = np.concatenate([np.arange(K) + A * K for A in sub])
    if part == "random":
        style = int(rng.integers(3))
        ag = np.zeros((q, q), dtype=np.int64)
        di = np.zeros((q, q), dtype=np.int64)
        if style == 0:      # like the real tests: reward / penalty, a few classes
            ca = {int(g): int(rng.integers(0, 25)) for g in (1, 2, 4, 8, 16)}
            cd = {int(g): -int(rng.integers(0, 60)) for g in (1, 2, 4, 8, 16)}
            for i in range(q):
                for j in range(q):
                    ag[i, j], di[i, j] = ca[int(orders[sub[i], sub[j]])], cd[int(orders[sub[i], sub[j]])]
            click = -int(rng.integers(0, 30))
        elif style == 1:    # random per pair, reward/penalty
            for i in range(q):
                for j in range(i + 1):
                    ag[i, j] = ag[j, i] = rng.integers(-5, 25)
                    di[i, j] = di[j, i] = -rng.integers(-10, 50)
            click = int(rng.integers(-25, 6))
        else:               # wild
            for i in range(q):
                for j in range(i + 1):
                    ag[i, j] = ag[j, i] = rng.integers(-50, 51)
                    di[i, j] = di[j, i] = rng.integers(-50, 51)
            click = int(rng.integers(-60, 30))
        rel = agree[sub][:, :, sub].astype(bool)
        S = np.where(rel, ag[:, None, :, None], di[:, None, :, None]).reshape(q * K, q * K)
    else:
        S = WW[np.ix_(pts, pts)]
        click = d["click"]
    with open(tab, "w") as fh:
        fh.write("%s_sub%d %d %d %d %d\n" % (t, q, q, K, click, 0))
        for r in S:
            fh.write(" ".join(map(str, r.tolist())) + "\n")
    F = Finder(S, K)
    # small sub-tests can have huge symmetry groups; the prover refuses to expand those, so use only subgroups then
    gens = F.group()[0]
    if setting_group(gens, q, K, limit=50000) is None:
        gens = []
    kg, korder = F.group(F.blk.copy())[:2]
    if korder > 4096:
        kg = []
    pau = pauli_relabelings(d, N[sub], K)
    with open(sym, "w") as fh:
        fh.write("%d %d %d %d\n" % (q * K, len(gens), len(kg), len(pau)))
        for nm, L in (("gen", gens), ("ker", kg), ("pauli", pau)):
            for p in L:
                fh.write(nm + " " + " ".join(map(str, p.tolist())) + "\n")
    if part == "pairs":
        b = run(BRUTE, "pairs", tab)
        b2 = run(BRUTE, "alice", tab, 1)
        assert b.split()[3] == b2.split()[3], (b, b2)
    elif part == "large":
        b = run(BRUTE, "aliceK", tab, sym, 1)
    else:
        b = run(BRUTE, "alice", tab, 1)
    best = int(b.split()[3])
    base = [PROVER, "--tab", tab, "--threads", 1]
    ws = ["--sym", sym]
    outs = {
        "max": result(run(*base, *ws, "--mode", "max")),
        "max_nowlog": result(run(*base, *ws, "--mode", "max", "--nowlog")),
        "max_noker": result(run(*base, *ws, "--mode", "max", "--noker")),
        "max_nosym": result(run(*base, "--mode", "max", "--nosym", "--noker")),
    }
    for k, o in outs.items():
        v = int(re.search(r"MAX (-?\d+)", o).group(1))
        if v != best:
            raise SystemExit("MISMATCH %s: brute %d prover(%s) %d ; files kept in %s" % (t, best, k, v, tmp))
    p1 = result(run(*base, *ws, "--beta", best))
    p2 = result(run(*base, *ws, "--beta", best - 1))
    if "PROVED" not in p1 or ("EXCEEDS" not in p2) or int(p2.split()[-1]) != best:
        raise SystemExit("MISMATCH prove mode %s\n%s\n%s ; files kept in %s" % (t, p1, p2, tmp))
    stat["instances"] += 1
    stat["nontrivial"] += best > 0
    stat["provers"] += 6
    maxima.append(best)
os.remove(tab)
os.remove(sym)
os.rmdir(tmp)
print("VALIDATE %-6s seed=%d: %d instances, %d with maximum > 0, %d prover runs, all equal to brute force; maxima range %d..%d; %.1f s"
      % (part, seed, stat["instances"], stat["nontrivial"], stat["provers"], min(maxima), max(maxima), time.time() - t0))
