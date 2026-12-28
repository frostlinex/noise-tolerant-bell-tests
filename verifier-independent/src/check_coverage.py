#!/usr/bin/env python3
"""Completeness of the list of answer patterns S that the proof runs really searched (build/<test>.prove.csv).
Recomputed here without the C++ bitmap: with G = group of setting permutations (from the verified generators),
 * the canonical form (minimum image) of every listed S is computed over all of G; all of them must be different,
 * the orbit size |G|/|Stab(S)| must equal the size logged by the prover,
 * the orbit sizes must add up to 2^m.   Together: every one of the 2^m patterns is equivalent to exactly one listed S.
(float64 matrix products are used on integers < 2^30, so they are exact)"""
import csv, os, sys
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "2")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from check_settings import load, TESTS, OUT
from find_symmetries import setting_group

ok = True
for t in TESTS:
    d = load(t)
    m, K = len(d["settings"]), d["local_dimension"]
    gens = [np.array(l.split()[1:], dtype=int) for l in open(os.path.join(OUT, t + ".sym")) if l.startswith("gen")]
    G = np.array(sorted(setting_group(gens, m, K)))
    bits = (2.0 ** G).T                                        # m x |G| : image bit of setting e under g
    rows = list(csv.DictReader(open(os.path.join(OUT, t + ".prove.csv"))))
    S = np.array([int(r["subset_mask"]) for r in rows], dtype=np.int64)
    logged = np.array([int(r["orbit_size"]) for r in rows], dtype=np.int64)
    mem = ((S[:, None] >> np.arange(m)) & 1).astype(float)
    canon, size = np.empty(len(S)), np.empty(len(S), dtype=np.int64)
    for i in range(0, len(S), 400):
        im = mem[i:i + 400] @ bits
        canon[i:i + 400] = im.min(axis=1)
        st = (im == S[i:i + 400, None]).sum(axis=1)
        assert (len(G) % st == 0).all()
        size[i:i + 400] = len(G) // st
    good = len(np.unique(canon)) == len(S) and (size == logged).all() and int(size.sum()) == 2 ** m and all(int(r["nodes"]) > 0 for r in rows)
    ok &= bool(good)
    print("%-14s %6d patterns searched, pairwise inequivalent: %s, orbit sizes as logged: %s, sum %d = 2^%d: %s"
          % (t, len(S), len(np.unique(canon)) == len(S), bool((size == logged).all()), size.sum(), m, int(size.sum()) == 2 ** m), flush=True)
print("COVERAGE COMPLETE" if ok else "COVERAGE PROBLEM")
sys.exit(0 if ok else 1)
