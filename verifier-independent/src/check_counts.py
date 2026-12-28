#!/usr/bin/env python3
"""Counting checks (exact integers) that do not use the C++ enumeration code.
 (a) number of orbits of the setting group on subsets of settings by Burnside's lemma: sum_g 2^cycles(g) / |G|
 (b) number of inequivalent strategies of one party under the 4^n Pauli relabellings (Burnside), to be compared with
     the number of strategies that brute.cpp really enumerated for T10 and T12."""
import os, sys, re
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_settings import load, TESTS, OUT
from find_symmetries import setting_group
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for t in TESTS:
    d = load(t)
    m, K = len(d["settings"]), d["local_dimension"]
    gens, pau = [], []
    for l in open(os.path.join(OUT, t + ".sym")).read().splitlines()[1:]:
        k, *p = l.split()
        (gens if k == "gen" else pau if k == "pauli" else []).append(np.array(p, dtype=int))
    G = np.array(sorted(setting_group(gens, m, K)))
    # number of cycles of every group element, vectorised: count minimal elements of cycles
    low = np.tile(np.arange(m), (len(G), 1))
    cur = G.copy()
    for _ in range(m):
        low = np.minimum(low, cur)
        cur = np.take_along_axis(G, cur, axis=1)
    cyc = (low == np.arange(m)).sum(axis=1)
    tot = sum(c * 2 ** int(k) for k, c in Counter(cyc.tolist()).items())
    assert tot % len(G) == 0
    # strategies: a relabelling h fixes a strategy iff every answered outcome is a fixed point
    strat = 0
    for p in pau:
        q = 1
        for A in range(m):
            q *= 1 + int((p[A * K:(A + 1) * K] == np.arange(A * K, (A + 1) * K)).sum())
        strat += q
    assert strat % len(pau) == 0
    print("%-14s |G|=%d  subset orbits (Burnside)=%d   strategies up to Pauli relabelling=%d   all strategies=%d" % (t, len(G), tot // len(G), strat // len(pau), (K + 1) ** m), flush=True)
