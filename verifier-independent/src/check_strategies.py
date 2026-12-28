#!/usr/bin/env python3
"""Positive controls, evaluated from the specification only.

Reads the strategies printed by the prover in logs/control_<test>.log and scores them without any of the tables used by
the prover.  Third, independent route to the comparison rule: for an outcome the joint eigenvector |v> is computed as a
vector; the strings Q with <v|Q|v> = +-1 are exactly the strings of the group with the values this outcome assigns.
"""
import itertools, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC, LOGS = os.path.join(HERE, "..", "..", "spec"), os.path.join(HERE, "..", "logs")
P = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}


def op(s):
    M = np.eye(1)
    for c in s:
        M = np.kron(M, P[c])
    return M


ok = True
for t in "T10 T12 T15_noiseless T15 T18 T24_noiseless T24 T24S T30".split():
    d = json.load(open(os.path.join(SPEC, t + ".json")))
    n, m = d["qubits"], len(d["settings"])
    K = 2 ** n
    strings = ["".join(x) for x in itertools.product("IXYZ", repeat=n)]          # all 4^n strings, also imaginary ones
    ops = np.array([op(s) for s in strings])
    F = G = None
    for line in open(os.path.join(LOGS, "control_%s.log" % t)):
        w = line.split()
        if w[:1] == ["F"]:
            F = list(map(int, w[1:]))
        if w[:1] == ["G"]:
            G = list(map(int, w[1:]))
    assert len(F) == len(G) == m

    def values(A, a):
        """dict string -> +-1 for outcome a of setting A; bit j of a set means eigenvalue -1 of generator j"""
        proj = np.eye(K, dtype=complex)
        for j, g in enumerate(d["settings"][A]):
            proj = proj @ (np.eye(K) + (1 - 2 * ((a >> j) & 1)) * op(g)) / 2
        col = int(np.argmax(np.linalg.norm(proj, axis=0)))
        v = proj[:, col] / np.linalg.norm(proj[:, col])
        for j, g in enumerate(d["settings"][A]):                                 # really the eigenvector asked for
            assert np.allclose(op(g) @ v, (1 - 2 * ((a >> j) & 1)) * v)
        e = np.einsum("i,sij,j->s", v.conj(), ops, v).real
        keep = np.flatnonzero(np.abs(np.abs(e) - 1) < 1e-9)
        assert len(keep) == K and np.all(np.abs(np.delete(e, keep)) < 1e-9)
        return {strings[i]: int(round(e[i])) for i in keep}

    VA = {A: values(A, F[A]) for A in range(m) if F[A] >= 0}
    VB = {B: values(B, G[B]) for B in range(m) if G[B] >= 0}
    score, nag, ndis = d["click"] * (len(VA) + len(VB)), 0, 0
    for A, va in VA.items():
        for B, vb in VB.items():
            shared = set(va) & set(vb)
            assert len(shared) == d["shared_group_order"][A][B]
            same = all(va[q] == vb[q] for q in shared)
            nag += same
            ndis += not same
            score += d["agree"][A][B] if same else d["disagree"][A][B]
    good = score == d["claimed_local_bound"]
    ok &= good
    print("%-14s Alice answers %2d, Bob %2d settings; %3d pairs agree, %3d disagree; score %5d, claimed bound %5d -> %s"
          % (t, len(VA), len(VB), nag, ndis, score, d["claimed_local_bound"], "ATTAINED" if good else "NOT EQUAL"))
print("ALL BOUNDS ATTAINED BY EXPLICIT STRATEGIES" if ok else "SOME BOUND NOT ATTAINED")
sys.exit(0 if ok else 1)
