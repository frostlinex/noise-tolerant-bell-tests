#!/usr/bin/env python3
"""Layer 3: automorphisms of the integer score table, found combinatorially.

A point is a pair (setting, outcome) = setting*K + outcome.  An automorphism is a permutation p of the points that maps
settings to settings (blocks to blocks) and satisfies W[p(i)][p(j)] == W[i][j] for ALL i,j.  Such a p applied to both
parties maps strategies to strategies and preserves the score.
Search: individualisation + colour refinement with backtracking (hash collisions could only make the search slower,
never wrong: every permutation that is written out is verified entry by entry in integers here and again in C++).
The 4^n Pauli conjugations (outcome relabellings that fix every setting) are built separately from the explicit
matrices (P N_a P^T = N_a') and verified in the same way.
Output: build/<test>.sym    lines  'gen p0 p1 ...' (generators of the full group), 'ker p0 p1 ...' (generators of the
subgroup that fixes every setting) and 'pauli p0 p1 ...' (the 4^n Pauli conjugations)
"""
import os, sys, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_settings import load, analyse, TESTS, OUT, REAL, mat

rng = np.random.default_rng(7)


class Finder:
    def __init__(self, WW, K):
        self.W, self.K, self.N = WW, K, WW.shape[0]
        blk = np.arange(self.N) // K
        same = (blk[:, None] == blk[None, :]).astype(np.int64)
        eye = np.eye(self.N, dtype=np.int64)
        tri = np.stack([WW.ravel(), same.ravel(), eye.ravel()], axis=1)
        _, E = np.unique(tri, axis=0, return_inverse=True)
        self.E = E.reshape(self.N, self.N)
        self.ne = self.E.max() + 1
        self.R = rng.integers(0, 2 ** 63, size=(self.ne, self.N + 5), dtype=np.uint64) * np.uint64(2) + np.uint64(1)
        self.blk = blk

    def sig(self, c):
        return self.R[self.E, c[None, :]].sum(axis=1, dtype=np.uint64)

    def refine_pair(self, c1, c2):
        """simultaneous refinement with common colour names; None if histograms differ"""
        k = len(np.unique(c1))
        while True:
            s1, s2 = self.sig(c1), self.sig(c2)
            rec = np.empty(2 * self.N, dtype=[("c", np.int64), ("s", np.uint64)])
            rec["c"] = np.concatenate([c1, c2])
            rec["s"] = np.concatenate([s1, s2])
            _, inv = np.unique(rec, return_inverse=True)
            n1, n2 = inv[:self.N], inv[self.N:]
            top = inv.max() + 1
            if not np.array_equal(np.bincount(n1, minlength=top), np.bincount(n2, minlength=top)):
                return None
            if top == k:
                return n1, n2
            c1, c2, k = n1, n2, top

    def verify(self, p):
        if sorted(p.tolist()) != list(range(self.N)):
            return False
        b = self.blk[p].reshape(-1, self.K)
        if not (b == b[:, :1]).all():
            return False
        return bool((self.W[np.ix_(p, p)] == self.W).all())

    def dfs(self, c1, c2):
        r = self.refine_pair(c1, c2)
        if r is None:
            return None
        c1, c2 = r
        cnt = np.bincount(c1)
        if cnt.max() == 1:
            inv2 = np.empty(self.N, dtype=np.int64)
            inv2[c2] = np.arange(self.N)
            p = inv2[c1]
            return p if self.verify(p) else None
        cell = int(np.flatnonzero(cnt > 1)[np.argmin(cnt[cnt > 1])])
        x = int(np.flatnonzero(c1 == cell)[0])
        for y in np.flatnonzero(c2 == cell):
            d1, d2 = c1.copy(), c2.copy()
            d1[x] = d2[y] = self.N + 1
            p = self.dfs(d1, d2)
            if p is not None:
                return p
        return None

    def group(self, c=None):
        """automorphisms preserving the initial colouring c (default: no colouring).
        returns generators, order, base, orbit lengths"""
        base, cols = [], []
        if c is None:
            c = np.zeros(self.N, dtype=np.int64)
        c, _ = self.refine_pair(c, c)
        while True:
            cnt = np.bincount(c)
            if cnt.max() == 1:
                break
            cell = int(np.argmax(cnt))
            x = int(np.flatnonzero(c == cell)[0])
            base.append(x)
            cols.append((c, cell))
            d = c.copy()
            d[x] = self.N + 1
            c, _ = self.refine_pair(d, d)
        gens, order, orbs = [], 1, []
        for i in range(len(base) - 1, -1, -1):
            x, (c, cell) = base[i], cols[i]
            # generators found so far fix base[0..i-1]
            orbit = {x}
            def close():
                todo = list(orbit)
                while todo:
                    u = todo.pop()
                    for g in gens:
                        v = int(g[u])
                        if v not in orbit:
                            orbit.add(v)
                            todo.append(v)
            close()
            bad = set()
            for y in np.flatnonzero(c == cell):
                y = int(y)
                if y in orbit or y in bad:
                    continue
                d1, d2 = c.copy(), c.copy()
                d1[x] = d2[y] = self.N + 1
                p = self.dfs(d1, d2)
                if p is None:
                    bad.add(y)
                else:
                    assert all(int(p[b]) == b for b in base[:i])
                    gens.append(p)
                    close()
            order *= len(orbit)
            orbs.append(len(orbit))
        return gens, order, base, orbs[::-1]


def pauli_relabelings(d, N, K):
    """conjugation by every n-qubit Pauli string (up to phase X^x Z^z, integer matrices)"""
    n, m = d["qubits"], N.shape[0]
    index = {N[A, a].tobytes(): (A, a) for A in range(m) for a in range(K)}
    out = []
    for x in itertools.product((0, 1), repeat=n):
        for z in itertools.product((0, 1), repeat=n):
            M = np.array([[1]], dtype=np.int64)
            for j in range(n):
                q = np.eye(2, dtype=np.int64)
                if x[j]:
                    q = q @ REAL["X"]
                if z[j]:
                    q = q @ REAL["Z"]
                M = np.kron(M, q)
            assert (M @ M.T == np.eye(K, dtype=np.int64)).all()
            p = np.empty(m * K, dtype=np.int64)
            for A in range(m):
                for a in range(K):
                    B, b = index[(M @ N[A, a] @ M.T).tobytes()]
                    assert B == A
                    p[A * K + a] = B * K + b
            out.append(p)
    return out


def setting_group(gens, m, K, limit=3_000_000):
    """closure of the induced permutations of settings"""
    sg = [tuple(int(g[A * K]) // K for A in range(m)) for g in gens]
    idt = tuple(range(m))
    seen = {idt}
    front = [idt]
    while front:
        nf = []
        for u in front:
            for g in sg:
                v = tuple(g[i] for i in u)
                if v not in seen:
                    seen.add(v)
                    nf.append(v)
        front = nf
        if len(seen) > limit:
            return None
    return seen


if __name__ == "__main__":
    for t in TESTS:
        d = load(t)
        res, WW, agree, orders, N = analyse(t, d)
        K, m = res["K"], res["m"]
        F = Finder(WW, K)
        gens, order, base, orbs = F.group()
        assert all(F.verify(g) for g in gens)
        pau = pauli_relabelings(d, N, K)
        assert all(F.verify(p) for p in pau)
        npau = len({tuple(p.tolist()) for p in pau})
        # kernel: automorphisms that fix every setting (pure outcome relabellings); contains the Pauli conjugations
        kgens, korder, _, _ = F.group(F.blk.copy())
        assert all(F.verify(g) and (F.blk[g] == F.blk).all() for g in kgens)
        G = setting_group(gens, m, K)
        orbits = sorted({tuple(sorted({g[i] for g in G})) for i in range(m)}) if G else None
        with open(os.path.join(OUT, t + ".sym"), "w") as fh:
            fh.write("%d %d %d %d\n" % (m * K, len(gens), len(kgens), len(pau)))
            for g in gens:
                fh.write("gen " + " ".join(map(str, g.tolist())) + "\n")
            for g in kgens:
                fh.write("ker " + " ".join(map(str, g.tolist())) + "\n")
            for p in pau:
                fh.write("pauli " + " ".join(map(str, p.tolist())) + "\n")
        print("%-14s |Aut(table)|=%d  generators=%d (all verified entry by entry)  distinct Pauli relabellings=%d  "
              "|induced group on settings|=%s  kernel order=%d (separate search: %d)  setting orbits=%s"
              % (t, order, len(gens), npau, len(G), order // len(G), korder, orbits), flush=True)
        assert order == len(G) * korder
