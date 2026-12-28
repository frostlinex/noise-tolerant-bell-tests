#!/usr/bin/env python3
"""Turn a test specification (../spec/*.json) into a score table, check the quantum numbers exactly, verify every symmetry used, write a problem file.
Python 3.9+ standard library only; all arithmetic is integer or Fraction."""
import json, sys, math, itertools
from fractions import Fraction as Fr
if not __debug__: raise SystemExit("run without -O")
LET = {'I': (0, 0), 'X': (1, 0), 'Y': (1, 1), 'Z': (0, 1)}
def parse(s): return tuple(LET[c] for c in s)
def matrix(s):
    """explicit integer matrix of a Pauli string with an even number of Y's (Y=i*XZ, so Y⊗Y is real)"""
    assert s.count('Y') % 2 == 0
    M = [[1]]; sign = (-1) ** (s.count('Y') // 2)           # each Y = i * (X Z); i^(#Y) is real
    base = {'I': [[1, 0], [0, 1]], 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]], 'Y': [[0, -1], [1, 0]]}   # X*Z
    for c in s:
        B = base[c]; M = [[a * b for a in r for b in q] for r in M for q in B]
    return [[sign * x for x in r] for r in M]
def matmul(A, B): Bt = list(zip(*B)); return [[sum(x * y for x, y in zip(r, c)) for c in Bt] for r in A]
def group(gens, n):
    """full signed group: dict bare Pauli string -> (matrix, tuple of generator indices, sign s) with product of generators = s * bare string"""
    d = 2 ** n; I = [[int(i == j) for j in range(d)] for i in range(d)]; G = {}
    mats = [matrix(g) for g in gens]
    for a, b in itertools.combinations(mats, 2): assert matmul(a, b) == matmul(b, a), 'generators do not commute'
    for r in range(len(gens) + 1):
        for sel in itertools.combinations(range(len(gens)), r):
            P = I
            for i in sel: P = matmul(P, mats[i])
            x = [0] * n; z = [0] * n
            for i in sel:
                for q, (a, b) in enumerate(parse(gens[i])): x[q] ^= a; z[q] ^= b
            name = ''.join({(0, 0): 'I', (1, 0): 'X', (1, 1): 'Y', (0, 1): 'Z'}[(a, b)] for a, b in zip(x, z)); B = matrix(name)
            s = 1 if P == B else -1; assert P == [[s * y for y in row] for row in B]; assert name not in G, 'generators are dependent'
            G[name] = (B, sel, s)
    assert len(G) == 2 ** len(gens) == d
    return G
def load(path):
    S = json.load(open(path)); n = S['qubits']; m = len(S['settings']); k = 2 ** n; groups = [group(g, n) for g in S['settings']]
    out = list(itertools.product((1, -1), repeat=n)); val = []            # val[setting][outcome][string] = +-1
    for G in groups: val.append([{p: s * math.prod(o[i] for i in sel) for p, (B, sel, s) in G.items()} for o in out])
    # explicit projectors (times 2^n) and exact overlaps
    vec = []
    for G, vs in zip(groups, val):
        for v in vs: vec.append([sum(v[p] * G[p][0][i][j] for p in G) for i in range(k) for j in range(k)])
    N = m * k; W = [[0] * N for _ in range(N)]; A_sig = Fr(0); A_noise = Fr(0)
    for a in range(m):
        for b in range(m):
            shared = [p for p in groups[a] if p in groups[b]]; assert len(shared) == S['shared_group_order'][a][b]
            for x in range(k):
                for y in range(k):
                    ag = all(val[a][x][p] == val[b][y][p] for p in shared); w = S['agree'][a][b] if ag else S['disagree'][a][b]; W[a * k + x][b * k + y] = w
                    ov = sum(p * q for p, q in zip(vec[a * k + x], vec[b * k + y]))      # = k^2 * tr(P_x P_y), P real symmetric
                    assert ov == (k * len(shared) if ag else 0)
                    A_sig += Fr(w * ov, k ** 3); A_noise += Fr(w, k * k)          # P(x,y)=tr(P_x P_y)/k ; noise 1/k^2
    for c in S['claims']:
        V = Fr(c['V']); A = V * A_sig + (1 - V) * A_noise; B = 2 * m * S['click']; C = S['claimed_local_bound']; assert A == Fr(c['quantum_eta2_coefficient']) and B == c['quantum_eta_coefficient']
        lo = Fr(math.floor(c['eta_crit_decimal'] * 10 ** 6) - 1, 10 ** 6); hi = lo + Fr(3, 10 ** 6); f = lambda e: A * e * e + B * e - C; assert f(lo) < 0 < f(hi), 'critical efficiency'
        print(f"  {S['name']}: V={V}: exact score {A} eta^2 + ({B}) eta ; bound {C} ; sign change of score-bound inside ({float(lo):.6f},{float(hi):.6f})")
    return S, m, k, W
def main(path, symfile, outfile):
    S, m, k, W = load(path); N = m * k; assert all(W[i][j] == W[j][i] for i in range(N) for j in range(i)), 'score table not symmetric'
    Y = json.load(open(symfile)); 
    for nm in ('setting_generators', 'outcome_relabelings'):
        for g in Y[nm]:
            assert sorted(g) == list(range(N)); Wg = [W[i] for i in g]
            for i in range(N):
                r = Wg[i]; assert [r[j] for j in g] == W[i], 'not a symmetry'
            assert all(g[i] // k == g[i - i % k] // k for i in range(N))
            if nm == 'outcome_relabelings': assert all(g[i] // k == i // k for i in range(N))
    print(f"  {S['name']}: {len(Y['setting_generators'])} setting symmetries and {len(Y['outcome_relabelings'])} outcome relabelings verified entry by entry")
    with open(outfile, 'w') as f:
        f.write(f"{m} {k} {S['click']} {S['claimed_local_bound']}\n"); f.writelines(' '.join(map(str, r)) + '\n' for r in W)
        for nm in ('setting_generators', 'outcome_relabelings'): f.write(f'{len(Y[nm])}\n'); f.writelines(' '.join(map(str, g)) + '\n' for g in Y[nm])
if __name__ == '__main__': main(*sys.argv[1:4])
