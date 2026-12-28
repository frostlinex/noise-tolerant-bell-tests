#!/usr/bin/env python3
"""Checks the statements of the paper that are not single Bell inequalities. Python 3.9+ standard library and the compiled prover.

    python3 verifier/structure.py build/prove build [threads]

 1  geometry of the 15 settings: they are the points of PG(3,2), the 35 real three-qubit Pauli strings are its lines
 2  coverage numbers kappa of five setting lists (exhaustive proof, and a control one unit lower)
 3  the 24 settings are two families of 12; each family alone has local maximum 96 and quantum value 288
 4  explicit local model for the 15-setting correlations at efficiency 48/97, in exact fractions
"""
import itertools, json, math, os, subprocess, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prepare import group
if not __debug__: raise SystemExit("run without -O")
HERE = os.path.dirname(os.path.abspath(__file__)); SPEC = os.path.join(HERE, '..', 'spec')
prover, build = sys.argv[1], sys.argv[2]; threads = sys.argv[3] if len(sys.argv) > 3 else '4'

def load(name):
    """settings, signed groups, and agree[a*k+x][b*k+y] from the definition (same value for every shared Pauli string)"""
    S = json.load(open(os.path.join(SPEC, name + '.json'))); n = S['qubits']; m = len(S['settings']); k = 2 ** n
    G = [group(g, n) for g in S['settings']]; out = list(itertools.product((1, -1), repeat=n))
    val = [[{p: s * math.prod(o[i] for i in sel) for p, (_, sel, s) in g.items()} for o in out] for g in G]
    agree = [[False] * (m * k) for _ in range(m * k)]
    for a in range(m):
        for b in range(m):
            shared = [p for p in G[a] if p in G[b]]; left = [tuple(v[p] for p in shared) for v in val[a]]; right = [tuple(v[p] for p in shared) for v in val[b]]
            for x in range(k):
                for y in range(k): agree[a * k + x][b * k + y] = left[x] == right[y]
    Y = json.load(open(os.path.join(HERE, 'symmetries', name + '.json')))
    return S, m, k, G, agree, Y['setting_generators'], Y['outcome_relabelings']

def preserves(W, g):
    return all([row[j] for j in g] == W[i] for i, row in ((i, W[g[i]]) for i in range(len(W))))

def local_maximum(tag, W, m, k, claim, gens, rel):
    """prove max <= claim and show that claim - 1 is exceeded; every symmetry handed to the prover is checked first"""
    assert all(W[i][j] == W[j][i] for i in range(m * k) for j in range(i))
    gens = [g for g in gens if preserves(W, g)]; assert all(preserves(W, g) for g in rel)
    path = os.path.join(build, tag + '.txt')
    with open(path, 'w') as f:
        f.write(f'{m} {k} 0 {claim}\n'); f.writelines(' '.join(map(str, r)) + '\n' for r in W)
        for L in (gens, rel): f.write(f'{len(L)}\n'); f.writelines(' '.join(map(str, g)) + '\n' for g in L)
    a = subprocess.run([prover, path, str(claim), threads], capture_output=True, text=True); assert a.returncode == 0 and a.stdout.startswith('PROVED'), a.stdout
    b = subprocess.run([prover, path, str(claim - 1), threads], capture_output=True, text=True); assert b.returncode != 0 and b.stdout.startswith(f'EXCEEDED: a strategy scores {claim} '), b.stdout

# 1 ----------------------------------------------------------------------------------------------------------------
S, m, k, G, agree15, gens15, rel15 = load('T15')
lines = {}
for a, g in enumerate(G):
    for p in g:
        if p != 'III': lines.setdefault(p, set()).add(a)
real = {''.join(p) for p in itertools.product('IXYZ', repeat=3) if p.count('Y') % 2 == 0} - {'III'}
assert set(lines) == real and len(real) == 35 and all(len(L) == 3 for L in lines.values())
third = {}
for L in lines.values():
    for a, b, c in itertools.permutations(L): assert (a, b) not in third; third[a, b] = c
assert len(third) == 15 * 14                                            # every two settings share exactly one string
coordinate = {}; free = [a for a in range(15)]
for bit in range(4):                                                    # assign vectors of F_2^4 so that lines are x + y + z = 0
    a = next(a for a in free if a not in coordinate); new = {a: 1 << bit}
    for b, v in coordinate.items(): new[third[a, b]] = v ^ (1 << bit)
    coordinate.update(new)
assert sorted(coordinate.values()) == list(range(1, 16)) and all(coordinate[a] ^ coordinate[b] == coordinate[c] for (a, b), c in third.items())
print('1  15 settings = points of PG(3,2), 35 real Pauli strings = lines: verified')

# 2 ----------------------------------------------------------------------------------------------------------------
for name, claim, text in (('T10', 49, '7/10'), ('T12', 64, '2/3'), ('T15', 64, '8/15'), ('T18', 84, 'sqrt(84)/18'), ('T24S', 130, 'sqrt(130)/24')):
    S, m, k, G, agree, gens, rel = load(name)
    W = [[1 if x else -(m - 1) for x in row] for row in agree]
    local_maximum('kappa_' + name, W, m, k, claim, gens, rel)
    print(f'2  {name}: max |S||T| = {claim}, kappa = {text} = {math.sqrt(claim) / m:.4f}')

# 3 ----------------------------------------------------------------------------------------------------------------
S, m, k, G, agree, gens, rel = load('T24S')
fam = [[a for a in range(24) if p in G[a]] for p in ('YIYZ', 'XXZI')]
assert len(fam[0]) == len(fam[1]) == 12 and sorted(fam[0] + fam[1]) == list(range(24))
rewarded = [(a, b) for a in range(24) for b in range(24) if S['agree'][a][b] == 3]
assert len(rewarded) == 192 and all((a in fam[0]) == (b in fam[0]) for a, b in rewarded)
W = [[S['agree' if agree[i][j] else 'disagree'][i // k][j // k] for j in range(m * k)] for i in range(m * k)]
for f in fam:
    groups = {frozenset([a] + [b for b in f if b != a and (a, b) not in rewarded]) for a in f}; assert sorted(map(len, groups)) == [4, 4, 4]
    assert sum(S['agree'][a][b] for a in f for b in f) == 288           # noiseless quantum value at efficiency 1
    marks = [a * k + x for a in f for x in range(k)]; place = {i: j for j, i in enumerate(marks)}
    V = [[W[i][j] for j in marks] for i in marks]                       # the inequality restricted to this family
    small = lambda L: [[place[g[i]] for i in marks] for g in L if all(g[i] in place for i in marks)]
    local_maximum('family_%d' % fam.index(f), V, 12, k, 96, small(gens), small(rel))
print('3  24 settings = two families of 12 (common strings YIYZ and XXZI), each alone: local 96, quantum 288; together: local 96 (main verifier), quantum 576')

# 4 ----------------------------------------------------------------------------------------------------------------
S, m, k, G, agree, gens, rel = load('T15'); N = m * k
def orbit_count(perms, items, act):
    left = set(items); n = 0
    while left:
        n += 1; todo = [left.pop()]
        while todo:
            x = todo.pop()
            for g in perms:
                y = act(g, x)
                if y in left: left.discard(y); todo.append(y)
    return n
perms = gens + rel; pairs = [(i, j) for i in range(N) for j in range(N)]
A01 = [[int(x) for x in r] for r in agree]; assert all(preserves(A01, g) for g in perms) and all(g[i] // k == g[i - i % k] // k for g in perms for i in range(N))
assert orbit_count(perms, range(N), lambda g, i: g[i]) == 1
assert orbit_count(perms, pairs, lambda g, x: (g[x[0]], g[x[1]])) == 4  # same/different setting, agree/disagree
eta = Fr(48, 97); model = json.load(open(os.path.join(SPEC, 'T15_local_model.json')))['strategies']; total = [Fr(0)] * 6
for s in model:
    w = Fr(s['weight']); a, b = s['alice'], s['bob']; assert w > 0 and len(a) == len(b) == 15; cnt = [0] * 6
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if x is not None and y is not None: cnt[2 * (i == j) + agree[i * k + x][j * k + y]] += 1
    cnt[4] = sum(x is not None for x in a) + sum(y is not None for y in b); cnt[5] = 1; total = [t + w * c for t, c in zip(total, cnt)]
assert total == [0, 210 * eta ** 2, 0, 15 * eta ** 2, 30 * eta, 1]
print('4  explicit local model reproduces the 15-setting correlations at efficiency 48/97 exactly:', ', '.join(s['weight'] for s in model))
print('STRUCTURE CHECKS PASSED')
