#!/usr/bin/env python3
"""Compare prove.cpp with plain brute force on random small instances cut out of the real tests (random symmetric integer weights, no symmetry supplied)."""
import itertools, json, random, subprocess, sys, tempfile, os
exe = sys.argv[1]; rng = random.Random(20261226); ok = 0
def brute(W, m, k, c):
    """all (k+1)^m strategies of one party; the reply of the other party setting by setting; no assumption on support sizes"""
    best = -10**9
    for a in itertools.product(range(k + 1), repeat=m):
        rows = [W[A * k + x] for A, x in enumerate(a) if x < k]; s = c * len(rows)
        for B in range(m): s += max(0, max(c + sum(r[B * k + y] for r in rows) for y in range(k)))
        best = max(best, s)
    return best
for trial in range(24):
    k = rng.choice((8, 8, 16)); m = rng.choice((2, 3, 4)) if k == 8 else rng.choice((2, 3)); N = m * k; c = rng.choice((0, -3, -7, -12)); W = [[0] * N for _ in range(N)]; style = rng.random()
    parity = [[rng.randrange(1, k) for _ in range(m)] for _ in range(m)]
    for i in range(N):
        for j in range(i + 1):
            A, B = i // k, j // k; x, y = i % k, j % k
            if A == B: v = rng.choice((-2, 0, 3)) if x == y else rng.choice((-9, -4)) if style < .5 else -5
            else: v = (rng.randint(2, 9) if bin(x & parity[A][B]).count('1') % 2 == bin(y & parity[B][A]).count('1') % 2 else -rng.randint(3, 25)) if style < .7 else rng.randint(-20, 12)
            W[i][j] = W[j][i] = v
    b = brute(W, m, k, c); idn = ' '.join(map(str, range(N)))
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as f: f.write(f'{m} {k} {c} {b}\n' + '\n'.join(' '.join(map(str, r)) for r in W) + f'\n1\n{idn}\n1\n{idn}\n')
    r1 = subprocess.run([exe, f.name, str(b), '2'], capture_output=True, text=True).stdout; r2 = subprocess.run([exe, f.name, str(b - 1), '2'], capture_output=True, text=True).stdout; os.unlink(f.name)
    good = r1.startswith('PROVED') and r2.startswith(f'EXCEEDED: a strategy scores {b} '); ok += good
    if not good: print('MISMATCH', m, k, c, b, r1, r2)
print(f'self-test: {ok}/24 random instances agree with brute force'); sys.exit(ok != 24)
