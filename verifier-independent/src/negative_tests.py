#!/usr/bin/env python3
"""Negative tests: the prover must refuse wrong symmetries / damaged tables and must react to a changed weight."""
import os, subprocess, sys, tempfile
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build")
ok = True


def run(tab, sym, *a):
    r = subprocess.run([os.path.join(B, "prover"), "--tab", tab, "--sym", sym, "--threads", "1", *a], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def expect(name, cond, info):
    global ok
    ok &= bool(cond)
    print("%-70s %s   [%s]" % (name, "ok" if cond else "FAILED", info.strip().splitlines()[-1][:110]), flush=True)


with tempfile.TemporaryDirectory(dir=B, prefix="neg_") as d:
    for t in ("T10", "T15", "T24S", "T30"):
        tab, sym = os.path.join(B, t + ".tab"), os.path.join(B, t + ".sym")
        head, *rows = open(tab).read().splitlines()
        name, m, K, click, bound = head.split()
        m, K, bound = int(m), int(K), int(bound)
        S = open(sym).read().splitlines()
        # 1. two images exchanged inside one block of the first generator that moves a setting
        g = next(l for l in S if l.startswith("gen")).split()
        g[1], g[2] = g[2], g[1]
        p = os.path.join(d, "bad.sym")
        open(p, "w").write("\n".join([S[0], " ".join(g)] + S[2:]) + "\n")
        c, o = run(tab, p)
        expect(t + ": generator with two outcomes swapped is rejected", c == 2 and "does not preserve" in o, o)
        # 2. two settings exchanged without the matching outcome relabelling
        q = list(range(m * K))
        q[:K], q[K:2 * K] = q[K:2 * K], q[:K]
        open(p, "w").write("%d 1 0 0\ngen %s\n" % (m * K, " ".join(map(str, q))))
        c, o = run(tab, p)
        expect(t + ": naive exchange of settings 0 and 1 is rejected", c == 2 and "does not preserve" in o, o)
        # 3. one entry of the table changed (not symmetric any more)
        R = [r.split() for r in rows]
        R[0][K] = str(int(R[0][K]) + 1)
        q3 = os.path.join(d, "bad.tab")
        open(q3, "w").write("\n".join([head] + [" ".join(r) for r in R]) + "\n")
        c, o = run(q3, sym)
        expect(t + ": single damaged table entry is rejected", c == 2 and "not symmetric" in o, o)
        # 4. symmetric damage: the old symmetries must be rejected
        R[K][0] = str(int(R[K][0]) + 1)
        open(q3, "w").write("\n".join([head] + [" ".join(r) for r in R]) + "\n")
        c, o = run(q3, sym)
        expect(t + ": symmetric damage makes the old symmetries fail", c == 2 and "does not preserve" in o, o)
    # 5. raising every table entry by one unit must push the maximum of T10/T15/T24S above the claimed bound
    for t in ("T10", "T15", "T24S"):
        head, *rows = open(os.path.join(B, t + ".tab")).read().splitlines()
        q3 = os.path.join(d, "up.tab")
        open(q3, "w").write("\n".join([head] + [" ".join(str(int(x) + 1) for x in r.split()) for r in rows]) + "\n")
        c, o = run(q3, os.path.join(B, t + ".sym"), "--ascending")
        expect(t + ": all weights +1 -> old bound is reported as exceeded", c == 0 and "EXCEEDS" in o, o)
print("NEGATIVE TESTS PASSED" if ok else "NEGATIVE TESTS FAILED")
sys.exit(0 if ok else 1)
