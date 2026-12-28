#!/usr/bin/env python3
"""prints the result tables for REPORT.md directly from the logs"""
import os, re
L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "logs")
T = "T10 T12 T15_noiseless T15 T18 T24_noiseless T24 T24S T30".split()


def rd(f):
    p = os.path.join(L, f)
    return open(p).read() if os.path.exists(p) else ""


def tot(txt):
    m = re.search(r"total nodes=(\d+) bound evaluations=(\d+) cpu=([\d.]+) s wall=([\d.]+) s; subsets covered by finished jobs=(\d+)", txt)
    return (int(m[1]), int(m[2]), float(m[3]), float(m[4]), int(m[5])) if m else None


cs, cq, st = rd("check_settings.log"), rd("check_quantum.log"), rd("check_strategies.log")
print("| Test | Settings | Quantum numbers | Claimed bound | Exact local maximum | Verdict | Nodes (proof) | CPU s / wall s |")
print("|---|---|---|---|---|---|---|---|")
for t in T:
    s = "ok" if re.search(r"^%s\s.*=> OK" % t, cs, re.M) else "PROBLEM"
    blk = re.search(r"== %s : .*?(?=\n== |\nALL|\nSOME|\Z)" % t, cq, re.S)
    rows = re.findall(r"V=(\S+) .*-> (OK|MISMATCH)", blk[0]) if blk else []
    num = re.findall(r"score-with-loss err \S+ -> (OK|PROBLEM)", blk[0]) if blk else []
    q = "%d of %d ok" % (sum(r[1] == "OK" and n == "OK" for r, n in zip(rows, num)), len(rows))
    p, c = rd("prove_%s.log" % t), rd("control_%s.log" % t)
    b = int(re.search(r"claimed=(-?\d+)", p)[1])
    proved = "RESULT %s PROVED: no pair of deterministic strategies scores more than %d" % (t, b) in p
    att = re.search(r"RESULT %s EXCEEDS beta=%d: value (-?\d+)" % (t, b - 1), c)
    a = re.search(r"^%s\s+Alice.*score\s+(-?\d+),.*ATTAINED" % t, st, re.M)
    exact = proved and att and int(att[1]) == b and a and int(a[1]) == b
    n = tot(p)
    print("| %s | %s | %s | %d | %s | %s | %s | %.2f / %.2f |" % (t, s, q, b, "%d (attained)" % b if exact else "?", "**confirmed**" if exact and s == "ok" else "?", format(n[0], ","), n[2], n[3]) if n else "| %s | not finished |" % t)
print()
print("| Test | Orbits of answer patterns (all 2^m covered) | Control: answers Alice/Bob, agree/disagree pairs, score | Repeat without \\|S\\|<=\\|T\\|: nodes, CPU s | Repeat without symmetry: nodes, CPU s |")
print("|---|---|---|---|---|")
for t in T:
    p = rd("prove_%s.log" % t)
    o = re.search(r"subset orbits=(\d+) covering (\d+) = 2\^(\d+)", p)
    a = re.search(r"^%s\s+Alice answers\s+(\d+), Bob\s+(\d+) settings;\s+(\d+) pairs agree,\s+(\d+) disagree; score\s+(-?\d+)" % t, st, re.M)
    cells = []
    for k in ("nowlog", "nosym"):
        x = rd("prove_%s_%s.log" % (k, t))
        n = tot(x)
        cells.append("%s, %.1f, proved" % (format(n[0], ","), n[2]) if n and "RESULT %s PROVED" % t in x else ("-" if k == "nosym" else "not finished"))
    print("| %s | %s of 2^%s | %s/%s, %s/%s, %s | %s | %s |" % (t, format(int(o[1]), ","), o[3], a[1], a[2], a[3], a[4], a[5], cells[0], cells[1]) if o and a else "| %s | not finished |" % t)
print()
for f in ("validate_pairs", "validate_alice", "validate_random_a", "validate_random_b", "validate_large", "brute_T10", "brute_T12", "planted", "check_counts"):
    print("--", f)
    print(rd(f + ".log").strip())
