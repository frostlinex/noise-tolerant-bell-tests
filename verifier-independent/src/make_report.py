#!/usr/bin/env python3
"""assembles REPORT.md from src/report_body.md and the numbers in the logs"""
import os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(H, "..", "logs")
out = subprocess.run([sys.executable, os.path.join(H, "make_tables.py")], capture_output=True, text=True, check=True).stdout
t1, t2 = out.split("\n\n")[:2]
inst = runs = 0
parts = {}
for f in ("pairs", "alice", "random_a", "random_b", "large"):
    x = open(os.path.join(L, "validate_%s.log" % f)).read()
    m = re.search(r"(\d+) instances, \d+ with maximum > 0, (\d+) prover runs, all equal to brute force", x)
    parts[f] = int(m[1])
    inst += int(m[1])
    runs += int(m[2])
val = ("%d instances with 3 to 11 settings, %d prover runs (%d with every pair of strategies enumerated, %d with random weights, %d with 7 to 11 settings of a real test)."
       % (inst, runs, parts["pairs"], parts["random_a"] + parts["random_b"], parts["large"]))
pl = open(os.path.join(L, "planted.log")).read()
rows = re.findall(r"PLANTED \S+: (\d+) strategy patterns .* missed: (\d+)", pl)
assert len(rows) == 9 and all(r[1] == "0" for r in rows)
body = open(os.path.join(H, "report_body.md")).read()
for k, v in (("@@TABLE1@@", t1), ("@@TABLE2@@", t2), ("@@VALIDATION@@", val), ("@@PLANTED@@", format(sum(int(r[0]) for r in rows), ","))):
    assert body.count(k) == 1
    body = body.replace(k, v)
assert "@@" not in body
if "not finished" in body or "| ? |" in body or "PROBLEM" in body:
    print("WARNING: report contains unfinished entries")
open(os.path.join(H, "..", "REPORT.md"), "w").write(body)
print("REPORT.md written")
