#!/usr/bin/env python3
"""Split an evalpair LAPACK census log into legs: the driver runs
base(9 reps) then delta legs (9 reps each, delta order 1e-6, 1e-4, 1e-2), so
the log splits in four equal blocks. For each (sym,m,n) family report per-leg
unique inputs and cross-leg subset fraction (theta-invariance witness)."""
import sys
from collections import defaultdict

calls = []
for line in open(sys.argv[1]):
    parts0 = line.split()
    if len(parts0) < 2 or parts0[0] != "CALL" or "QUERY" in line:
        continue
    if parts0[1] not in ("dgeqrf", "dgelsy"):
        continue
    parts = dict(p.split("=") for p in parts0[2:])
    calls.append((parts0[1], parts["m"], parts["n"], parts["hash"]))

n = len(calls)
# equal reps per leg (driver emits leg markers on stdout, not in this log)
q = n // 4
legs = [calls[0:q], calls[q:2*q], calls[2*q:3*q], calls[3*q:]]

fam = defaultdict(lambda: [defaultdict(int) for _ in range(4)])
calls_per = defaultdict(lambda: [0] * 4)
for li, leg in enumerate(legs):
    for sym, m, nn, h in leg:
        fam[(sym, int(m), int(nn))][li][h] += 1
        calls_per[(sym, int(m), int(nn))][li] += 1

print(f"real calls={n} per-leg block={q}")
print(f"{'sym':6s} {'m':>3s} {'n':>3s} {'calls/leg':>16s} {'uniq/leg':>16s} "
      f"{'leg1∩leg0':>10s} {'leg2∩leg0':>10s} {'leg3∩leg0':>10s}")
for key in sorted(fam):
    sets = fam[key]
    if sum(len(s) for s in sets) < 3:
        continue
    subs = []
    for li in (1, 2, 3):
        shared = sum(v for h, v in sets[li].items() if h in sets[0])
        subs.append(f"{shared}/{calls_per[key][li]}")
    uniq = "/".join(str(len(s)) for s in sets)
    calls_ = "/".join(str(c) for c in calls_per[key])
    print(f"{key[0]:6s} {key[1]:3d} {key[2]:3d} {calls_:>16s} {uniq:>16s} "
          f"{subs[0]:>10s} {subs[1]:>10s} {subs[2]:>10s}")
