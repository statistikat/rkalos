#!/usr/bin/env python3
"""m26 probe: analyze the LAPACK-census per-call log for QR-input
repeatability. Reports per (m,n): calls, distinct input hashes, repeats, and
the distribution of the repeat distance (in calls). Cross-evaluation caching
requires repeats with distances >= one evaluation's call count."""
import sys
from collections import Counter, defaultdict

seen = {}
per = defaultdict(lambda: [0, set(), 0])
dists = defaultdict(Counter)
seq = 0
for line in open(sys.argv[1]):
    if not line.startswith("CALL dgeqrf ") or "QUERY" in line:
        continue
    try:
        parts = dict(p.split("=") for p in line.split()[2:])
        key = (parts["m"], parts["n"], parts["hash"])
    except (ValueError, KeyError):
        continue  # truncated tail line (aborted census run)
    seq += 1
    mn = (parts["m"], parts["n"])
    per[mn][0] += 1
    per[mn][1].add(parts["hash"])
    if key in seen:
        per[mn][2] += 1
        dists[mn][min(seq - seen[key], 1000000)] += 1
    seen[key] = seq

print(f"total dgeqrf real calls: {seq}")
for mn, (calls, hashes, repeats) in sorted(per.items()):
    print(f"m={mn[0]:>3s} n={mn[1]:>3s}: calls={calls} distinct={len(hashes)} repeats={repeats}")
    if repeats:
        common = ", ".join(f"dist {d}: {c}" for d, c in sorted(dists[mn].items())[:10])
        print(f"            repeat distances (first 10): {common}")
