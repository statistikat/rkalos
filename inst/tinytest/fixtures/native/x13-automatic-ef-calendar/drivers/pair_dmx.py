#!/usr/bin/env python3
"""m23-yef design-row pairing: JVM YefProbe `dmxrow` extended rows vs the
native `natdmxrow` calendar-column regeneration. Compares the JVM row PREFIX
(the leading calendar columns, in model order) value-identically.
Usage: pair_dmx.py <jvm-cell.out> <nat-cell.out>"""
import pathlib
import sys


def parse(path, tag):
    rows = {}
    for line in path.read_text().splitlines():
        parts = line.split()
        if parts and parts[0] == tag:
            rows[int(parts[1])] = [float(v) for v in parts[2:]]
    return rows


jvm = parse(pathlib.Path(sys.argv[1]), "dmxrow")
nat = parse(pathlib.Path(sys.argv[2]), "natdmxrow")
jvm_empty = all(len(v) == 0 for v in jvm.values()) if jvm else True
nat_empty = all(len(v) == 0 for v in nat.values()) if nat else True
if nat_empty and (not jvm or jvm_empty):
    print(f"{sys.argv[1].split('/')[-1]}: no calendar columns on either side -> "
          "MATCH (empty extended design)")
    sys.exit(0)
assert set(jvm) == set(nat), f"row set mismatch {sorted(jvm)[:3]}.. vs {sorted(nat)[:3]}.."
worst = 0
mismatch = 0
for j in sorted(nat):
    nv = nat[j]
    jv = jvm[j][:len(nv)]
    for a, b in zip(jv, nv):
        if a != b:
            mismatch += 1
            worst = max(worst, abs(a - b))
status = "BIT-IDENTICAL" if mismatch == 0 else f"DIFF ({mismatch} values, max abs {worst:.3e})"
print(f"{sys.argv[1].split('/')[-1]}: {len(nat)} rows x {len(next(iter(nat.values())))} calendar cols -> {status}")
