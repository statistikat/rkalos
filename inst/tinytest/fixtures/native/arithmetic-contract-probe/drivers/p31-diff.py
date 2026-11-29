#!/usr/bin/env python3
"""m26 probe: compare two p31-dump outputs (head vs variant).
Decision tags must match byte-for-byte; value tags report max relative and
absolute deviation per tag. Lines are matched by (CASE, tag)."""
import math, sys

DECISION_PREFIXES = ("CASE ", "MODEL ", "COUNTS ", "STATUS ", "NUMERICS ")
VECTOR_TAGS = {"T", "Z", "L", "EAR", "EMA", "DIFF", "PRED", "INNOV", "INNOVMASK",
               "STDI", "STDMASK", "FVAR", "DVAR", "UKIND", "RB", "RA", "FSTATE",
               "P0F", "P0D", "PF", "PD", "GAINS"}
SCALAR_TAGS = {"H", "SSQ", "SLFV", "SLDV", "LLFIX", "PROFVAR", "PROFLL"}


def parse(path):
    out = {}
    case = "?"
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("CASE "):
            case = line.split()[1]
            continue
        tag = line.split()[0]
        out[(case, tag)] = line
    return out


def numbers(line):
    parts = line.split()[1:]
    vals = []
    for p in parts:
        if "=" in p:
            continue
        try:
            vals.append(float(p))
        except ValueError:
            pass
    return vals


def rel(a, b):
    if a == b:
        return 0.0
    scale = max(abs(a), abs(b))
    return abs(a - b) / scale if scale > 0 else abs(a - b)


def main():
    a = parse(sys.argv[1])
    b = parse(sys.argv[2])
    keys = sorted(set(a) | set(b))
    decision_fail = []
    value_rows = []
    byte_equal_cases = {}
    for key in keys:
        if key not in a or key not in b:
            decision_fail.append((key, "missing-line"))
            continue
        la, lb = a[key], b[key]
        if la == lb:
            byte_equal_cases[key[0]] = byte_equal_cases.get(key[0], True)
            continue
        case, tag = key
        byte_equal_cases[case] = False
        if tag.startswith(DECISION_PREFIXES) or tag in ("INNOVMASK", "STDMASK",
                                                        "UKIND", "RB", "RA"):
            decision_fail.append((key, f"DIFFERS\n  A: {la[:200]}\n  B: {lb[:200]}"))
            continue
        va, vb = numbers(la), numbers(lb)
        if len(va) != len(vb):
            decision_fail.append((key, f"length {len(va)} vs {len(vb)}"))
            continue
        mr = max((rel(x, y) for x, y in zip(va, vb)), default=0.0)
        ma_ = max((abs(x - y) for x, y in zip(va, vb)), default=0.0)
        if math.isnan(mr):
            decision_fail.append((key, "NaN comparison"))
            continue
        value_rows.append((case, tag, mr, ma_))
    print(f"lines compared: {len(keys)}")
    cases = sorted(byte_equal_cases)
    full_equal = [c for c in cases if byte_equal_cases.get(c, False)]
    print("BYTE-IDENTICAL cases:", " ".join(full_equal) if full_equal else "(none)")
    if decision_fail:
        print("DECISION-LINE DIFFS:")
        for (case, tag), why in decision_fail:
            print(f"  {case} {tag}: {why}")
    else:
        print("decision lines: all equal")
    agg = {}
    for case, tag, mr, ma_ in value_rows:
        r0, a0 = agg.get(case, (0.0, 0.0))
        agg[case] = (max(r0, mr), max(a0, ma_))
    if agg:
        print("max value deviation per case (relative, absolute):")
        for case in sorted(agg):
            print(f"  {case:28s} rel {agg[case][0]:.3e}  abs {agg[case][1]:.3e}")
    else:
        print("no value lines differ")
    return 1 if decision_fail else 0


sys.exit(main())
