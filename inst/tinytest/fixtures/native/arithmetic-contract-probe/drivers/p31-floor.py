#!/usr/bin/env python3
"""m26 probe: floor table — kalos live medians (median of per-round medians
across floor lane rounds) vs the frozen item-29 JVM references and the live
JVM re-anchor (warm eval=1..5 medians, item-29 convention)."""
import glob, os, re, statistics, sys

lane = sys.argv[1]       # floor lane file (m26-ab.py REP lines, spec head)
corpus = sys.argv[2]     # item-29 corpus dir
jvm_live = sys.argv[3]   # tables/jvm-live or '-'

kalos = {}
per = {}
for line in open(lane):
    if line.startswith("REP "):
        _, rnd, spec, case, val = line.split()
        per.setdefault(case, []).append(float(val.split("=")[1]))
for case, v in per.items():
    kalos[case] = statistics.median(v)

def jvm_medians(path):
    out = {}
    for f in glob.glob(os.path.join(path, "*.txt")):
        base = os.path.basename(f)
        base = base.split(".")[0][len("jvm-"):]
        totals = []
        for line in open(f):
            m = re.search(r"eval=(\d+) .*total-ns=(\d+)", line)
            if m and 1 <= int(m.group(1)) <= 5:
                totals.append(int(m.group(2)) / 1e6)
        if totals:
            out[base] = statistics.median(totals)
    return out

jvm_frozen = jvm_medians(os.path.join(corpus, "jvm"))
jvm_live_map = jvm_medians(jvm_live) if jvm_live != "-" else {}
# jvm-live files are named jvm-<case>.passN.txt -> base parsing above splits on
# '.' first so base is fine; map both pass files into the same case key.

alias = {"real-airline-noreg": "airline-noreg", "real-airline-x": "airline-x",
         "real-airline-gaps-x": "airline-gaps-x", "syn-airline12": "airline-noreg",
         "syn-stat-arma21": "stat-arma21", "syn-stat-sarma11": "stat-sarma11",
         "syn-airline4": "airline4", "syn-mixed4": "mixed4", "d2-arma12": "d2",
         "nearur-airline": "nearur", "nearni-airline": "nearni",
         "slow-seasonal": "slow", "leadgap-airline-x": "airline-gaps-x",
         "real-airline-redundant-x": None, "real-airline-zerocol-x": None}

print(f"{'case':28s} {'kalos_ms':>9s} {'jvm_frozen':>10s} {'ratio_f':>8s} {'jvm_live':>9s} {'ratio_l':>8s}")
for case in sorted(kalos):
    j = alias.get(case, case)
    line = f"{case:28s} {kalos[case]:9.3f}"
    if j and j in jvm_frozen:
        line += f" {jvm_frozen[j]:10.3f} {kalos[case]/jvm_frozen[j]:8.1f}"
        lv = jvm_live_map.get(j)
        if lv:
            line += f" {lv:9.3f} {kalos[case]/lv:8.1f}"
    print(line)
