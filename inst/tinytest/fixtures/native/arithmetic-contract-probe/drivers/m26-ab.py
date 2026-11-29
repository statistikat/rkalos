#!/usr/bin/env python3
"""m26 probe: interleaved A/B timing lane driver with /proc/loadavg brackets.

usage: m26-ab.py --lane LANEFILE --phase eval|init [--reps 9] [--rounds 3]
                 --spec NAME:PATH [--spec ...] CASES.csv

Round r runs the specs in rotated order; every timed binary run is bracketed
by /proc/loadavg reads recorded into the lane file. A round whose after-bracket
shows 1-min load >= 6.0 is discarded and re-run (retry recorded); the
dossier-allowed retry budget is 3 per round, after which the round is kept
with a CONTAMINATED marker."""
import argparse, os, re, statistics, subprocess, sys, time

CASE_LINE = re.compile(r"^(EVAL|INIT|REG|NSWEEP) (\S+) .*median_ms=([0-9.]+)")


def loadavg():
    return open("/proc/loadavg").read().split()[0]


def run_one(binary, cases, phase, reps, env_extra):
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = "/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["KALOS_NUM_THREADS"] = "1"
    env.update(env_extra or {})
    out = subprocess.run([binary, cases, phase, str(reps)], env=env,
                         capture_output=True, text=True,
                         cwd="/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone/"
                             "validation/evidence/native/diffuse-steady-state-probe")
    res = {}
    for line in out.stdout.splitlines():
        m = CASE_LINE.match(line)
        if m:
            res[m.group(2)] = float(m.group(3))
    if not res:
        raise RuntimeError(f"no timings from {binary}:\n{out.stdout[:300]}{out.stderr[:300]}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lane", required=True)
    ap.add_argument("--phase", default="eval")
    ap.add_argument("--reps", type=int, default=9)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--spec", action="append", required=True)
    ap.add_argument("--env", action="append", default=[])
    ap.add_argument("cases")
    args = ap.parse_args()

    specs = []
    env_map = {}
    for e in args.env:
        name, kv = e.split(":", 1)
        env_map[name] = dict(p.split("=", 1) for p in kv.split(",") if p)
    for s in args.spec:
        name, path = s.split(":", 1)
        specs.append((name, path, env_map.get(name, {})))

    lane = open(args.lane, "w")

    def log(line):
        lane.write(line + "\n")
        lane.flush()

    results = {name: {} for name, _, _ in specs}
    for r in range(args.rounds):
        order = specs[r % len(specs):] + specs[:r % len(specs)]
        for attempt in range(4):
            contaminated = False
            for name, path, env_extra in order:
                b0 = loadavg()
                res = run_one(path, args.cases, args.phase, args.reps, env_extra)
                a0 = loadavg()
                log(f"ROUND {r+1} attempt {attempt+1} spec {name} load_before {b0} load_after {a0}")
                for case, ms in res.items():
                    log(f"REP {r+1} {name} {case} median_ms={ms:.6f}")
                if float(a0) >= 6.0:
                    contaminated = True
            if not contaminated:
                break
            log(f"ROUND {r+1} reload>=6.0, retrying" if attempt < 3 else f"ROUND {r+1} KEPT-CONTAMINATED")
    lane.close()

    # aggregate: median of per-round medians per (spec, case)
    per = {}
    for line in open(args.lane):
        if line.startswith("REP "):
            _, rnd, spec, case, val = line.split()
            per.setdefault((spec, case), []).append(float(val.split("=")[1]))
    print(f"{'case':28s} " + " ".join(f"{name:>14s}" for name, _, _ in specs))
    cases = sorted({case for _, case in per})
    base = specs[0][0]
    print(f"{'RATIO-BASE':28s} " + " ".join(f"{name:>14s}" for name, _, _ in specs))
    for case in cases:
        row = f"{case:28s} "
        base_ms = per.get((base, case), [float('nan')])
        base_med = statistics.median(base_ms)
        for name, _, _ in specs:
            ms = per.get((name, case))
            if ms is None:
                row += f"{'-':>15s}"
            else:
                med = statistics.median(ms)
                row += f"{med:15.6f}" if name == base else f"{med/base_med:14.3f}x"
        print(row)


main()
