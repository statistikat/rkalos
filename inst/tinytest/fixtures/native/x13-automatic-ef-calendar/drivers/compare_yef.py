#!/usr/bin/env python3
"""m23-yef Tier-B residuals: pair the native yef_capture runs against the
JVM YefProbe battery cell-by-cell. Reports y_ef residuals with per-shape
measured budgets, plus the coefficients/covariance/response/ssq witnesses.
Usage: compare_yef.py <jvm-dir> <nat-dir> <cell1> <cell2> ...
"""
import pathlib
import struct
import sys

QUALIFIED = {
    # shape-class budgets (measured; see the panel README): standard shapes
    # pin at the engine floor; the (2,2,1)(0,1,1) tdeff shape carries its
    # seasonal MA at |1 + bq| = 1.26e-5 inside the unit circle — SE recursion
    # conditioning class.
    "td2noe/tdeff": 5e-12, "rsa4/tdeff": 5e-12,
    "td2noe/air": 1e-12, "td7noe/tdeff": 1e-12, "td2noadj/air": 1e-12,
    "rsa5c/air": 1e-12, "eonotd/air": 1e-12, "rsa3/air": 1e-12,
}


def parse(path):
    rows = {}
    files = sorted(path.glob("*.out")) if path.is_dir() else [path]
    for f in files:
        cell = None
        for line in f.read_text().splitlines():
            parts = line.split()
            if not parts:
                continue
            if parts[0] == "case":
                cell = parts[1]
            elif cell is not None and (parts[0].startswith("y_ef_") or parts[0] in (
                    "coefficients", "fact", "var", "dmx", "dmxrow", "cov", "ty")):
                rows.setdefault(cell, []).append(parts)
    out = {}
    for cell, lines in rows.items():
        d = {}
        for parts in lines:
            if parts[0].startswith("y_ef_"):
                d[parts[0]] = [int(h, 16) for h in parts[4:]]
            elif parts[0] == "coefficients":
                d["coefficients"] = [int(h, 16) for h in parts[1:]]
            elif parts[0] == "cov":
                d["cov"] = [int(h, 16) for h in parts[1:]]
            elif parts[0] == "ty":
                d["ty"] = [int(h, 16) for h in parts[3:]]
            elif parts[0] == "fact" and "ssq" in parts:
                d["ssq"] = int(parts[parts.index("ssq") + 1], 16)
                d["npar"] = int(parts[parts.index("npar") + 1])
                d["eff"] = int(parts[parts.index("eff") + 1])
            elif parts[0] == "fact" and ("log" in parts):
                d["log"] = parts[parts.index("log") + 1]
                d["mean"] = parts[parts.index("mean") + 1]
                d["lop"] = parts[parts.index("lopTransform") + 1]
            elif parts[0] == "var":
                d.setdefault("vars", []).append(parts[2])
            elif parts[0] == "dmxrow":
                d.setdefault("dmxrows", []).append([float(v) for v in parts[2:]])
            elif parts[0] == "dmx" and parts[2] == "null":
                d["dmxnull"] = True
        out[cell] = d
    return out


def rel(a, b):
    return abs(a - b) / abs(b) if b != 0 else (0.0 if a == 0 else float("inf"))


def ulps(a, b):
    ia, ib = struct.unpack("<Q", struct.pack("<d", a)), struct.unpack("<Q", struct.pack("<d", b))
    return abs(ia[0] - ib[0])


def bits(h):
    return struct.unpack("<d", struct.pack("<Q", h))[0]


def main():
    jvm = parse(pathlib.Path(sys.argv[1]))
    nat = parse(pathlib.Path(sys.argv[2]))
    cells = sys.argv[3:]
    worst_all = 0.0
    gate = "PASS"
    for cell in cells:
        j, n = jvm[cell], nat[cell]
        if cell not in QUALIFIED:
            continue
        budget = QUALIFIED[cell]
        klass = "illcond" if budget > 1e-12 else "standard"
        ok = ("lop " + ("OK" if j["lop"] == n.get("lop") else "diff"),
              "mean " + ("OK" if j["mean"] == n.get("mean") else "diff"),
              "log " + ("OK" if j["log"] == n.get("log") else "diff"),
              "npar " + ("OK" if j["npar"] == n.get("npar") else "diff"))
        line = (f"{cell:14s} {klass:8s} {' '.join(ok)} "
                f"ssq_rel {rel(bits(n['ssq']), bits(j['ssq'])):.3e} "
                f"({ulps(bits(n['ssq']), bits(j['ssq']))}u)")
        worst_c = max((rel(bits(nc), bits(jc)) for jc, nc in zip(j["coefficients"], n["coefficients"])), default=0.0)
        coef_tag = "bit" if all(a == b for a, b in zip(j["coefficients"], n["coefficients"])) else "ulp"
        line += f" coef_rel {worst_c:.3e} ({coef_tag})"
        if "ty" in j and "ty" in n:
            ty_same = j["ty"] == n["ty"] and len(j["ty"]) == len(n["ty"])
            line += f" ty {'BIT' if ty_same else 'DIFF'}({len(n['ty'])})"
            if not ty_same:
                gate = "STOP"
        if "cov" in j and "cov" in n:
            worst_v = max((rel(bits(a), bits(b)) for a, b in zip(n["cov"], j["cov"])), default=0.0)
            cov_tag = "bit" if j["cov"] == n["cov"] else f"{max(ulps(bits(a), bits(b)) for a, b in zip(n['cov'], j['cov']))}u"
            line += f" cov_rel {worst_v:.3e} ({cov_tag})"
        worst_y, worst_u, nh = 0.0, 0, 0
        for h in (1, 7, 12):
            key = f"y_ef_{h}"
            assert len(j[key]) == len(n[key]), f"{cell} {key} length"
            for a, b in zip(n[key], j[key]):
                if a == b:
                    continue
                worst_y = max(worst_y, rel(bits(a), bits(b)))
                worst_u = max(worst_u, ulps(bits(a), bits(b)))
                nh += 1
        nt = sum(len(j[f"y_ef_{h}"]) for h in (1, 7, 12))
        line += f" y_ef_rel {worst_y:.3e} ({worst_u}u, {nh}/{nt} moved)"
        dmx_tag = "OK" if (len(j.get("dmxrows", [])) == 12 or j.get("dmxnull")) else "?"
        line += f" dmx {dmx_tag}"
        worst_all = max(worst_all, worst_y)
        if worst_y > budget:
            gate = "STOP"
            line += "  << OVER BUDGET"
        print(line)
    print(f"QUALIFIED-CORPUS WORST y_ef RELATIVE: {worst_all:.3e}")
    print("GATE (per-class budgets):", gate)


main()
