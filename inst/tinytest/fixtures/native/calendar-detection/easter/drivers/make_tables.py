#!/usr/bin/env python3
"""m18-easter stage-2: generate the frozen evidence tables from the captures
(run1/ JVM Easter-battery outputs) and the native replays (replay/). Ordinal
pairing is explicit per machine (ATD and EAS streams are paired separately):
a count mismatch shows as a '-' row, never as a silent shift. Stream status
per firing: 'exact' (all decision bits + every n/eff/np + every ssq/aicc bit
pattern equal), 'ulp' (equal bits, values within 64 ulp), 'bits' (best and the
n/eff/np integers equal, values further apart), 'state-divergent' (integers
differ - the feeding model state differs), 'jvm-only'/'native-only'."""
import csv
import re
import struct
from pathlib import Path

_here = Path(__file__).resolve().parent
ROOT = _here.parent if _here.name == "drivers" else _here
CAP = ROOT / "captures"
REP = ROOT / "replay"
TAB = ROOT / "tables"
TAB.mkdir(exist_ok=True)

TPLS = ["rsa4", "rsa5c", "eonotd"]
KINDS = ["clean", "tdeff", "air"]
# Cells whose full-pipeline state the native replay reproduces (established by
# this table; the 21-I stage-1 refine/AMI residuals carry over to the tdeff
# re-fires). The pre-round (ordinal 1) firing is state-clean everywhere.
STATE_CLEAN = {("rsa4", "clean"), ("rsa4", "air"), ("rsa5c", "clean"),
               ("rsa5c", "air"), ("eonotd", "clean"), ("eonotd", "air")}


def ulp_diff(a: float, b: float) -> int:
    """Distance in ulps between two doubles (IEEE total-order trick)."""
    def order(x: float) -> int:
        i = struct.unpack("<q", struct.pack("<d", x))[0]
        return -(i & 0x7FFFFFFFFFFFFFFF) - 1 if i < 0 else i

    return abs(order(a) - order(b))


NUM = r"-?[0-9][0-9.eE+-]*"


def parse(path: Path, prefix: str):
    """The 'det <prefix>' lines, in order of appearance: (id, best, names,
    tuples). id is the JVM event number ('evt7') or, for a native replay, the
    chain stage of the same machine in execution order ('eas0', 'round1.eas').
    Each tuple is (n, eff, np, ssq, aicc) for one likelihood block (ll0/ll[k]);
    the JVM lines carry bic2/bicc between ssq and aicc, the native lines do
    not, so every field is read by name inside its own block."""
    txt = path.read_text()
    key = f"det {prefix} "
    tag = prefix.lower()
    stages = re.findall(r"^chain (\S*" + tag + r"\S*) r\d", txt, re.M)
    rows, seen = [], 0
    for line in txt.splitlines():
        if key not in line:
            continue
        best = int(re.search(r"best=(-?\d+)", line).group(1))
        names = re.search(r"names=\[([^\]]*)\]", line).group(1)
        m = re.match(r"evt (\d+)", line)
        ident = f"evt{m.group(1)}" if m else (
            stages[seen] if seen < len(stages) else "-")
        seen += 1
        start = line.index(" ll0") if " ll0" in line else line.index(" ll[0]")
        chunks = re.split(r"\s(?:ll0|ll\[\d+\])\s", line[start:])
        blocks = []
        for chunk in chunks[1:]:
            def field(key, chunk=chunk):
                m = re.search(key + r"=(" + NUM + r")", chunk)
                return m.group(1) if m else ""
            blocks.append((field("n"), field("eff"), field("np"),
                           field("ssq"), field("aicc")))
        rows.append((ident, best, names, blocks))
    seen += 1
    return rows


def status(j, n):
    """(class, ssqMaxUlp, aiccMaxUlp, ll0Delta). Class: exact (every bit equal),
    ulp (<= 64 ulp on both series), bits (integers equal, further apart),
    state-divergent (the n/eff/np integers differ - the feeding model state
    differs), BEST-DIVERGENT, jvm-only, native-only."""
    if j is None or n is None:
        return ("jvm-only" if j else "native-only"), "", "", ""
    if j[1] != n[1]:
        return "BEST-DIVERGENT", "", "", ""
    ints_equal = all(a[:3] == b[:3] for a, b in zip(j[3], n[3]))
    if not ints_equal or len(j[3]) != len(n[3]):
        return "state-divergent", "", "", ""
    worst_ssq = worst_aicc = 0
    for a, b in zip(j[3], n[3]):
        worst_ssq = max(worst_ssq, ulp_diff(float(a[3]), float(b[3])))
        worst_aicc = max(worst_aicc, ulp_diff(float(a[4]), float(b[4])))
    worst = max(worst_ssq, worst_aicc)
    tag = "exact" if worst == 0 else "ulp" if worst <= 64 else "bits"
    return (tag, str(worst_ssq), str(worst_aicc),
            f"{float(j[3][0][4]) - float(n[3][0][4]):.3e}")


def margin(blocks, best):
    """The distance from the comparator boundary (aicDiff = 0): |baseline -
    best candidate|. The direction of the decision is the best column; the
    magnitude here is what the pin policy gates on (>= 0.1 to pin)."""
    base = float(blocks[0][4])
    best_arm = min(float(b[4]) for b in blocks[1:])
    return abs(base - best_arm)


with open(TAB / "eas-firings.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["template", "corpus", "ordinal", "jvm_evt", "jvm_best",
                "jvm_names", "jvm_ll0_aicc", "native_stage", "native_best",
                "native_ll0_aicc", "ssq_max_ulp", "aicc_max_ulp", "ll0_delta",
                "margin", "state_clean", "best_match", "names_match",
                "pair_status", "stream_status"])
    for tpl in TPLS:
        for kind in KINDS:
            jf = parse(CAP / f"{tpl}-{kind}.out", "EAS")
            nf = parse(REP / f"replay-{tpl}-{kind}-native.out", "EAS")
            for i in range(max(len(jf), len(nf))):
                j = jf[i] if i < len(jf) else None
                n = nf[i] if i < len(nf) else None
                st, ulp_ssq, ulp_aicc, dl = status(j, n)
                pair = ("paired" if j and n else
                        "jvm-only" if j else "native-only")
                w.writerow([
                    tpl, kind, i + 1,
                    j[0] if j else "", j[1] if j else "", j[2] if j else "",
                    j[3][0][4] if j else "",
                    n[0] if n else "", n[1] if n else "",
                    n[3][0][4] if n else "",
                    ulp_ssq, ulp_aicc, dl,
                    f"{margin(j[3], j[1]):.6f}" if j else "",
                    "yes" if (tpl, kind) in STATE_CLEAN or i == 0 else "no",
                    "yes" if j and n and j[1] == n[1] else ("NO" if j and n else ""),
                    "yes" if j and n and j[2] == n[2] else ("NO" if j and n else ""),
                    pair, st])

with open(TAB / "atd-firings.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["template", "corpus", "ordinal", "jvm_evt", "native_stage",
                "jvm_best", "native_best", "ssq_max_ulp", "aicc_max_ulp",
                "best_match", "names_match", "pair_status", "stream_status"])
    for tpl in TPLS:
        for kind in KINDS:
            jf = parse(CAP / f"{tpl}-{kind}.out", "ATD")
            nf = parse(REP / f"replay-{tpl}-{kind}-native.out", "ATD")
            for i in range(max(len(jf), len(nf))):
                j = jf[i] if i < len(jf) else None
                n = nf[i] if i < len(nf) else None
                st, ulp_ssq, ulp_aicc, _ = status(j, n)
                pair = ("paired" if j and n else
                        "jvm-only" if j else "native-only")
                w.writerow([tpl, kind, i + 1, j[0] if j else "",
                            n[0] if n else "", j[1] if j else "",
                            n[1] if n else "", ulp_ssq, ulp_aicc,
                            "yes" if j and n and j[1] == n[1] else
                            ("NO" if j and n else ""),
                            "yes" if j and n and j[2] == n[2] else
                            ("NO" if j and n else ""), pair, st])


def jvm_facts(path: Path) -> dict:
    txt = path.read_text()

    def one(pat):
        m = re.search(pat, txt)
        return m.group(1) if m else ""

    return {
        "log": one(r"fact \S+ log (\S+)"),
        "lop": one(r"lopTransform (\S+)"),
        "orders": one(r"fact \S+ orders (\d \d \d \d \d \d)"),
        "variables": one(r"fact \S+ variables (\d+)"),
        "easter_vars": "easter" if "name=easter " in txt else "",
        "ll": one(r"fact \S+ ll (\S+) adjll"),
        "aicc": one(r"adjll \S+ aicc (\S+) ssq"),
    }


def native_facts(path: Path) -> dict:
    txt = path.read_text()
    out = {"log": "", "lop": "", "orders": "", "n_outliers": "",
           "easter_vars": "", "ll": "", "aicc": ""}
    m = re.search(r"^fact log=(\d) mean=(\d) orders (\d \d \d \d \d \d)$", txt,
                  re.M)
    if m:
        out["log"] = "true" if m.group(1) == "1" else "false"
        out["orders"] = m.group(3)
    m = re.search(r"^fact ll=(\S+) aicc=(\S+) eff=(\d+)", txt, re.M)
    if m:
        out["ll"], out["aicc"] = m.group(1), m.group(2)
    m = re.search(r"^chain final .*?n_outliers=(\d+)", txt, re.M)
    if m:
        out["n_outliers"] = m.group(1)
    out["lop"] = "td-column" if re.search(r"^landed .*(?:^|\s)lp(\s|$)", txt,
                                          re.M) else (
        "LeapYear" if re.search(r"^auto_calendar preadjust=1", txt, re.M)
        else "none")
    out["easter_vars"] = "easter" if re.search(r"^landed .*(?:^|\s)easter(\s|$)",
                                               txt, re.M) else ""
    return out


with open(TAB / "decision-bits.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["template", "corpus", "jvm_log", "jvm_lop", "jvm_orders",
                "jvm_variables", "jvm_easter", "native_log", "native_lop",
                "native_orders", "native_n_outliers", "native_easter",
                "jvm_ll", "native_ll", "ll_ulp", "jvm_aicc", "native_aicc",
                "aicc_ulp", "final_match"])
    for tpl in TPLS:
        for kind in KINDS:
            j = jvm_facts(CAP / f"{tpl}-{kind}.out")
            n = native_facts(REP / f"replay-{tpl}-{kind}-native.out")
            ll_ulp = aicc_ulp = ""
            match = "state-divergent"
            try:
                ll_ulp = ulp_diff(float(j["ll"]), float(n["ll"]))
                aicc_ulp = ulp_diff(float(j["aicc"]), float(n["aicc"]))
                match = ("exact" if ll_ulp <= 4 else
                         "ulp" if ll_ulp <= 64 else "divergent")
            except (KeyError, ValueError):
                pass
            w.writerow([tpl, kind, j.get("log"), j.get("lop"), j.get("orders"),
                        j.get("variables"), j.get("easter_vars"), n.get("log"),
                        n.get("lop"), n.get("orders"), n.get("n_outliers"),
                        n.get("easter_vars"), j.get("ll"), n.get("ll"), ll_ulp,
                        j.get("aicc"), n.get("aicc"), aicc_ulp, match])

print("wrote", TAB / "eas-firings.csv", TAB / "atd-firings.csv",
      TAB / "decision-bits.csv")
