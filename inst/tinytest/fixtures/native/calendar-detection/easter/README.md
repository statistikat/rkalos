# 21-I stage 2 — JVM Easter battery + native replay corpus (2026-11-28)

Frozen evidence for the native `EasterDetectionModule` port (contract:
`docs/contracts/x13-automatic-pipeline-contract.md`, "Easter step (21-I stage
2)"). Companion to the stage-1 TD-only corpus one level up; the stage-1 files
are untouched by this slice (its 11 frozen native replays reproduce
byte-identically against the stage-2 library — `tables/stage1-regression.txt`).

## Scope of the captured machine

The decoder's TEST_ADD/Auto easter shape: `X13SpecDecoder` (offsets 334-351)
turns a live easter spec into the `EasterDetectionModule` battery with the
candidate durations `{1, 8, 15}`; `X13ModelBuilder` adds the columns through
`EasterVariable(Easter, duration, preComputed = -1, end = -1)` (Gregorian).
The native core maps `use_easter_detection` onto exactly this battery. The
TEST_REMOVE shape (decoder offsets 312-325: one candidate plus a spec-carried
easter column in the *initial* description, `X13ModelBuilder.initializeEaster`)
is outside the native domain — the `e1rem` cells are captured as probe context
only and are never replay targets. The request exposes no easter *type* — the
battery is the Gregorian `Easter` computus, so the JVM's `JulianEaster` and
`SCEaster` types cannot be requested (the I-5 disposition: julian detection
refused, no live caller). The battery shares the decoder's single `AICcComparator` with the
ATD step, so its threshold is `td_aicc_diff` (0.0 in the pinned fixtures).

## Capture protocol

`drivers/EaProbe.java` runs the pinned 3.9.0 jars (same factory as stage 1)
under the bridge domain (`_JAVA_OPTIONS=-XX:+UnlockDiagnosticVMOptions
-XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog`, javac/java 21) and
prints, through `X13Kernel` observers, the full `det ATD`/`det EAS` info
payloads (`evt` ids, per-arm `n/eff/np/ssq/aicc` at `%.17g`), the template
`specinfo` line, an explicit `coremap` line for what the native core maps the
spec onto, and the final `fact`/`var` lines. Every cell is captured twice
(`drivers/run_ea_battery.sh`); the frozen `captures/` set is run1, and run2 is
byte-identical modulo the `timing` line (12/12, `.err` identical) — re-verified
after the probe gained the `coremap` line. Cells: rsa4, rsa5c, eonotd (TEST_ADD
Auto battery) and the rsa3 baseline, each on clean/tdeff/air from
`drivers/ea-corpora.txt` (byte-identical to the stage-1
`../drivers/td1-corpora.txt`), plus the e1rem context cells. The battery
results were cross-checked cell-by-cell against the independent m16-p7 P7Probe
capture (bests and all ssq bits identical).

## Native replay and tables

`drivers/ea_replay.cpp` (+ `run_ea_replays.sh`) replays the same twelve cells
through the native automatic driver, single-thread and niced, doubled for the
determinism gate (12/12 byte-identical); `drivers/make_tables.py` pairs the
streams by ordinal and writes `tables/{eas,atd}-firings.csv` and
`tables/decision-bits.csv`.

- **ATD**: 12/12 paired firings, every decision bit equal.
- **EAS**: 17/18 paired firings, 16 with equal `best`. The single divergence
  is `rsa5c/tdeff round1.eas`: the JVM fires it on a refine state the native
  driver inherited differently from 21-H (the same state that moves the frozen
  stage-1 replay), not on the battery — the round-1 ATD ssq differs
  (JVM 0.16890161203906898, native 0.16836607400744141, byte-equal to the
  frozen stage-1 TD-only replay) and the JVM round-1 ATD ssq is identical with
  and without the easter leg, so the divergence is easter-independent.
- **State-clean firings** (the pre-round `eas0` everywhere; all ordinals in the
  six non-tdeff cells): streams agree to ≤ 81 ulp (ssq) / ≤ 24 ulp (aicc) and
  every decision bit matches.
- **Finals**: bit-exact for rsa4/tdeff, rsa5c/air, eonotd/air; rsa5c/tdeff
  within 5 ulp with identical orders. `rsa4/air` is the stage-1 `td7noe/air`
  class borderline outlier (native accepts AO 1951-05 with |t| = 3.9015 against
  cv 3.8898377639404154, margin 0.0117; JVM does not — every ATD/EAS bit and
  the paired likelihoods agree to ≤ 7 ulp). The three clean cells keep the
  pre-existing 21-H degenerate-variance gap, and eonotd/tdeff the inherited
  refine/AMI ODM-boundary divergence; both were already in the stage-1 README.

## The round flip (acceptance centerpiece)

`rsa5c/tdeff` shows the easter variable leave and re-enter across rounds: the
captured bests run `−1 → 0 → −1` (eas0, round1.eas, round2.eas) with raw-AICC
margins 2.0876 / 21.0521 / **0.768981**. `tests/test_x13_automatic_easter.cpp`
pins the captured streams (bit patterns, `%.17g`) and replays them through the
machine's own `kalos::jvm_aicc_select_best` — the JVM's answers, flip included,
*follow from the pinned stream*; the margin-0.768981 shape and all margins
≥ 0.1 are gated (the generator refuses below). The full-pipeline round-2
firing answers `−1` exactly like the JVM.

## Contents

- `captures/` — 12 double-captured JVM cells (`.out`/`.err`, run1 frozen).
- `replay/` — 12 frozen native replays (run1; run2 byte-identical).
- `drivers/` — `EaProbe.java`, `run_ea_battery.sh`, `ea_replay.cpp`,
  `run_ea_replays.sh`, `make_tables.py`, `ea-corpora.txt`.
- `javap/` — `EasterDetectionModule` (+ `Builder`), `EasterSpec`,
  `EasterVariable`, `X13ModelBuilder`, `AICcComparator`, `X13SpecDecoder`.
- `tables/` — generated pairing tables, `stage1-regression.txt`, and the
  load-bracketed `tier3-timing.{csv,txt}` cost/determinism lane.
- `SHA256SUMS.csv` — hashes of every file here.

## Lane environment

The native replays and every test link the pinned OpenBLAS. If the test tree
is configured with `-DOpenBLAS_ROOT=<pinned>` but the binaries pick up the
system `libopenblas.so.0` at run time they die on `LAPACKE_dsyev_work`, so the
lanes run with `LD_LIBRARY_PATH=<pinned>/lib` (the ASan/UBSan lane sets it too:
`ASAN_OPTIONS=halt_on_error=1:abort_on_error=1`,
`UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1`, single thread).
