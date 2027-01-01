# Arithmetic-contract performance probe corpus (item-29/30 performance line, probe slice)

Frozen probe measurements supporting
[`docs/arithmetic-contract-probe-2026-11-29.md`](https://github.com/statistikat/kalos/blob/e831ac3b20a506571ec739df50d0d64661f133c7/docs/arithmetic-contract-probe-2026-11-29.md).
This is a probe corpus, not a replay golden: no production entry point
consumes it. Its role is to freeze (a) the live JVM-ratio floor
re-establishment on the certified tip `27db83f` with per-round load brackets,
(b) the interleaved A/B ceilings of the six variant levers against that floor,
(c) the full-state correctness gate between every variant library and head,
(d) the attribution census (exact `LAPACKE_*_work` call census, θ-leg input
hashes, allocation census, instrumented sections, SIGPROF self-sampling), and
(e) the live JVM re-anchor that holds after the 2026-11-29 host path move.
Inputs are the frozen item-29 diffuse-steady-state-probe corpus
(`../diffuse-steady-state-probe/`, 15 cases, cwd = corpus for every run); no
new series were minted.

Provenance

- kalos build: a clean clone at `27db83f` (= `origin/main` at probe time) in
  the probe scratch (`tmp_opencode/m26-perfclone`); Release, GCC 13,
  `-ffp-contract=off`, `-DKALOS_REVISION=27db83f[-variant]`, single thread
  (`OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=KALOS_NUM_THREADS=1`). Provider:
  pinned OpenBLAS 0.3.34, `libopenblas.so` SHA-256
  `84de4eab95a0f3e056b6efee2e7fd7c3731a9bec2f4552401f2b1fdf90420ae3`
  (matches the Leg-B qualification pin). Intel Xeon Gold 6342 (Ice Lake,
  8 visible cores), `perf_event_paranoid = 4`.
- Load discipline: `drivers/m26-timing.sh` waits for a calm window (1-min
  load < 5.5; this run entered at 5.07), every timed round in
  `tables/lane-*.txt` is bracketed by `/proc/loadavg`, and
  `drivers/m26-ab.py` discards rounds closing at 1-min load ≥ 6.0. Every
  lane round closed at attempt 1, load ≤ 5.1; zero reload discards across
  all lanes, and the pre-window smoke at load ~12 (dossier §"Floor") is
  confirmed host contamination, not a tip regression.
- Variants: six libraries generated from the certified clone by
  `drivers/m26-prep_variants.py` (exact `sub()` anchors, hard-fail on anchor
  drift). The variant trees and build directories are NOT frozen — the
  source of truth is `patches/<variant>.patch`, minted head-to-tree against
  `27db83f` and verified to reproduce every variant tree byte-for-byte with
  `patch -p1`; the preparation script regenerates the same result.
- Drivers link against each variant's `libkalos.a` with the item-30 recipe
  (`-O2 -DNDEBUG -ffp-contract=off -fopenmp`, `-no-pie -g` where
  symbolization is needed; `drivers/m26-build_drivers.sh`, library recipe
  `drivers/m26-build_variants.sh`). Driver binaries are not frozen.
- JVM anchor: Temurin/OpenJDK 21.0.11, `-XX:ActiveProcessorCount=1`,
  `nice -n 10`, driving `Item29FilterProbe` compiled from the frozen item-29
  corpus `drivers/` directory. **Jar SHA verification**: the probe loads the
  `tmp_opencode/jarcache` jars directly via `java -cp` (no rJava/rjd3 package
  loading) and both digests were checked against the item-29 pins before the
  lane — core `1880e23dc1665be2822c30c4da11ea0f2482a8da5c3e9c80b372ff6b8375dd71`,
  api `fed5fe554c1e64e371d40a1a55d449323cc2630a0d5ea33a3a34e47f7926c2c8`.
- **Host-path footnote (2026-11-29)**: the JVM stack path briefed for earlier
  lanes, `/data/home/R/x86_64-pc-linux-gnu-library/4.5`, no longer exists;
  the R user library moved to
  `/data/home/kowa/R/x86_64-pc-linux-gnu-library/4.5`. Because this probe's
  JVM anchors drive the SHA-verified jarcache jars directly, the move is
  anchor-validity-neutral, and `tables/jvm-live/` confirms it: all six
  live-anchored shapes are byte-identical to the frozen item-29 captures on
  every deterministic probe line (CASE/MACHINE/STRACE/CROW*/LL/FULLCOMPUTER;
  TIMING excluded) with `pass1 == pass2`.

Drivers (the probe tooling; paths inside reference the original scratch
layout `tmp_opencode/m26-perf/`)

- `m26-prep_variants.py`, `m26-build_variants.sh`, `m26-build_drivers.sh` —
  variant-tree preparation (assert-guarded), library builds, driver links.
- `m26-correctness.sh`, `p31-dump.cpp`, `p31-diff.py` — the full-state
  named-quantity gate (all 15 corpus cases at `%.17g`, gains and route line
  included; decision lines byte-for-byte, value lines banded).
- `m26-timing.sh`, `m26-ab.py`, `p31-cost_probe.cpp`, `p31-floor.py` — the
  load-gated timing window, the bracketed interleaved A/B lane driver, the
  eval/init/reg/nsweep/evalpair phase probe, and the floor/ratio table.
- `m26-census.sh`, `p31-lapack_census.cpp`, `p31-alloc_census.cpp`,
  `p31-count.cpp`, `p31-hash.py`, `p31-legs.py`, `vinst_section.py` — the
  attribution census: LD_PRELOAD interposers over the exact `LAPACKE_*_work`
  entry points and `operator new`, the minimal exact-call ground-truth
  driver, per-call input hashing, θ-leg subset analysis, and the section
  table for the instrumented build.
- `p31-inst_probe.cpp` — the section-scope probe driver (vinst library).
- `p31-sampler.cpp`, `m15-item30-symbolize.py` — SIGPROF self-sampling
  (perf is blocked at paranoid = 4) and the `-no-pie` symbol map
  (`nm -C --defined-only`), the item-30 recipe.
- `m26-jvm.sh` — the live JVM re-anchor lane.
- `cases-qr.csv`, `case-x.csv` — case subsets of the corpus `cases.csv`
  (the nine QR-dominated A/B shapes; the single representative shape).

Patches — `patches/vfast.patch`, `patches/vdbl.patch`, `patches/vkahan.patch`,
`patches/vnb1.patch`, `patches/vbuf.patch`, `patches/vinst.patch`: the six
variant classes exactly as timed (contract-violation falsification; double-
width accumulation; Kahan compensation; `P31_LWORK` policy switch; persistent
buffers / pointer-local accumulation — the adopted class; CLOCK_MONOTONIC
section scopes).

Tables

- `lane-floor-eval.txt`, `lane-floor-init.txt`, `lane-floor-reg.txt`,
  `lane-ab-variants.txt` — raw A/B lanes: per-rep `REP` lines with
  per-round `/proc/loadavg` brackets (`ROUND … attempt` headers). The
  variant A/B lane is the dossier's lever-ceiling source; head reproduces
  the floor lane to 0.1% (3.303 vs 3.300).
- `floor-eval-table.txt`, `floor-init-table.txt`, `floor-reg-table.txt`,
  `floor-ratios.txt`, `init-ratios.txt`, `ab-variants-table.txt` — the
  median-of-round-medians tables `m26-ab.py`/`p31-floor.py` derived from
  those lanes (the dossier's floor and ceiling numbers).
- `coretype.txt` — `OPENBLAS_CORETYPE` sensitivity on real-airline-x
  (five coretypes × 3 rounds, bracketed).
- `correctness.txt` — the byte-identity gate report, regenerated
  deterministically by `drivers/p31-diff.py` over the frozen `dumps/`
  (the comparator section of `m26-correctness.sh`): seven bit-identical
  lanes 15/15, `vkahan` 3/15 byte-identical, `vdbl`/`vkahan` drift banded
  per case with every decision line equal. `dumps/` — the nine full
  `p31-dump` outputs (head, six variants, three `P31_LWORK` policies) that
  the dossier's correctness table compares.
- `census/` — `lapack-census-stderr.txt` (exact-call census: per-symbol and
  per-dimension call counts and input-repeat counts over 15 cases × 60
  evaluations) and `hash-census-eval60.txt` (its per-call hash digest
  summary); `lapack-log-evalpair-x.txt`, `evalpair-x.census.txt`,
  `hash-census-evalpair-x.txt` (the θ vs θ+Δ legs on real-airline-x: the
  θ-invariant 13×*/dgelsy cluster and the zero-overlap QR machine);
  `alloc-eval60.txt` + `alloc-census-stderr.txt` (1,458,166 `operator new`
  / 841 MB over 900 evaluations); `inst-real-airline-x.txt` (raw section
  scopes, 99 evaluations) and `sample-real-airline-x.raw.txt` /
  `.symbols.txt` (489 SIGPROF samples over 150 evaluations); per-phase
  `brackets.txt`; `evalpair-census-stderr.txt` — the abort of the first
  corpus-wide evalpair attempt (one shape throws outside the evalpair
  envelope), which is why the leg evidence is the frozen evalpair-x lane.
- `jvm-live/` — the two-pass re-anchor captures for the six shapes, the
  lane log and the per-pass `/proc/loadavg` brackets.

Not frozen (regenerable from the frozen tooling): the six variant build
directories and their object files (see `patches/`), all driver binaries,
the 14 MB raw per-call log `lapack-log-eval60.txt` behind the eval census
(re-run `drivers/m26-census.sh` against a rebuilt head; its load-bearing
summaries are frozen above), the aborted corpus-wide evalpair partial log,
and zero-byte stderr/stdout files (empty runs).
