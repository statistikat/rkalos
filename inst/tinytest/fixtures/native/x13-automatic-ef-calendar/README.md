# x13-automatic-ef-calendar — M13-P5 y_ef over the landed automatic calendar (21-I stage-3 prerequisite)

Frozen double-captured battery pairing the JVM-published `y_forecast`
standard errors (`y_ef`, M13-P5 semantics) against the native
`kalos::x13_automatic_forecast_errors` route over the 21-I landed automatic
calendar (trading days / LoP column / easter), for every battery shape whose
JVM landing matches the native landing. Before this slice the entry REFUSED
these shapes (`invalid X-13 automatic regression surface` — the rebuild
omitted the landed calendar columns; the invariant rkalos disclosed in its
IMPLEMENTATION_STATUS ledger). Reference definition:
`RegSarimaModel.internalForecasts` (bytecode offsets 118-152: design =
`regressionMatrix(domain.extend(0, h))`, response = `regY()`, model-term
variance `ssq/(eff − npar)`, UNSCALED `getEstimation()
.getCoefficientsCovariance()` on the regression quadratic form; the
preadjustment add never enters the SE path, offsets 201-279; log answers
`LogNormal.stdev(rawf, rawse)`).

## Files

- `ef-calendar-x86_64.txt` — the JVM side: eight battery cells, verbatim
  `YefProbe` stdout (case/timing/fact/var/coefficients/y_ef_{1,7,12}/dmx*/
  cov/ty); doubled capture, run1 == run2 byte-identical modulo the probe's
  own line-2 `timing elapsed_ms` line (stripped when pairing). `y_ef(h)`
  words asserted equal to `r.getData("y_ef(h)")` AND
  `getPreprocessing().forecasts(h).getForecastsStdev()` inside the probe.
- `ef-calendar-native.txt` — the paired native captures (`yef_capture.cpp`
  against the patched library, single thread, doubled byte-identical):
  landing facts, variable list, coefficients, covariance and response
  witnesses (`cov`, `ty`), orders/stats and the y_ef words.
- `reference.json` — toolchain pins and SHA-256 manifest.
- `drivers/` — the probes and runners (JDK 21.0.11, bridge profile
  `-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dexp
  -XX:DisableIntrinsic=_dlog`; native: pinned OpenBLAS, single thread,
  `nice -n 10`).

## Cells and tiers

Twenty-one battery cells ran on each side ({rsa3, td2noe, td7noe, td2noadj,
rsa4, rsa5c, eonotd} × {clean, tdeff, air}); eight qualify (landings equal)
and are pinned here. Tier B table (worst relative, y_ef words h ∈ {1,7,12};
the full 21-cell table lives in the slice ledger):

| cell | ssq | coefficients | y_ef rel | class |
| --- | --- | --- | --- | --- |
| rsa3/air | 0 ulp | bit | 7.90e-15 | standard |
| td2noe/tdeff | 0 ulp | bit | **4.033e-12** | ill-conditioned (below) |
| td2noe/air | 0 ulp | bit | 5.411e-15 | standard |
| td7noe/tdeff | 7.0e-15 (42u) | ulp | 1.154e-13 | standard (d=2 mean) |
| td2noadj/air | 0 ulp | bit | 6.975e-15 | standard |
| rsa4/tdeff | 0 ulp | bit | **4.033e-12** | ill-conditioned (below) |
| rsa5c/air | 4.7e-16 (4u) | ulp | 1.836e-15 | standard |
| eonotd/air | 0 ulp | bit | 3.783e-15 | standard |

Standard class: every y_ef word ≤ 1e-12 (worst achieved 1.154e-13 — the P5
engine floor 1.86e-14 repeats on the air cells at the 5e-15 level).

Ill-conditioned class (measured, attributed, pinned): the (2,2,1)(0,1,1)
tdeff shape carries its seasonal MA at |1 + bq| = 1.2555e-5 inside the unit
circle with d = 2. There the y_ef words pair at 4.033e-12 (identical on
both witnesses of the shape — td2noe/tdeff and its rsa4/tdeff twin, whose
landings are the same model). The witness lines in these two blocks PROVE
every input to the SE computation bit-equal: `ty` (response, 156/156 words)
bit-identical, extended `dmxrow` calendar columns bit-identical (pair_dmx.py
BIT-IDENTICAL), `coefficients` bit, `ssq` bit, `cov` BIT (the td2noe/tdeff
covariance is scalar), ARMA decimal round-trip swap moves NOTHING
(`drivers/yef_swap.cpp`), and the JVM y_ef words are invariant under every
probe ordering (pure `getData`, +assertion, +dmx, +cov/ty witnesses before
or after: identical — scratch variants v1-v4). With bit-identical inputs on
both engines the residual is each side's own floating-point rounding in the
SE (limits) recursion, amplified by the shape's conditioning: the recursion
inverts |1 + bq| = 1.26e-5, so engine-internal ulp noise amplifies by
~1/|1 + bq| ~ 8e4 ulp ~ 1.8e-11 — an upper band that comfortably contains
the achieved 4.033e-12, while standard shapes (no near-unit root) sit at the
engine floor (worst 1.154e-13). Budget 5e-12 (achieved 4.033e-12,
deterministic across doubled captures and lanes).

## Disqualified shapes (context, not pinned)

Landing-level JVM/native divergences make a y_ef pairing invalid there:
rsa4/air (native lands 4 variables, an extra AO (1954-02); JVM 3), rsa5c/tdeff
(the JVM carries the mean — `mean true`, const landed — the native does not),
td7noe/air (borderline-AO class, the stage-1 recorded pair: JVM lands 0
variables, native 1); rsa3-tdeff and the td2noadj-tdeff/rsa3-*/clean-family
model gaps carry the stage-1/2 recorded decision boundaries (ssq rel 4.7e-1 /
9.8e-2 class). None of these is a y_ef-surface claim in either direction.

## Reproduction

JVM: `bash drivers/run_yef_jvm.sh` from a scratch root holding `classes/`
(javac of `drivers/YefProbe.java`, `--release 21`) — writes `jvm/run1|2`.
Native: build `drivers/yef_capture.cpp` against the library (OpenBLAS link
line as in the x13 consumers), `bash drivers/run_yef_native.sh` — writes
`nat/run1|2`. Residual table: `drivers/run_compare_all.sh`
(`drivers/compare_yef.py`); design pairing: `drivers/pair_dmx.py` against
`drivers/yef_dmx_dump.cpp`. Corpora: the frozen
`../calendar-detection/drivers/td1-corpora.txt` (clean/tdeff) + the
embedded kAir array (byte-identical to the Td1Probe/EaProbe kAir).
