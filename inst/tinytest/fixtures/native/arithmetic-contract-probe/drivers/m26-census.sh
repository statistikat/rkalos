#!/usr/bin/env bash
# m26 probe: attribution census lanes on real-airline-x (the named
# representative QR-dominated shape) at build-head.
set -uo pipefail
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
corpus=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone/validation/evidence/native/diffuse-steady-state-probe
out=$root/tables/census
mkdir -p "$out"
cd "$corpus"
echo "load_before=$(cat /proc/loadavg)" | tee "$out/brackets.txt"

# LAPACK call census + input-hash census: 60 evaluations under the interposer.
env LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    LD_PRELOAD="$root/preload/p31-lapack_census.so" \
    P31_LAPACK_LOG="$out/lapack-log-eval60.txt" \
    nice -n 10 "$root/bin-head/p31-cost_probe" cases.csv eval 60 \
    > "$out/lapack-eval60.txt" 2> "$out/lapack-census-stderr.txt"
echo "lapack-census done load=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"

# QR-input cacheability: theta vs theta+delta legs in one process.
env LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    LD_PRELOAD="$root/preload/p31-lapack_census.so" \
    P31_LAPACK_LOG="$out/lapack-log-evalpair.txt" \
    nice -n 10 "$root/bin-head/p31-cost_probe" cases.csv evalpair 1 \
    > "$out/evalpair.txt" 2> "$out/evalpair-census-stderr.txt"
echo "evalpair done load=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"

# Allocation census: 60 evaluations.
env LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    LD_PRELOAD="$root/preload/p31-alloc_census.so" \
    nice -n 10 "$root/bin-head/p31-cost_probe" cases.csv eval 60 \
    > "$out/alloc-eval60.txt" 2> "$out/alloc-census-stderr.txt"
echo "alloc-census done load=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"

# SIGPROF self-sampling over 150 evaluations.
env LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    nice -n 10 "$root/bin-head/p31-sampler" cases.csv real-airline-x 150 \
    > "$out/sample-real-airline-x.raw.txt" 2> "$out/sample-stderr.txt"
python3 "$root/m15-item30-symbolize.py" "$root/bin-head/sampler.symbols.txt" \
    "$out/sample-real-airline-x.raw.txt" > "$out/sample-real-airline-x.symbols.txt"
echo "sampler done load=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"

# Section decomposition against the instrumented build (values byte-checked
# separately in the correctness lane).
env LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    nice -n 10 "$root/bin-vinst/p31-inst_probe" cases.csv real-airline-x 99 \
    > "$out/inst-real-airline-x.txt" 2>&1
echo "inst done load=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"

python3 "$root/p31-hash.py" "$out/lapack-log-eval60.txt" > "$out/hash-census-eval60.txt"
python3 "$root/p31-hash.py" "$out/lapack-log-evalpair.txt" > "$out/hash-census-evalpair.txt"
echo CENSUS-DONE
