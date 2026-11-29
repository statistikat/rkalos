#!/usr/bin/env bash
# m26 probe: the timing window. Sequential lanes, every timed run bracketed by
# /proc/loadavg (m26-ab.py discards rounds closing at load >= 6.0). Waits for
# a calm host first (1-min load < 5.5, max ~35 min), then runs all lanes.
set -uo pipefail
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
corpus=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone/validation/evidence/native/diffuse-steady-state-probe
out=$root/tables
export LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib

# ---- wait for a calm window ----------------------------------------------
for i in $(seq 1 35); do
  L=$(cut -d' ' -f1 /proc/loadavg)
  awk -v l="$L" 'BEGIN { exit !(l < 5.5) }' && break
  echo "WAIT calm: load=$L ($i/35)"; sleep 60
done
echo "START timing window load=$(cat /proc/loadavg)"

# ---- lane 1: floor (all 15 cases, eval) -----------------------------------
echo "LANE floor $(cat /proc/loadavg)"
env nice -n 10 python3 "$root/m26-ab.py" --lane "$out/lane-floor-eval.txt" \
  --phase eval --reps 9 --rounds 3 \
  --spec head:"$root/bin-head/p31-cost_probe" \
  "$corpus/cases.csv" > "$out/floor-eval-table.txt" 2>&1

# ---- lane 2: floor (all 15 cases, init phase) -----------------------------
echo "LANE init $(cat /proc/loadavg)"
env nice -n 10 python3 "$root/m26-ab.py" --lane "$out/lane-floor-init.txt" \
  --phase init --reps 9 --rounds 3 \
  --spec head:"$root/bin-head/p31-cost_probe" \
  "$corpus/cases.csv" > "$out/floor-init-table.txt" 2>&1

# ---- lane 3: live JVM anchor ----------------------------------------------
echo "LANE jvm $(cat /proc/loadavg)"
mkdir -p "$out/jvm-live"
env nice -n 10 bash "$root/m26-jvm.sh" > "$out/jvm-live/run.log" 2>&1

# ---- lane 4: variant A/B on QR-dominated shapes ---------------------------
echo "LANE ab-variants $(cat /proc/loadavg)"
env nice -n 10 python3 "$root/m26-ab.py" --lane "$out/lane-ab-variants.txt" \
  --phase eval --reps 9 --rounds 3 \
  --spec head:"$root/bin-head/p31-cost_probe" \
  --spec vfast:"$root/bin-vfast/p31-cost_probe" \
  --spec vdbl:"$root/bin-vdbl/p31-cost_probe" \
  --spec vkahan:"$root/bin-vkahan/p31-cost_probe" \
  --spec vnb1min:"$root/bin-vnb1/p31-cost_probe" --env vnb1min:P31_LWORK=min \
  --spec vnb1big:"$root/bin-vnb1/p31-cost_probe" --env vnb1big:P31_LWORK=big \
  --spec vbuf:"$root/bin-vbuf/p31-cost_probe" \
  "$root/cases-qr.csv" > "$out/ab-variants-table.txt" 2>&1

# ---- lane 5: OPENBLAS_CORETYPE sensitivity (real-airline-x) ---------------
echo "LANE coretype $(cat /proc/loadavg)"
: > "$out/coretype.txt"
for CT in ICELAKE HASWELL SKYLAKEX COOPERLAKE SAPPHIRERAPIDS; do
  for r in 1 2 3; do
    echo "CORE $CT r$r load_before=$(cut -d' ' -f1 /proc/loadavg)" >> "$out/coretype.txt"
    env LD_PRELOAD= OPENBLAS_CORETYPE=$CT nice -n 10 \
      "$root/bin-head/p31-cost_probe" "$corpus/cases.csv" eval 9 \
      >> "$out/coretype.txt" 2>/dev/null
    echo " load_after=$(cut -d' ' -f1 /proc/loadavg)" >> "$out/coretype.txt"
  done
done

# ---- lane 6: vinst section decomposition + census lanes --------------------
echo "LANE census $(cat /proc/loadavg)"
env nice -n 10 bash "$root/m26-census.sh"

# ---- lane 7: regression-whitening consumer (reg) floor --------------------
echo "LANE reg $(cat /proc/loadavg)"
env nice -n 10 python3 "$root/m26-ab.py" --lane "$out/lane-floor-reg.txt" \
  --phase reg --reps 9 --rounds 3 \
  --spec head:"$root/bin-head/p31-cost_probe" \
  "$corpus/cases.csv" > "$out/floor-reg-table.txt" 2>&1

echo "FLOOR-TABLES $(cut -d' ' -f1 /proc/loadavg)"
python3 "$root/p31-floor.py" "$out/lane-floor-eval.txt" "$corpus" "$out/jvm-live" \
  > "$out/floor-ratios.txt" 2>&1
python3 "$root/p31-floor.py" "$out/lane-floor-init.txt" "$corpus" "-" \
  > "$out/init-ratios.txt" 2>&1
echo TIMING-DONE
