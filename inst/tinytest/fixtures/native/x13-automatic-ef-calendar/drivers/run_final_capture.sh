#!/usr/bin/env bash
# m23-yef final panel capture: JVM run1+run2 (classes from drivers/YefProbe.java,
# witness sections AFTER the published rows) and native run1+run2
# (out/yef_capture with cov/ty), single-thread both sides, niced. Writes
# jvm/run1|2 and nat/run1|2 with .out + .time per cell, then reports
# byte-identity of the doubles.
set -u
cd /data/home/kowa/seasonaladjustment/tmp_opencode/m23-yef
CORP=/data/home/kowa/seasonaladjustment/kalos/validation/evidence/native/calendar-detection/drivers/td1-corpora.txt
TPLS="rsa3 td2noe td7noe td2noadj rsa4 rsa5c eonotd"
KINDS="clean tdeff air"
mkdir -p jvm/run1 jvm/run2 nat/run1 nat/run2
date '+capture-start %s'

run_jvm () { # $1 = run dir
  for tpl in $TPLS; do for kind in $KINDS; do
    f="$1/$tpl-$kind"
    [ -s "$f.out" ] && grep -q '^y_ef_12' "$f.out" && continue
    /usr/bin/time -f "timing %e s" -o "$f.time" \
      nice -n 10 /usr/lib/jvm/java-21-openjdk-amd64/bin/java -XX:+UnlockDiagnosticVMOptions \
      -XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog \
      -cp "classes:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/*" \
      YefProbe "$tpl" "$kind" > "$f.out" 2> "$f.err"
    grep -q '^y_ef_12' "$f.out" || echo "JVM-MISS $tpl/$kind"
  done; done
}

run_nat () { # $1 = run dir
  for tpl in $TPLS; do for kind in $KINDS; do
    f="$1/$tpl-$kind"
    [ -s "$f.out" ] && grep -q '^y_ef_12' "$f.out" && continue
    /usr/bin/time -f "timing %e s" -o "$f.time" \
      env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 KALOS_NUM_THREADS=1 \
      LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
      nice -n 10 ./out/yef_capture "$tpl" "$kind" "$CORP" > "$f.out" 2> "$f.err"
    grep -q '^y_ef_12' "$f.out" || echo "NAT-MISS $tpl/$kind"
  done; done
}

run_jvm jvm/run1
run_nat nat/run1
run_jvm jvm/run2
run_nat nat/run2

# Byte-identity of the doubles (stderr-only differences tolerated).
jbad=0; nbad=0
for tpl in $TPLS; do for kind in $KINDS; do
  cmp -s "jvm/run1/$tpl-$kind.out" "jvm/run2/$tpl-$kind.out" || { echo "JVM-DIFF $tpl/$kind"; jbad=$((jbad+1)); }
  cmp -s "nat/run1/$tpl-$kind.out" "nat/run2/$tpl-$kind.out" || { echo "NAT-DIFF $tpl/$kind"; nbad=$((nbad+1)); }
done; done
echo "jvm double byte-identical: $((21-jbad))/21"
echo "native double byte-identical: $((21-nbad))/21"
date '+capture-end %s'
echo FINAL_CAPTURE_DONE
