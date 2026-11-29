#!/usr/bin/env bash
# m23-yef covariance witness: JVM vs native regression covariance on the two
# d=2 tdeff witnesses (single-thread both sides, niced).
set -u
cd /data/home/kowa/seasonaladjustment/tmp_opencode/m23-yef
CORP=/data/home/kowa/seasonaladjustment/kalos/validation/evidence/native/calendar-detection/drivers/td1-corpora.txt
mkdir -p diag
date '+load-before %s %U'
for cell in "td2noe tdeff" "td7noe tdeff"; do
  set -- $cell
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 KALOS_NUM_THREADS=1 \
    LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
    nice -n 10 ./out/yef_capture_cov "$1" "$2" "$CORP" > "diag/nat-$1-$2.out" 2>diag/nat-$1-$2.err
  nice -n 10 /usr/lib/jvm/java-21-openjdk-amd64/bin/java -XX:+UnlockDiagnosticVMOptions \
    -XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog \
    -cp "classes:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/*" \
    YefProbe "$1" "$2" > "diag/jvm-$1-$2.out" 2>diag/jvm-$1-$2.err
  echo "done $1/$2"
done
date '+load-after %s %U'
echo COV_WITNESS_DONE
