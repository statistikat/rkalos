#!/usr/bin/env bash
# m18-easter stage-2 native replays: {rsa3,rsa4,rsa5c,eonotd} x {clean,tdeff,air}
# single-thread, load-bracketed. Doubled for the determinism gate (run2/).
set -u
cd /data/home/kowa/seasonaladjustment/tmp_opencode/m18-easter
CORP=/data/home/kowa/seasonaladjustment/kalos/validation/evidence/native/calendar-detection/drivers/td1-corpora.txt
mkdir -p replay run2
date '+load-before %s %U'
for tpl in rsa3 rsa4 rsa5c eonotd; do
  for kind in clean tdeff air; do
    /usr/bin/time -f "timing %e s" env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 KALOS_NUM_THREADS=1 \
      LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib \
      nice -n 10 ./ea_replay "$tpl" "$kind" "$CORP" > "replay/replay-$tpl-$kind-native.out" 2> "replay/$tpl-$kind.time"
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 KALOS_NUM_THREADS=1 \
      nice -n 10 ./ea_replay "$tpl" "$kind" "$CORP" > "run2/replay-$tpl-$kind-native.out" 2> /dev/null
    echo "$tpl/$kind $(cat replay/$tpl-$kind.time)"
  done
done
date '+load-after %s %U'
echo EA_REPLAY_DONE
