#!/usr/bin/env bash
# m26 probe: configure+build all variant libkalos.a trees against the pinned
# provider, sequentially at nice -n 10 / -j4 (sibling lanes share this host).
set -uo pipefail
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
export LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib
for v in vfast vdbl vkahan vnb1 vbuf vinst; do
  echo "== $v configure $(cat /proc/loadavg)"
  env nice -n 10 cmake -S "$root/src-variants/$v" -B "$root/build-$v" -G "Unix Makefiles" \
    -DCMAKE_BUILD_TYPE=Release -DKALOS_REVISION=27db83f-$v \
    -DOpenBLAS_ROOT=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas \
    > "$root/build-$v.cmake.log" 2>&1 || { echo "CMAKE-FAIL $v"; continue; }
  env nice -n 10 cmake --build "$root/build-$v" --target kalos -j4 > "$root/build-$v.build.log" 2>&1 \
    && echo "BUILD-OK $v $(cat /proc/loadavg)" || echo "BUILD-FAIL $v (see build-$v.build.log)"
done
echo VARIANTS-DONE
