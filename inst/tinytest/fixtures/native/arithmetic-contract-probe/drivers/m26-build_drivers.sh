#!/usr/bin/env bash
# m26 probe: link the probe drivers against each variant library (item-30
# driver build recipe: -O2 -DNDEBUG -ffp-contract=off -fopenmp, -no-pie -g
# where symbolization is needed).
set -uo pipefail
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
kalos=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone
blas=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib/libopenblas.so
obinc=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/include
for v in head vfast vdbl vkahan vnb1 vbuf vinst; do
  build="$root/build-$v"
  mkdir -p "$root/bin-$v"
  [ -f "$build/libkalos.a" ] || { echo "SKIP $v (no lib)"; continue; }
  env nice -n 10 /usr/bin/c++ -std=c++17 -O2 -DNDEBUG -ffp-contract=off -fopenmp -no-pie -g \
    -I "$kalos/include" -I "$build/generated" -isystem "$obinc" \
    "$root/p31-cost_probe.cpp" -o "$root/bin-$v/p31-cost_probe" \
    "$build/libkalos.a" "$blas" /usr/lib/gcc/x86_64-linux-gnu/13/libgomp.so -lpthread \
    > "$root/bin-$v/cost_probe.build.log" 2>&1 || { echo "FAIL cost_probe $v"; tail -5 "$root/bin-$v/cost_probe.build.log"; continue; }
  env nice -n 10 /usr/bin/c++ -std=c++17 -O2 -DNDEBUG -ffp-contract=off -fopenmp \
    -I "$kalos/include" -I "$build/generated" -isystem "$obinc" \
    "$root/p31-dump.cpp" -o "$root/bin-$v/p31-dump" \
    "$build/libkalos.a" "$blas" /usr/lib/gcc/x86_64-linux-gnu/13/libgomp.so -lpthread \
    > "$root/bin-$v/dump.build.log" 2>&1 || { echo "FAIL dump $v"; tail -5 "$root/bin-$v/dump.build.log"; continue; }
  echo "DRIVERS-OK $v"
done
# inst probe only against vinst
env nice -n 10 /usr/bin/c++ -std=c++17 -O2 -DNDEBUG -ffp-contract=off -fopenmp \
  -I "$kalos/include" -I "$root/build-vinst/generated" -isystem "$obinc" \
  "$root/p31-inst_probe.cpp" -o "$root/bin-vinst/p31-inst_probe" \
  "$root/build-vinst/libkalos.a" "$blas" /usr/lib/gcc/x86_64-linux-gnu/13/libgomp.so -lpthread \
  > "$root/bin-vinst/inst_probe.build.log" 2>&1 && echo "DRIVERS-OK inst_probe" || { echo "FAIL inst_probe"; tail -20 "$root/bin-vinst/inst_probe.build.log"; }
# sampler against head
env nice -n 10 /usr/bin/c++ -std=c++17 -O2 -DNDEBUG -ffp-contract=off -fopenmp -no-pie -g \
  -I "$kalos/include" -I "$root/build-head/generated" -isystem "$obinc" \
  "$root/p31-sampler.cpp" -o "$root/bin-head/p31-sampler" \
  "$root/build-head/libkalos.a" "$blas" /usr/lib/gcc/x86_64-linux-gnu/13/libgomp.so -lpthread \
  > "$root/bin-head/sampler.build.log" 2>&1 && echo "DRIVERS-OK sampler" || { echo "FAIL sampler"; tail -20 "$root/bin-head/sampler.build.log"; }
nm -C --defined-only "$root/bin-head/p31-sampler" > "$root/bin-head/sampler.symbols.txt"
echo DRIVERS-DONE
