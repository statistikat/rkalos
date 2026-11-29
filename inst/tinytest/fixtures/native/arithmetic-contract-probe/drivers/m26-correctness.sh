#!/usr/bin/env bash
# m26 probe: correctness gates. Every variant library dumps all 15 corpus
# cases through p31-dump and is compared against the head dump (byte-identity
# class = zero diff lines; drift class = banded report from p31-diff.py).
set -uo pipefail
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
corpus=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone/validation/evidence/native/diffuse-steady-state-probe
export LD_LIBRARY_PATH=/data/home/kowa/seasonaladjustment/tmp_opencode/openblas/lib
cd "$corpus"
out=$root/tables/dumps
mkdir -p "$out"
run() { # tag binary env
  local tag=$1 bin=$2 envs=$3
  env $envs nice -n 10 "$bin" cases.csv > "$out/$tag.txt" 2>"$out/$tag.err" \
    && echo "DUMP-OK $tag" || echo "DUMP-FAIL $tag"
}
run head "$root/bin-head/p31-dump" ""
for v in vfast vdbl vkahan vbuf vinst; do
  run "$v" "$root/bin-$v/p31-dump" ""
done
run vnb1-head "$root/bin-vnb1/p31-dump" "P31_LWORK=head"
run vnb1-min "$root/bin-vnb1/p31-dump" "P31_LWORK=min"
run vnb1-big "$root/bin-vnb1/p31-dump" "P31_LWORK=big"
echo
echo "== vnb1 env-switch neutrality (head policy must equal pristine head)"
python3 "$root/p31-diff.py" "$out/head.txt" "$out/vnb1-head.txt"
for v in vbuf vinst vfast vdbl vkahan vnb1-min vnb1-big; do
  echo
  echo "== $v vs head"
  python3 "$root/p31-diff.py" "$out/head.txt" "$out/$v.txt" || true
done
echo CORRECTNESS-DONE
