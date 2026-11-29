#!/usr/bin/env bash
# m23-yef repair pass: re-run JVM cells captured with an out-of-date driver
# build (detected by a missing trailing `cov` witness line) with the current
# classes/, in BOTH run dirs, then re-report double byte-identity.
set -u
cd /data/home/kowa/seasonaladjustment/tmp_opencode/m23-yef
TPLS="rsa3 td2noe td7noe td2noadj rsa4 rsa5c eonotd"
KINDS="clean tdeff air"
n=0
for run in jvm/run1 jvm/run2; do
  for tpl in $TPLS; do for kind in $KINDS; do
    f="$run/$tpl-$kind"
    [ -s "$f.out" ] && grep -q '^cov ' "$f.out" && continue
    /usr/bin/time -f "timing %e s" -o "$f.time" \
      nice -n 10 /usr/lib/jvm/java-21-openjdk-amd64/bin/java -XX:+UnlockDiagnosticVMOptions \
      -XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog \
      -cp "classes:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/*" \
      YefProbe "$tpl" "$kind" > "$f.out" 2> "$f.err"
    echo "repaired $f"; n=$((n+1))
  done; done
done
jbad=0
for tpl in $TPLS; do for kind in $KINDS; do
  cmp -s "jvm/run1/$tpl-$kind.out" "jvm/run2/$tpl-$kind.out" || { echo "JVM-DIFF $tpl/$kind"; jbad=$((jbad+1)); }
done; done
echo "repaired=$n jvm double byte-identical: $((21-jbad))/21"
echo REPAIR_DONE
