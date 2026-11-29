#!/usr/bin/env bash
# m18-easter stage-2 Easter-battery probe: {rsa4,rsa5c,eonotd,e1rem} x
# {clean,tdeff,air}, bridge domain (the committed capture domain), double
# capture (run1/run2) for the byte-identity protocol modulo the timing line.
set -u
cd /data/home/kowa/seasonaladjustment/tmp_opencode/m18-easter
CP='.:classes:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/*'
JAVA=/usr/lib/jvm/java-21-openjdk-amd64/bin/java
mkdir -p run1 run2
for tpl in rsa4 rsa5c eonotd e1rem; do
  for kind in clean tdeff air; do
    env _JAVA_OPTIONS="-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog" nice -n 10 "$JAVA" -cp "$CP" EaProbe "$tpl" "$kind" > "run1/$tpl-$kind.out" 2> "run1/$tpl-$kind.err"
    env _JAVA_OPTIONS="-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dexp -XX:DisableIntrinsic=_dlog" nice -n 10 "$JAVA" -cp "$CP" EaProbe "$tpl" "$kind" > "run2/$tpl-$kind.out" 2> "run2/$tpl-$kind.err"
  done
done
echo EA_BATTERY_DONE
