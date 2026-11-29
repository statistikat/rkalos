#!/usr/bin/env bash
# m26 probe: live JVM anchor on the named QR-dominated shapes (pinned rjd3
# jars, Temurin 21, -XX:ActiveProcessorCount=1, nice -n 10). Two independent
# passes per case (determinism check); TIMING lines retained (this lane's
# purpose is timing); loadavg brackets recorded per pass.
set -eu
root=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf
corpus=/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone/validation/evidence/native/diffuse-steady-state-probe
out=$root/tables/jvm-live
mkdir -p "$out"
J=/usr/lib/jvm/java-21-openjdk-amd64/bin/java
CP=$corpus/drivers:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/jdplus-toolkit-base-core-3.9.0.jar:/data/home/kowa/seasonaladjustment/tmp_opencode/jarcache/jdplus-toolkit-base-api-3.9.0.jar
# jar identities verified against the item-29 pinned digests:
#   core 1880e23dc1665be2822c30c4da11ea0f2482a8da5c3e9c80b372ff6b8375dd71
#   api  fed5fe554c1e64e371d40a1a55d449323cc2630a0d5ea33a3a34e47f7926c2c8
S=$corpus/series
X=$corpus/x
cd "$corpus/drivers"
mkdir -p "$out/classes"
env nice -n 10 /usr/lib/jvm/java-21-openjdk-amd64/bin/javac -cp "$CP" -d "$out/classes" Item29FilterProbe.java
CP="$out/classes:$CP"
run() { # name y x orders coefs evals
  echo "BEGIN $1 pass=$PASS load_before=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"
  env nice -n 10 "$J" -cp "$CP" -XX:ActiveProcessorCount=1 Item29FilterProbe \
      "$1" "$2" "$3" "$4" "$5" "$6" > "$out/$1.$PASS.txt" 2>&1 || true
  echo "END   $1 pass=$PASS load_after=$(cat /proc/loadavg)" | tee -a "$out/brackets.txt"
}
for PASS in pass1 pass2; do
  run jvm-airline-x       "$S/real-airline-y.csv" "$X/real-x.csv"   0,1,1,0,1,1,12 ";-0.45;;-0.55"        6
  run jvm-airline-noreg   "$S/real-airline-y.csv" NULL              0,1,1,0,1,1,12 ";-0.45;;-0.55"        6
  run jvm-stat-sarma11    "$S/syn-stat-sarma.csv" NULL              1,0,1,1,0,1,12 "-0.5;-0.3;-0.25;-0.2" 6
  run jvm-nearur          "$S/real-airline-y.csv" NULL              1,1,1,0,1,1,12 "-0.995;-0.4;;-0.55"   6
  run jvm-airline4        "$S/syn-airline4.csv" NULL                0,1,1,0,1,1,4  ";-0.35;;-0.6"         6
  run jvm-mixed4          "$S/syn-mixed4.csv" NULL                  0,1,0,1,1,1,4  ";;-0.3;-0.5"          6
done
echo JVM-LIVE-DONE
