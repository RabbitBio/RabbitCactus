#!/usr/bin/env bash
set -euo pipefail

source /opt/rh/gcc-toolset-14/enable
SRC="/home/user_home/yzk/workspace/rc_v12_opt"
BIN="$SRC/bin_nocuda"
RUN="/dev/shm/yzk_birds10_run_nocuda"
DATA_SHM="/dev/shm/yzk_birds10_data"
SEQ="$DATA_SHM/birds10.txt"
PERSIST="$SRC/results_single_72c_nocuda"

GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

rm -rf "$RUN/work" "$RUN/outputs"
mkdir -p "$RUN/work" "$RUN/outputs" "$PERSIST"
echo $$ > "$PERSIST/runner.pid"

export RC_CONS_TIMING=1
export CUDA_VISIBLE_DEVICES=""
export PATH="$BIN:$PATH"
unset RC_ENABLE_SMT RC_LASTZ_SMT RC_BAR_SMT OMP_PROC_BIND OMP_PLACES || true

echo "=== [RabbitCactus v12 PURE-CPU (ENABLE_CUDA=0) Mode 1A 10-Bird Single-Node 72C] start $(date -Iseconds) ==="
echo "host=$(hostname) cpus=$(nproc) default_smt=OFF ENABLE_CUDA=0 CUDA_VISIBLE_DEVICES=''"

(
  echo "ts_sec,cpu_pct,rc_total_rss_mib,rc_num_procs,shm_used_mib,gpu_procs" > "$PERSIST/resource_trace.csv"
  prev_tot=0
  prev_idle=0
  while true; do
    read -r _ u n s id io irq sirq st _ < /proc/stat
    tot=$((u + n + s + id + io + irq + sirq + st))
    idle=$((id + io))
    if [ "$prev_tot" -gt 0 ] && [ "$tot" -gt "$prev_tot" ]; then
      dt=$((tot - prev_tot))
      di=$((idle - prev_idle))
      cpu_pct=$(awk -v dt="$dt" -v di="$di" 'BEGIN{printf "%.1f", 100.0*(dt-di)/dt}')
    else
      cpu_pct="0.0"
    fi
    prev_tot=$tot
    prev_idle=$idle
    rss_info=$(ps -u yzk -o rss=,comm= | awk '$2 ~ /^rabbit-/ {s+=$1; c++} END {printf "%.1f,%d", s/1024.0, c+0}')
    shm_mib=$(df -m /dev/shm | awk 'NR==2{print $3}')
    gpu_procs=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null | sed '/^$/d' | wc -l)
    echo "$(date +%s),${cpu_pct},${rss_info},${shm_mib},${gpu_procs}" >> "$PERSIST/resource_trace.csv"
    sleep 5
  done
) &
MON_PID=$!
cleanup() {
  kill "$MON_PID" 2>/dev/null || true
}
trap cleanup EXIT

T0=$(date +%s)
/usr/bin/time -v -o "$PERSIST/01_align.time.txt" \
  "$BIN/rabbit-cactus" \
  "$RUN/work/js-align" \
  "$SEQ" \
  "$RUN/outputs/birds10.hal" \
  --workDir "$RUN/work" \
  --maxCores 72 --consCores 72 --validate \
  --logFile "$PERSIST/01_align.log"
T1=$(date +%s)
ALIGN_SEC=$((T1 - T0))

/usr/bin/time -v -o "$PERSIST/02_maf.time.txt" \
  "$BIN/rabbit-cactus-hal2maf" \
  "$RUN/work/js-maf" \
  "$RUN/outputs/birds10.hal" \
  "$RUN/outputs/chicken.maf.gz" \
  --maxCores 72 --refGenome galGal6 --noAncestors \
  --outType norm --chunkSize 1000000 --batchCount 12 \
  --logFile "$PERSIST/02_maf.log"
T2=$(date +%s)
MAF_SEC=$((T2 - T1))
TOTAL_SEC=$((T2 - T0))

kill "$MON_PID" 2>/dev/null || true
rm -rf "$RUN/work"

HAL_SHA=$(sha256sum "$RUN/outputs/birds10.hal" | awk '{print $1}')
MAF_SHA=$(sha256sum "$RUN/outputs/chicken.maf.gz" | awk '{print $1}')
HAL_BYTES=$(stat -c %s "$RUN/outputs/birds10.hal")
MAF_BYTES=$(stat -c %s "$RUN/outputs/chicken.maf.gz")
HAL_EXACT=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)
MAF_EXACT=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)
SHM_LEAKS=$(find /dev/shm -maxdepth 1 \( -name "rc_*" -o -name "rabbit*" -o -name "cactus*" \) 2>/dev/null | wc -l)
PEAK_RSS_MIB=$(awk -F, 'NR>1 && $3+0 > m {m=$3+0} END {printf "%.1f", m+0}' "$PERSIST/resource_trace.csv")
PEAK_SHM_MIB=$(awk -F, 'NR>1 && $5+0 > m {m=$5+0} END {printf "%d", m+0}' "$PERSIST/resource_trace.csv")
MAX_GPU_PROCS=$(awk -F, 'NR>1 && $6+0 > m {m=$6+0} END {printf "%d", m+0}' "$PERSIST/resource_trace.csv")
AVG_CPU_PCT=$(awk -F, 'NR>2 {s+=$2+0; c++} END {printf "%.1f", (c>0 ? s/c : 0)}' "$PERSIST/resource_trace.csv")

ALIGN_WALL=$(grep "Elapsed (wall clock)" "$PERSIST/01_align.time.txt" | awk '{print $NF}')
MAF_WALL=$(grep "Elapsed (wall clock)" "$PERSIST/02_maf.time.txt" | awk '{print $NF}')

cat > "$PERSIST/summary.txt" << SUMMARY
label=v12_a5000_single_72c_nocuda_nosmt
host=a5000 (2x Xeon Platinum 8373C 72C physical, pure-CPU ENABLE_CUDA=0, no-SMT, GCC 14.2)
align_sec=$ALIGN_SEC
maf_sec=$MAF_SEC
total_sec=$TOTAL_SEC
align_wall=$ALIGN_WALL
maf_wall=$MAF_WALL
avg_cpu_pct=$AVG_CPU_PCT
peak_combined_rss_mib=$PEAK_RSS_MIB
peak_shm_used_mib=$PEAK_SHM_MIB
max_gpu_procs=$MAX_GPU_PROCS
hal_bytes=$HAL_BYTES
maf_bytes=$MAF_BYTES
hal_sha256=$HAL_SHA exact=$HAL_EXACT
maf_sha256=$MAF_SHA exact=$MAF_EXACT
shm_leaks=$SHM_LEAKS
finished=$(date -Iseconds)
SUMMARY

if [ "$HAL_EXACT" = "true" ] && [ "$MAF_EXACT" = "true" ]; then
  rm -rf "$RUN" "$DATA_SHM"
fi

cat "$PERSIST/summary.txt"
echo "=== DONE $(date -Iseconds) ==="
