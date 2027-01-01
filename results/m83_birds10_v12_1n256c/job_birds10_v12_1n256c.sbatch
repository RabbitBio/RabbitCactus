#!/usr/bin/env bash
#SBATCH -J rc_v12_b10_1n
#SBATCH -p amd_9755-m83
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 256
#SBATCH --exclusive
#SBATCH -o /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_1n256c/slurm_%j.log
#SBATCH -e /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_1n256c/slurm_%j.log

set -euo pipefail

source /etc/profile.d/modules.sh 2>/dev/null || source /public1/soft/modules/module.sh 2>/dev/null || true
module load gcc/14.2.0 mpi/openmpi/4.1.0-gcc14.2.0

SRC=/publicfs01/fs1-m8/home/m8s001410/workspace/rabbit-cactus
DATA=/publicfs01/fs1-m8/home/m8s001410/workspace/data/birds10
OUT=/publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_1n256c
RUN=/dev/shm/rc_v12_b10_${SLURM_JOB_ID}

GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

cleanup() {
    rm -rf "$RUN" /dev/shm/rc_* /dev/shm/rabbit* 2>/dev/null || true
}
trap cleanup EXIT

rm -rf "$RUN"
mkdir -p "$RUN/work" "$RUN/outputs" "$RUN/data"

cp -a "$DATA"/*.fa.gz "$RUN/data/"
sed "s|$DATA|$RUN/data|g" "$DATA/birds10.txt" > "$RUN/data/birds10.txt"

export RC_CONS_TIMING=1
unset RC_ENABLE_SMT RC_LASTZ_SMT RC_BAR_SMT OMP_PROC_BIND OMP_PLACES || true

echo "=== RabbitCactus v12 Mode 1A 10-Bird Single-Node 256C (amd_9755-m83) ==="
echo "start=$(date -Iseconds) job_id=${SLURM_JOB_ID} host=$(hostname) cpus=$(nproc)"
lscpu | grep -E "Model name|Socket|Core|NUMA|CPU\(s\):" | head -n 10
free -h
df -h /dev/shm

T0=$(date +%s)
/usr/bin/time -v -o "$OUT/01_align.time.txt" \
  "$SRC/bin/rabbit-cactus" \
  "$RUN/work/js-align" \
  "$RUN/data/birds10.txt" \
  "$RUN/outputs/birds10.hal" \
  --workDir "$RUN/work" \
  --maxCores 256 --consCores 256 --validate \
  --logFile "$OUT/01_align.log"
T1=$(date +%s)
ALIGN_SEC=$((T1 - T0))

/usr/bin/time -v -o "$OUT/02_maf.time.txt" \
  "$SRC/bin/rabbit-cactus-hal2maf" \
  "$RUN/work/js-maf" \
  "$RUN/outputs/birds10.hal" \
  "$RUN/outputs/chicken.maf.gz" \
  --maxCores 256 --refGenome galGal6 --noAncestors \
  --outType norm --chunkSize 1000000 --batchCount 12 \
  --logFile "$OUT/02_maf.log"
T2=$(date +%s)
MAF_SEC=$((T2 - T1))
TOTAL_SEC=$((T2 - T0))

HAL_SHA=$(sha256sum "$RUN/outputs/birds10.hal" | awk '{print $1}')
MAF_SHA=$(sha256sum "$RUN/outputs/chicken.maf.gz" | awk '{print $1}')
HAL_BYTES=$(stat -c %s "$RUN/outputs/birds10.hal")
MAF_BYTES=$(stat -c %s "$RUN/outputs/chicken.maf.gz")
HAL_EXACT=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)
MAF_EXACT=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)

rm -rf "$RUN"
SHM_LEAKS=$(find /dev/shm -maxdepth 1 -user "$USER" \( -name 'rc_*' -o -name 'rabbit*' \) 2>/dev/null | wc -l)

cat > "$OUT/summary.txt" <<EOS
label=v12_m83_single_256c_nosmt
version=v12 (f38ffdc)
job_id=${SLURM_JOB_ID}
host=$(hostname)
cpu=$(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}')
cores=256 (no-SMT, 2x128C Zen 5)
align_sec=${ALIGN_SEC}
maf_sec=${MAF_SEC}
total_sec=${TOTAL_SEC}
hal_bytes=${HAL_BYTES}
maf_bytes=${MAF_BYTES}
hal_sha256=${HAL_SHA} exact=${HAL_EXACT}
maf_sha256=${MAF_SHA} exact=${MAF_EXACT}
shm_leaks=${SHM_LEAKS}
finished=$(date -Iseconds)
EOS

cat "$OUT/summary.txt"
