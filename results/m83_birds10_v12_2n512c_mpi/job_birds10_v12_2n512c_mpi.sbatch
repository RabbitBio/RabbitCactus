#!/usr/bin/env bash
#SBATCH -J rc_v12_b10_2n
#SBATCH -p amd_9755-m83
#SBATCH -N 2
#SBATCH --ntasks-per-node=2
#SBATCH -c 128
#SBATCH --exclusive
#SBATCH -o /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_2n512c_mpi/slurm_%j.log
#SBATCH -e /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_2n512c_mpi/slurm_%j.log

set -euo pipefail

source /etc/profile.d/modules.sh 2>/dev/null || source /public1/soft/modules/module.sh 2>/dev/null || true
module load gcc/14.2.0 mpi/openmpi/4.1.0-gcc14.2.0

SRC=/publicfs01/fs1-m8/home/m8s001410/workspace/rabbit-cactus
DATA=/publicfs01/fs1-m8/home/m8s001410/workspace/data/birds10
OUT=/publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds10_v12_2n512c_mpi
WORK="$OUT/work_${SLURM_JOB_ID}"
SHARDS="$OUT/shards_${SLURM_JOB_ID}"
LOCALTMP="/dev/shm/rc_v12_b10_2n_${SLURM_JOB_ID}"

GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

cleanup() {
    srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "rm -rf '${LOCALTMP}' /dev/shm/rc_* /dev/shm/rabbit* 2>/dev/null || true" || true
    rm -rf "$WORK" "$SHARDS" "$OUT/birds10.hal" "$OUT/chicken.maf.gz" 2>/dev/null || true
}
trap cleanup EXIT

mkdir -p "$OUT" "$WORK" "$SHARDS"
srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "rm -rf '${LOCALTMP}' && mkdir -p '${LOCALTMP}'"

export RC_CONS_TIMING=1
export RC_MPI_DIST_BAR=1
export RC_MPI_LOCAL_TMP="${LOCALTMP}"
export UCX_IB_FORK_INIT=y
export IBV_FORK_SAFE=1
export RDMAV_FORK_SAFE=1
unset RC_ENABLE_SMT RC_LASTZ_SMT RC_BAR_SMT OMP_PROC_BIND OMP_PLACES || true

echo "=== RabbitCactus v12 Mode 1A 10-Bird 2-Node MPI Smoke Test (amd_9755-m83) ==="
echo "start=$(date -Iseconds) job_id=${SLURM_JOB_ID} nodes=${SLURM_JOB_NODELIST} np=4 (2x2 ranks x 128C = 512C)"

T0=$(date +%s)
/usr/bin/time -v -o "$OUT/01_align_mpi.time.txt" \
  mpirun -np 4 --map-by ppr:2:node:PE=128 --bind-to core \
    -x PATH -x LD_LIBRARY_PATH \
    -x RC_CONS_TIMING -x RC_MPI_DIST_BAR -x RC_MPI_LOCAL_TMP \
    -x UCX_IB_FORK_INIT -x IBV_FORK_SAFE -x RDMAV_FORK_SAFE \
    "$SRC/bin/rabbit-cactus-mpi" \
    "$WORK/js-align" \
    "$DATA/birds10.txt" \
    "$OUT/birds10.hal" \
    --workDir "$WORK" \
    --shardSubtrees "$SHARDS" \
    --maxCores 256 --consCores 128 --validate \
    --logFile "$OUT/01_align_mpi.log"
T1=$(date +%s)
ALIGN_SEC=$((T1 - T0))

/usr/bin/time -v -o "$OUT/02_maf_mpi.time.txt" \
  mpirun -np 4 --map-by ppr:2:node:PE=128 --bind-to core \
    -x PATH -x LD_LIBRARY_PATH \
    -x UCX_IB_FORK_INIT -x IBV_FORK_SAFE -x RDMAV_FORK_SAFE \
    "$SRC/bin/rabbit-cactus-hal2maf-mpi" \
    "$WORK/js-maf" \
    "$SHARDS" \
    "$OUT/chicken.maf.gz" \
    --maxCores 256 --refGenome galGal6 --noAncestors \
    --outType norm --chunkSize 1000000 --batchCount 12 \
    --logFile "$OUT/02_maf_mpi.log"
T2=$(date +%s)
MAF_SEC=$((T2 - T1))
TOTAL_SEC=$((T2 - T0))

HAL_SHA=$(sha256sum "$OUT/birds10.hal" | awk '{print $1}')
MAF_SHA=$(sha256sum "$OUT/chicken.maf.gz" | awk '{print $1}')
HAL_BYTES=$(stat -c %s "$OUT/birds10.hal")
MAF_BYTES=$(stat -c %s "$OUT/chicken.maf.gz")
HAL_EXACT=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)
MAF_EXACT=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)
SHARD_COUNT=$(find "$SHARDS" -maxdepth 1 -name '*.chal' | wc -l)

srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "rm -rf '${LOCALTMP}'"
SHM_LEAKS=$(srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "find /dev/shm -maxdepth 1 -user '$USER' \( -name 'rc_*' -o -name 'rabbit*' \) 2>/dev/null | wc -l" | awk '{s+=$1} END{print s+0}')

cat > "$OUT/summary.txt" <<EOS
label=v12_m83_2n512c_mpi_smoke
version=v12 (f38ffdc)
job_id=${SLURM_JOB_ID}
nodes=${SLURM_JOB_NODELIST}
topology=2N x 2 ranks/node (4 ranks x 128C = 512C Zen 5, OpenMPI 4.1.0 + UCX 100G IB)
align_sec=${ALIGN_SEC}
maf_sec=${MAF_SEC}
total_sec=${TOTAL_SEC}
shard_count=${SHARD_COUNT}
hal_bytes=${HAL_BYTES}
maf_bytes=${MAF_BYTES}
hal_sha256=${HAL_SHA} exact=${HAL_EXACT}
maf_sha256=${MAF_SHA} exact=${MAF_EXACT}
shm_leaks=${SHM_LEAKS}
finished=$(date -Iseconds)
EOS

cat "$OUT/summary.txt"
