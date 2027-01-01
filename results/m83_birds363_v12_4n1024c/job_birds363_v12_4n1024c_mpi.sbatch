#!/usr/bin/env bash
#SBATCH -J rc_v12_b363_4n
#SBATCH -p amd_9755-m83
#SBATCH -N 4
#SBATCH --ntasks-per-node=2
#SBATCH -c 128
#SBATCH --exclusive
#SBATCH -o /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c/slurm_%j.log
#SBATCH -e /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c/slurm_%j.log

set -euo pipefail

source /etc/profile.d/modules.sh 2>/dev/null || source /public1/soft/modules/module.sh 2>/dev/null || true
module load gcc/14.2.0 mpi/openmpi/4.1.0-gcc14.2.0

SRC=/publicfs01/fs1-m8/home/m8s001410/workspace/rabbit-cactus
DATA=/publicfs01/fs1-m8/home/m8s001410/workspace/data/birds363
OUT=/publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c
WORK="$OUT/work"
SHARDS="$OUT/shards"
LOCALTMP="/dev/shm/rc_v12_b363_${SLURM_JOB_ID}"

cleanup() {
    # ONLY clean node-local /dev/shm; NEVER delete persistent $WORK (resume) or $SHARDS (results)!
    srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "rm -rf '${LOCALTMP}' /dev/shm/rc_* /dev/shm/rabbit* 2>/dev/null || true" || true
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

echo "=== RabbitCactus v12 Mode 1A B10K 363-Bird Production Run (amd_9755-m83) ==="
echo "start=$(date -Iseconds) job_id=${SLURM_JOB_ID} nodes=${SLURM_JOB_NODELIST} np=8 (4x2 ranks x 128C = 1024C)"
echo "work=${WORK} shards=${SHARDS}"

T0=$(date +%s)
/usr/bin/time -v -o "$OUT/01_align_mpi_${SLURM_JOB_ID}.time.txt" \
  mpirun -np 8 --map-by ppr:2:node:PE=128 --bind-to core \
    -x PATH -x LD_LIBRARY_PATH \
    -x RC_CONS_TIMING -x RC_MPI_DIST_BAR -x RC_MPI_LOCAL_TMP \
    -x UCX_IB_FORK_INIT -x IBV_FORK_SAFE -x RDMAV_FORK_SAFE \
    "$SRC/bin/rabbit-cactus-mpi" \
    "$WORK/js-align" \
    "$DATA/birds363.txt" \
    --workDir "$WORK" \
    --shardSubtrees "$SHARDS" \
    --noMonolithicHal \
    --resume \
    --maxCores 256 --consCores 128 --validate \
    --logFile "$OUT/01_align_mpi.log"
T1=$(date +%s)
ALIGN_SEC=$((T1 - T0))

SHARD_COUNT=$(find "$SHARDS" -maxdepth 1 -name '*.chal' | wc -l)
SHARD_SIZE=$(du -sh "$SHARDS" | awk '{print $1}')

srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "rm -rf '${LOCALTMP}'"
SHM_LEAKS=$(srun --overlap -N "${SLURM_JOB_NUM_NODES}" --ntasks-per-node=1 bash -lc "find /dev/shm -maxdepth 1 -user '$USER' \( -name 'rc_*' -o -name 'rabbit*' \) 2>/dev/null | wc -l" | awk '{s+=$1} END{print s+0}')

cat > "$OUT/summary.txt" <<EOS
label=v12_m83_birds363_4n1024c_mpi
version=v12 (f38ffdc)
job_id=${SLURM_JOB_ID}
nodes=${SLURM_JOB_NODELIST}
topology=4N x 2 ranks/node (8 ranks x 128C = 1024C Zen 5, OpenMPI 4.1.0 + UCX 100G IB)
align_sec=${ALIGN_SEC}
shard_count=${SHARD_COUNT}
shard_size=${SHARD_SIZE}
validate=true
shm_leaks=${SHM_LEAKS}
finished=$(date -Iseconds)
EOS

cat "$OUT/summary.txt"
