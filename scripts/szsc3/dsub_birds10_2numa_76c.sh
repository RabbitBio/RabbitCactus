#!/bin/bash
#DSUB -n rc_v11_birds10_76c
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=76;mem=196608MB
#DSUB -o /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/birds10_76c_%J.out
#DSUB -e /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/birds10_76c_%J.err

# 10-Bird Mode 1A Whole-Genome Benchmark on szsc3 ARMv9 (2 NUMA dies x 37 compute cores = 74C, 2 MPI ranks)
# Note: each szsc3 NUMA die exposes 37 compute cores (0-36, 38-74, ...); 1 core/NUMA is OS-reserved.
set -euo pipefail

REPO_ROOT="${REPO_ROOT:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
LABEL="${LABEL:-szsc3_v11_armv9_2r74c}"
NP="${NP:-2}"
MAX_CORES="${MAX_CORES:-74}"
CONS_CORES="${CONS_CORES:-74}"
NUMA_BIND="${NUMA_BIND:-0,1}"

source "${REPO_ROOT}/scripts/szsc3/env_bisheng_hmpi.sh"
export RC_CONS_TIMING=1
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export RC_MPI_SUB_WORKERS="${RC_MPI_SUB_WORKERS:-}"
export LASTZ_HBM_NODE="${LASTZ_HBM_NODE:-}"
export LASTZ_HBM_MODE="${LASTZ_HBM_MODE:-}"

OUTROOT="${REPO_ROOT}/results/${LABEL}"
WORK="${OUTROOT}/work"
HAL="${OUTROOT}/outputs/birds10.hal"
MAF="${OUTROOT}/outputs/chicken.maf.gz"
SEQFILE="${OUTROOT}/birds10.txt"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "${OUTROOT}/outputs" "${WORK}"
rm -rf "${WORK:?}/"* "${HAL}" "${MAF}"

cat > "${SEQFILE}" <<EOF
(((galGal6:0.0407994,cotJap2:0.075032):0.00678692,melGal5:0.0460563):0.18512923,(((falChe1:0.0024831,falPer1:0.00259406):0.0798053,aquChr2:0.0482412):0.00624518,((ficAlb2:0.0640719,(geoFor1:0.0551672,taeGut2:0.0446712):0.0146035):0.17526352,melUnd1:0.13278138):0.00317845):0.01933811);
galGal6 ${DATA_DIR}/galGal6.fa.gz
melGal5 ${DATA_DIR}/melGal5.fa.gz
cotJap2 ${DATA_DIR}/cotJap2.fa.gz
aquChr2 ${DATA_DIR}/aquChr2.fa.gz
falChe1 ${DATA_DIR}/falChe1.fa.gz
falPer1 ${DATA_DIR}/falPer1.fa.gz
ficAlb2 ${DATA_DIR}/ficAlb2.fa.gz
taeGut2 ${DATA_DIR}/taeGut2.fa.gz
geoFor1 ${DATA_DIR}/geoFor1.fa.gz
melUnd1 ${DATA_DIR}/melUnd1.fa.gz
EOF

echo "=== [RabbitCactus-MPI v11 ARMv9 | ${LABEL} | np=${NP}, maxCores=${MAX_CORES}] ==="
echo "Start  : $(date -Is)"
echo "Host   : $(hostname)"
echo "Affinity: $(taskset -pc $$)"
df -h /dev/shm "${OUTROOT}" | head -n 4

NUMA_WRAP=()
if [ -n "${NUMA_BIND}" ] && [ "${NUMA_BIND}" != "all" ]; then
    NUMA_WRAP=(numactl "--cpunodebind=${NUMA_BIND}" "--membind=${NUMA_BIND}")
fi

LOCAL_HOST="$(hostname)"
MPI_HF="${WORK}/mpi.hostfile"
echo "${LOCAL_HOST} slots=${NP}" > "${MPI_HF}"
T0=$(date +%s)
/usr/bin/time -v -o "${OUTROOT}/01_align_mpi.time.txt" \
    "${NUMA_WRAP[@]}" \
    "${MPIRUN}" --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${NP}" \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OMP_PLACES -x RC_CONS_TIMING -x RC_MPI_SUB_WORKERS -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE \
    "${REPO_ROOT}/bin/rabbit-cactus-mpi" "${WORK}/js-align" "${SEQFILE}" "${HAL}" \
    --workDir "${WORK}" --maxCores "${MAX_CORES}" --consCores "${CONS_CORES}" --validate \
    --logFile "${OUTROOT}/01_align_mpi.log"
T1=$(date +%s)

echo "=== [Stage 1 Align-MPI Done in $((T1 - T0))s | Starting Stage 2 hal2maf-mpi] ==="
/usr/bin/time -v -o "${OUTROOT}/02_maf_mpi.time.txt" \
    "${NUMA_WRAP[@]}" \
    "${MPIRUN}" --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${NP}" \
    -x PATH -x LD_LIBRARY_PATH -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OMP_PLACES \
    "${REPO_ROOT}/bin/rabbit-cactus-hal2maf-mpi" "${WORK}/js-maf" "${HAL}" "${MAF}" \
    --maxCores "${MAX_CORES}" --refGenome galGal6 --noAncestors --outType norm \
    --chunkSize 1000000 --batchCount 12 \
    --logFile "${OUTROOT}/02_maf_mpi.log"
T2=$(date +%s)

rm -rf "${WORK}"

HAL_SHA=$(sha256sum "${HAL}" | awk '{print $1}')
MAF_SHA=$(sha256sum "${MAF}" | awk '{print $1}')
HAL_BYTES=$(stat -c "%s" "${HAL}")
MAF_BYTES=$(stat -c "%s" "${MAF}")

{
    echo "label=${LABEL}"
    echo "host=$(hostname)"
    echo "np=${NP}"
    echo "max_cores=${MAX_CORES}"
    echo "align_sec=$((T1 - T0))"
    echo "maf_sec=$((T2 - T1))"
    echo "total_sec=$((T2 - T0))"
    echo "hal_bytes=${HAL_BYTES}"
    echo "maf_bytes=${MAF_BYTES}"
    echo "hal_sha256=${HAL_SHA} exact=$([ "${HAL_SHA}" = "${GOLD_HAL_SHA}" ] && echo true || echo false)"
    echo "maf_sha256=${MAF_SHA} exact=$([ "${MAF_SHA}" = "${GOLD_MAF_SHA}" ] && echo true || echo false)"
} | tee "${OUTROOT}/summary.txt"

test "${HAL_SHA}" = "${GOLD_HAL_SHA}"
test "${MAF_SHA}" = "${GOLD_MAF_SHA}"
echo "=== [ALL DONE — 100% Mode 1A BIT-EXACT] $(date -Is) ==="
