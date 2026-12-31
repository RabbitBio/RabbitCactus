#!/bin/bash
#DSUB -n hpc_rt_wf_592c
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Single-node 16-NUMA (592 compute cores + 16 paired HBM dies) Mode 1A 10-Bird whole-genome benchmark
# with full per-NUMA binary & shared-library duplication (noshared_libraries/numa_{0..15}/{bin,lib}).
# Submit interactively via:
#   RUN_LABEL=base_v11_592c dsub -I -s /home/share/nsls_yinzekun/yzk/hpc_rt_numadup/scripts/dsub_wf_1node_592c.sh

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
RUN_LABEL="${RUN_LABEL:-base_v11_592c}"
NP="${NP:-16}"
MAX_CORES="${MAX_CORES:-592}"
CONS_CORES="${CONS_CORES:-37}"
MEM_POLICY="${MEM_POLICY:-preferred}"

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

# Traditional Mode 1A bit-exact settings (AI disabled)
export RLZ_HPC_AI=0
export OMP_WAIT_POLICY="${OMP_WAIT_POLICY:-ACTIVE}"
export KMP_BLOCKTIME="${KMP_BLOCKTIME:-200}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
export OMP_PLACES="${OMP_PLACES:-cores}"
export OMP_SCHEDULE="${OMP_SCHEDULE:-dynamic,2}"
export RC_CONS_TIMING=1
export RC_MPI_SUB_WORKERS="${RC_MPI_SUB_WORKERS:-1}"
export LASTZ_HBM_NODE="${LASTZ_HBM_NODE:-auto}"
export LASTZ_HBM_MODE="${LASTZ_HBM_MODE:-csr}"
export RC_HBM_MODE="${RC_HBM_MODE:-auto}"
export OMPI_MCA_btl_vader_single_copy_mechanism=none
# Disable Huawei Kunpeng hardware SDMA transport in HUCX (hangs on intra-node >=8KB rendezvous on nodes like cn12034/cn12113/cn22288)
export UCX_TLS="${UCX_TLS:-posix,sysv,self}"
# Cap concurrent consolidations per node to 2 (prevents Flat-Mode 565GiB MemTotal = 501GiB DDR + 64GiB HBM HugePages from launching 3 simultaneous consolidations inside 440GB cgroup, and gives more Dist-BAR helpers per ancestor)
export RC_MPI_MAX_CONS_PER_NODE="${RC_MPI_MAX_CONS_PER_NODE:-2}"
# Cap per-rank raw sequence LRU cache to 4 GiB (holds ~3-4 full bird genomes/rank, saves ~48 GiB DDR across 16 ranks)
export RC_MPI_SEQ_CACHE_BYTES="${RC_MPI_SEQ_CACHE_BYTES:-4294967296}"
MAF_NP="${MAF_NP:-4}"
MAF_CORES="${MAF_CORES:-148}"

OUTROOT="${BASE_DIR}/runs/${RUN_LABEL}"
WORK="${OUTROOT}/work"
HAL="${OUTROOT}/outputs/wf10.hal"
MAF="${OUTROOT}/outputs/ref.maf.gz"
SEQFILE="${OUTROOT}/seqfile.txt"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "${OUTROOT}/outputs" "${WORK}"
rm -rf "${WORK:?}/"* "${HAL}" "${MAF}"

JOB_TAG="${CCS_JOB_ID:-$$}"
CONSOLE_LOG="${OUTROOT}/console_${JOB_TAG}.log"
exec > >(tee "${CONSOLE_LOG}") 2>&1

# Keep OpenMPI session dir off node-local /tmp (which can be full on shared HPC nodes)
export TMPDIR="/dev/shm/hpc_rt_tmp_${JOB_TAG}"
mkdir -p "${TMPDIR}"
export OMPI_MCA_orte_tmpdir_base="${TMPDIR}"

# Restore 592 compute-core affinity mask if Donau interactive shell started on the 16 OS cores
COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

snapshot_hbm_hugepages() {
    local total_free=0
    local total_res=0
    local total_memfree_mb=0
    for n in $(seq 16 31); do
        local f t mf
        f="$(awk '/HugePages_Free:/{print $4}' "/sys/devices/system/node/node${n}/meminfo" 2>/dev/null || echo 0)"
        t="$(awk '/HugePages_Total:/{print $4}' "/sys/devices/system/node/node${n}/meminfo" 2>/dev/null || echo 0)"
        mf="$(awk '/MemFree:/{print $4}' "/sys/devices/system/node/node${n}/meminfo" 2>/dev/null || echo 0)"
        total_free=$((total_free + f))
        total_res=$((total_res + t))
        total_memfree_mb=$((total_memfree_mb + mf / 1024))
    done
    echo "${total_free} ${total_res} ${total_memfree_mb}MB"
}

HBM_INIT="$(snapshot_hbm_hugepages)"
HBM_INIT_FREE="$(awk '{print $1}' <<< "${HBM_INIT}")"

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

LOCAL_HOST="$(hostname)"
MPI_HF="${WORK}/mpi.hostfile"
echo "${LOCAL_HOST} slots=${NP}" > "${MPI_HF}"

echo "========================================================================"
echo "[HPC-RT Single-Node 592C Whole-Genome Run | ${RUN_LABEL}]"
echo "Start       : $(date -Is)"
echo "Host        : ${LOCAL_HOST} | JobID=${JOB_TAG}"
echo "Config      : np=${NP}, maxCores=${MAX_CORES}, consCores=${CONS_CORES}, memPolicy=${MEM_POLICY}"
echo "HBM         : LASTZ_HBM_NODE=${LASTZ_HBM_NODE} LASTZ_HBM_MODE=${LASTZ_HBM_MODE} RC_HBM_MODE=${RC_HBM_MODE}"
echo "HBM_INIT    : free/total=${HBM_INIT}"
echo "Extra env   : OMP_WAIT_POLICY=${OMP_WAIT_POLICY} KMP_BLOCKTIME=${KMP_BLOCKTIME} MAF_CORES=${MAF_CORES} UCX_TLS=${UCX_TLS} RC_MPI_SUB_WORKERS=${RC_MPI_SUB_WORKERS} RC_MPI_MAX_CONS_PER_NODE=${RC_MPI_MAX_CONS_PER_NODE} RC_MPI_SEQ_CACHE_BYTES=${RC_MPI_SEQ_CACHE_BYTES} RC_MPI_DIST_BAR=${RC_MPI_DIST_BAR:-auto} RC_CAF_MAX_THREADS=${RC_CAF_MAX_THREADS:-auto}"
df -h /dev/shm "${OUTROOT}" | head -n 4
free -m | head -n 2
CG_MEM_PATH="$(awk -F: '$2=="memory"{print $3}' /proc/self/cgroup 2>/dev/null | head -n1 || true)"
CG_MEM_DIR="/sys/fs/cgroup/memory${CG_MEM_PATH}"
if [ -d "${CG_MEM_DIR}" ]; then
    HL="$(awk '$1=="hierarchical_memory_limit"{print $2}' "${CG_MEM_DIR}/memory.stat" 2>/dev/null || echo 0)"
    CU0="$(cat "${CG_MEM_DIR}/memory.usage_in_bytes" 2>/dev/null || echo 0)"
    echo "Cgroup mem  : dir=${CG_MEM_DIR} hlimit=$(( ${HL:-0} / 1048576 ))MB usage=$(( ${CU0:-0} / 1048576 ))MB"
fi
echo "========================================================================"

MEM_WATCH_PID=""
cleanup_mem_watch() {
    if [ -n "${MEM_WATCH_PID}" ]; then
        kill "${MEM_WATCH_PID}" 2>/dev/null || true
    fi
    rm -rf "${TMPDIR:-/nonexistent_hpc_tmp}" 2>/dev/null || true
}
trap cleanup_mem_watch EXIT
(
    set +e
    while true; do
        TS="$(date +%H:%M:%S)"
        CU=0; CM=0; RS=0; CA=0; SH=0
        if [ -d "${CG_MEM_DIR}" ]; then
            v="$(cat "${CG_MEM_DIR}/memory.usage_in_bytes" 2>/dev/null)"; CU=$(( ${v:-0} / 1048576 ))
            v="$(cat "${CG_MEM_DIR}/memory.max_usage_in_bytes" 2>/dev/null)"; CM=$(( ${v:-0} / 1048576 ))
            v="$(awk '$1=="total_rss"{print $2}' "${CG_MEM_DIR}/memory.stat" 2>/dev/null)"; RS=$(( ${v:-0} / 1048576 ))
            v="$(awk '$1=="total_cache"{print $2}' "${CG_MEM_DIR}/memory.stat" 2>/dev/null)"; CA=$(( ${v:-0} / 1048576 ))
            v="$(awk '$1=="total_shmem"{print $2}' "${CG_MEM_DIR}/memory.stat" 2>/dev/null)"; SH=$(( ${v:-0} / 1048576 ))
        fi
        AVAIL_MB="$(awk '/MemAvailable:/{print int($2/1024)}' /proc/meminfo 2>/dev/null)"
        SHM_MB="$(df -m /dev/shm 2>/dev/null | awk 'NR==2{print $3}')"
        echo "${TS} cg_use=${CU}MB cg_max=${CM}MB rss=${RS}MB cache=${CA}MB shmem=${SH}MB avail=${AVAIL_MB:-0}MB devshm=${SHM_MB:-0}MB" >> "${OUTROOT}/mem_watch_${JOB_TAG}.log"
        sleep 60
    done
) &
MEM_WATCH_PID=$!

EXTRA_X_ARGS=()
for v in RC_MPI_DIST_BAR RC_MPI_DIST_BAR_MAX_HELPERS RC_MPI_MAX_CONS_PER_NODE RC_MPI_CONS_MEM_GIB RC_MPI_SEQ_CACHE_BYTES RC_CAF_MAX_THREADS RC_CHAL_TIMING RC_BAR_STAGE_A_MIN_BP RC_BAR_WAIT_MAX_SEC RC_BAR_WAVE_MAX_FLOWERS RC_BAR_WAVE_MAX_BP; do
    if [ -n "${!v:-}" ]; then
        EXTRA_X_ARGS+=(-x "${v}")
    fi
done

T0=$(date +%s)
mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${NP}" \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI \
    -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
    -x RC_CONS_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
    -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    "${EXTRA_X_ARGS[@]}" \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy "${MEM_POLICY}" hpc_wf_mpi \
    "${WORK}/js-align" "${SEQFILE}" "${HAL}" \
    --workDir "${WORK}" --maxCores "${MAX_CORES}" --consCores "${CONS_CORES}" --validate \
    --logFile "${OUTROOT}/01_align_mpi.log"
T1=$(date +%s)

echo "=== [Stage 1 Align-MPI Done in $((T1 - T0))s | Starting Stage 2 hal2maf-mpi (${MAF_NP} isolated NUMA dies x $((MAF_CORES / MAF_NP))T = ${MAF_CORES}T)] ==="
# Strictly NUMA-isolated Stage 2: 4 MPI ranks on NUMA dies 0,4,8,12 (each strictly 37T local OpenMP,
# own numa_$d replica, zero cross-NUMA thread sharing; ~4x78GiB = 312GiB < 512GiB safe headroom)
MAF_STRIDE=$((16 / MAF_NP))
mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${MAF_NP}" \
    -x PATH -x LD_LIBRARY_PATH -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES \
    -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * '"${MAF_STRIDE}"')); exec "'"${RUN_WRAP}"'" --dup-root "'"${DUP_ROOT}"'" --numa "$d" --mem-policy "'"${MEM_POLICY}"'" hpc_maf_mpi "$@"' _ \
    "${WORK}/js-maf" "${HAL}" "${MAF}" \
    --maxCores "${MAF_CORES}" --refGenome galGal6 --noAncestors --outType norm \
    --chunkSize 1000000 --batchCount 12 \
    --logFile "${OUTROOT}/02_maf_mpi.log"
T2=$(date +%s)

SHM_LEAKS="$(find /dev/shm -maxdepth 1 \( -name 'rc_*' -o -name 'rabbit*' -o -name 'cactus*' \) 2>/dev/null | wc -l)"
rm -rf /dev/shm/rc_* 2>/dev/null || true
rm -rf "${WORK}"

HBM_FINAL="$(snapshot_hbm_hugepages)"
HBM_FINAL_FREE="$(awk '{print $1}' <<< "${HBM_FINAL}")"
HBM_LEAK=$((HBM_INIT_FREE - HBM_FINAL_FREE))

HAL_SHA="$(sha256sum "${HAL}" | awk '{print $1}')"
MAF_SHA="$(sha256sum "${MAF}" | awk '{print $1}')"
HAL_BYTES="$(stat -c "%s" "${HAL}")"
MAF_BYTES="$(stat -c "%s" "${MAF}")"

{
    echo "label=${RUN_LABEL}"
    echo "host=${LOCAL_HOST}"
    echo "job_id=${JOB_TAG}"
    echo "np=${NP}"
    echo "max_cores=${MAX_CORES}"
    echo "cons_cores=${CONS_CORES}"
    echo "mem_policy=${MEM_POLICY}"
    echo "align_sec=$((T1 - T0))"
    echo "maf_sec=$((T2 - T1))"
    echo "total_sec=$((T2 - T0))"
    echo "shm_leaks=${SHM_LEAKS}"
    echo "hbm_init=${HBM_INIT}"
    echo "hbm_final=${HBM_FINAL}"
    echo "hbm_leak_pages=${HBM_LEAK}"
    echo "hal_bytes=${HAL_BYTES}"
    echo "maf_bytes=${MAF_BYTES}"
    echo "hal_sha256=${HAL_SHA} exact=$([ "${HAL_SHA}" = "${GOLD_HAL_SHA}" ] && echo true || echo false)"
    echo "maf_sha256=${MAF_SHA} exact=$([ "${MAF_SHA}" = "${GOLD_MAF_SHA}" ] && echo true || echo false)"
    echo "finished=$(date -Is)"
} | tee "${OUTROOT}/summary.txt"

test "${HAL_SHA}" = "${GOLD_HAL_SHA}"
test "${MAF_SHA}" = "${GOLD_MAF_SHA}"
test "${HBM_LEAK}" -eq 0
echo "=== [ALL DONE — 100% Mode 1A BIT-EXACT, 0 HBM LEAKS] $(date -Is) ==="
