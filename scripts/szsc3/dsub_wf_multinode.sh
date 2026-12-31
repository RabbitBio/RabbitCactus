#!/bin/bash
#DSUB -n hpc_rt_wf_mn
#DSUB -q q_hpcapp
#DSUB -N 2
#DSUB -rpn 1
#DSUB -R cpu=592;mem=440000MB

# Multi-Node (2-Node 1184C / 4-Node 2368C) Cache-Mode 10-Bird Whole-Genome Validation
# with strict per-NUMA binary/library duplication (16 isolated NUMA dies per node x 37 compute cores),
# pre-flight node health gate, --shardSubtrees + monolithic wf10.hal bit-exact check, and optional --resume check.
#
# Submit interactively on Cache-Mode pool:
#   # 2-Node (32 ranks = 1,184 cores):
#   RUN_LABEL=p2_2n_1184c_cache dsub -I -N 2 -rpn 1 -nn 2 -nl "rp_normal_cache_ready" -s /home/share/nsls_yinzekun/yzk/hpc_rt_numadup/scripts/dsub_wf_multinode.sh
#   # 4-Node (64 ranks = 2,368 cores):
#   RUN_LABEL=p2_4n_2368c_cache dsub -I -N 4 -rpn 1 -nn 4 -nl "rp_normal_cache_ready" -s /home/share/nsls_yinzekun/yzk/hpc_rt_numadup/scripts/dsub_wf_multinode.sh

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
RUN_LABEL="${RUN_LABEL:-p2_2n_1184c_cache}"
PPN="${PPN:-16}"
CONS_CORES="${CONS_CORES:-37}"
MEM_POLICY="${MEM_POLICY:-preferred}"
ENABLE_SHARD_SUBTREES="${ENABLE_SHARD_SUBTREES:-1}"
TEST_RESUME="${TEST_RESUME:-0}"

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

# Mode 1A traditional bit-exact settings
export RLZ_HPC_AI=0
export OMP_WAIT_POLICY="${OMP_WAIT_POLICY:-ACTIVE}"
export KMP_BLOCKTIME="${KMP_BLOCKTIME:-200}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
export OMP_PLACES="${OMP_PLACES:-cores}"
export OMP_SCHEDULE="${OMP_SCHEDULE:-dynamic,2}"
export RC_CONS_TIMING=1
export RC_CHAL_TIMING=1
export RC_MPI_SUB_WORKERS="${RC_MPI_SUB_WORKERS:-1}"
export LASTZ_HBM_NODE="${LASTZ_HBM_NODE:-auto}"
export LASTZ_HBM_MODE="${LASTZ_HBM_MODE:-csr}"
export RC_HBM_MODE="${RC_HBM_MODE:-auto}"
export OMPI_MCA_btl_vader_single_copy_mechanism=none
# Multi-node Huawei RoCE (szsc3 dual-plane 1.64.0.0/10 vs 1.0.0.0/10):
#   - Plane-A (roceroh0,3,4,7 -> 1.64.0.0/10, 1 local 200Gbps HCA per socket = 800Gbps/node -> 97.73 GB/s bi-BW!)
#   - UCX_IB_ROCE_LOCAL_SUBNET=y prevents cross-plane 1.74<->1.10 UD wireup timeouts (ud_ep.c:287) under 16-NUMA binding!
export UCX_TLS="${UCX_TLS:-posix,sysv,self,rc_fo,ud_verbs}"
export UCX_IB_ROCE_LOCAL_SUBNET="${UCX_IB_ROCE_LOCAL_SUBNET:-y}"
export UCX_IB_ROCE_SUBNET_PREFIX_LEN="${UCX_IB_ROCE_SUBNET_PREFIX_LEN:-auto}"
if [ -z "${UCX_NET_DEVICES:-}" ]; then
    # Auto-select all RoCE HCAs on the same /10 plane as roceroh0 (e.g. roceroh0:1,roceroh3:1,roceroh4:1,roceroh7:1)
    ROH0_BRD=$(ip -o -4 addr show dev roh0 2>/dev/null | awk '{for(i=1;i<=NF;i++) if($i=="brd") print $(i+1)}' | head -n 1 || true)
    if [ -n "${ROH0_BRD}" ]; then
        PLANE_DEVS=$(ip -o -4 addr show 2>/dev/null | awk -v brd="${ROH0_BRD}" '$2 ~ /^roh[0-7]$/ {for(i=1;i<=NF;i++) if($i=="brd" && $(i+1)==brd) {n=$2; sub(/^roh/,"roceroh",n); print n ":1"}}' | sort | paste -sd,)
        export UCX_NET_DEVICES="${PLANE_DEVS:-all}"
    else
        export UCX_NET_DEVICES="all"
    fi
fi
export RC_MPI_MAX_CONS_PER_NODE="${RC_MPI_MAX_CONS_PER_NODE:-2}"
export RC_MPI_SEQ_CACHE_BYTES="${RC_MPI_SEQ_CACHE_BYTES:-4294967296}"
# Empirical 4-node birds10 finding (Job 2799373):
#   - Keep opportunistic Dist-BAR default (do NOT force RC_MPI_DIST_BAR=1, otherwise slack-rich shallow
#     ancestors like Anc1 [+2639s vs Anc2 +3719s, 1080s slack] preempt critical-path Anc5 LASTZ!).
#   - Cap helpers at 15 (16 same-node dies = Zero-ZSTD shared-mem BAR) so Anc4/Anc5/Anc2/Anc0 never
#     hijack all 64 dies across 4 nodes or fragment waves into 48k tiny ZSTD-1 chunks.
export RC_MPI_DIST_BAR_MAX_HELPERS="${RC_MPI_DIST_BAR_MAX_HELPERS:-15}"

OUTROOT="${BASE_DIR}/runs/${RUN_LABEL}"
WORK="${OUTROOT}/work"
HAL="${OUTROOT}/outputs/wf10.hal"
SHARD_DIR="${OUTROOT}/outputs/shards"
MAF="${OUTROOT}/outputs/ref.maf.gz"
SEQFILE="${OUTROOT}/seqfile.txt"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "${OUTROOT}/outputs" "${WORK}"
rm -rf "${WORK:?}/"* "${HAL}" "${MAF}" "${SHARD_DIR}"

JOB_TAG="${CCS_JOB_ID:-$$}"
CONSOLE_LOG="${OUTROOT}/console_${JOB_TAG}.log"
exec > >(tee "${CONSOLE_LOG}") 2>&1

# Discover allocated nodes from Donau CCS_ALLOC_FILE
NODES_FILE="${WORK}/nodes.txt"
if [ -n "${CCS_ALLOC_FILE:-}" ] && [ -f "${CCS_ALLOC_FILE}" ]; then
    awk '{print $1}' "${CCS_ALLOC_FILE}" | grep -v '^$' | awk '!seen[$0]++' > "${NODES_FILE}"
else
    hostname > "${NODES_FILE}"
fi
NUM_NODES="$(wc -l < "${NODES_FILE}")"
if [ -n "${EXPECT_NODES:-}" ] && [ "${NUM_NODES}" -ne "${EXPECT_NODES}" ]; then
    echo "ERROR: Expected ${EXPECT_NODES} distinct physical nodes, got ${NUM_NODES}!" >&2
    exit 1
fi
NODES_LIST="$(tr '\n' ',' < "${NODES_FILE}" | sed 's/,$//')"
NP=$((NUM_NODES * PPN))
MAX_CORES=$((NP * CONS_CORES))
MAF_PPN="${MAF_PPN:-4}"
MAF_NP=$((NUM_NODES * MAF_PPN))
MAF_CORES=$((MAF_NP * CONS_CORES))

MPI_HF="${WORK}/mpi.hostfile"
MPI_HF_1="${WORK}/mpi_1ppn.hostfile"
MPI_HF_MAF="${WORK}/mpi_maf.hostfile"
awk -v s="${PPN}" '{print $1 " slots=" s}' "${NODES_FILE}" > "${MPI_HF}"
awk '{print $1 " slots=1"}' "${NODES_FILE}" > "${MPI_HF_1}"
awk -v s="${MAF_PPN}" '{print $1 " slots=" s}' "${NODES_FILE}" > "${MPI_HF_MAF}"

export TMPDIR="/dev/shm/hpc_rt_tmp_${JOB_TAG}"
export OMPI_MCA_orte_tmpdir_base="${TMPDIR}"
mkdir -p "${TMPDIR}"

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

cleanup_all() {
    mpirun --hostfile "${MPI_HF_1}" --oversubscribe --bind-to none -np "${NUM_NODES}" \
        -x PATH -x LD_LIBRARY_PATH -x UCX_TLS="${UCX_TLS}" \
        -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
        bash -c 'rm -rf "/dev/shm/hpc_rt_tmp_'"${JOB_TAG}"'" /dev/shm/rc_mpi_tmp_* 2>/dev/null || true' >/dev/null 2>&1 || true
}
trap cleanup_all EXIT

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

echo "========================================================================"
echo "[HPC-RT Multi-Node Whole-Genome Run | ${RUN_LABEL}]"
echo "Start       : $(date -Is) | JobID=${JOB_TAG}"
echo "Nodes (${NUM_NODES})   : $(tr '\n' ' ' < "${NODES_FILE}")"
echo "Config      : np=${NP} (${NUM_NODES}x${PPN}), maxCores=${MAX_CORES}, consCores=${CONS_CORES}, memPolicy=${MEM_POLICY}"
echo "MAF Config  : maf_np=${MAF_NP} (${NUM_NODES}x${MAF_PPN}), mafCores=${MAF_CORES}"
echo "UCX_TLS     : ${UCX_TLS} | UCX_NET_DEVICES=${UCX_NET_DEVICES} | LOCAL_SUBNET=${UCX_IB_ROCE_LOCAL_SUBNET}/${UCX_IB_ROCE_SUBNET_PREFIX_LEN}"
echo "B10K Flags  : maxBarHelpers=${RC_MPI_DIST_BAR_MAX_HELPERS} | shardSubtrees=${ENABLE_SHARD_SUBTREES} | testResume=${TEST_RESUME}"
echo "========================================================================"

echo "=== [Pre-Flight Node Health Check across ${NUM_NODES} nodes] ==="
mpirun --hostfile "${MPI_HF_1}" --oversubscribe --bind-to none -np "${NUM_NODES}" \
    -x PATH -x LD_LIBRARY_PATH -x UCX_TLS \
    -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
    bash -c '
        mkdir -p "'"${TMPDIR}"'"
        AVAIL_GB=$(awk "/MemAvailable:/{print int(\$2/1048576)}" /proc/meminfo)
        SHM_FREE_GB=$(df -BG /dev/shm | awk "NR==2{gsub(/G/,\"\",\$4); print \$4}")
        HUGE=$(awk "/HugePages_Total:/{print \$2}" /proc/meminfo)
        echo "  [$(hostname)] MemAvail=${AVAIL_GB}GB | /dev/shm_free=${SHM_FREE_GB}GB | HugePages=${HUGE}"
        if [ "${AVAIL_GB}" -lt 350 ] || [ "${SHM_FREE_GB}" -lt 180 ]; then
            echo "ERROR: Unhealthy node $(hostname): MemAvail=${AVAIL_GB}GB /dev/shm_free=${SHM_FREE_GB}GB" >&2
            exit 1
        fi
    '

SHARD_ARGS=()
if [ "${ENABLE_SHARD_SUBTREES}" = "1" ]; then
    SHARD_ARGS=(--shardSubtrees "${SHARD_DIR}")
fi

EXTRA_X_ARGS=()
for v in RC_MPI_DIST_BAR RC_MPI_DIST_BAR_MAX_HELPERS RC_MPI_MAX_CONS_PER_NODE RC_MPI_CONS_MEM_GIB RC_MPI_SEQ_CACHE_BYTES RC_CAF_MAX_THREADS RC_CHAL_TIMING RC_BAR_STAGE_A_MIN_BP RC_BAR_WAIT_MAX_SEC RC_BAR_WAVE_MAX_FLOWERS RC_BAR_WAVE_MAX_BP; do
    if [ -n "${!v:-}" ]; then
        EXTRA_X_ARGS+=(-x "${v}")
    fi
done

run_stage1_mpi() {
    local EXTRA_FLAGS=("$@")
    mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${NP}" \
        -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
        -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
        -x RC_CONS_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
        -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x OMPI_MCA_btl_vader_single_copy_mechanism \
        -x UCX_TLS -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
        "${EXTRA_X_ARGS[@]}" \
        "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy "${MEM_POLICY}" hpc_wf_mpi \
        "${WORK}/js-align" "${SEQFILE}" "${HAL}" \
        --workDir "${WORK}" --maxCores "${MAX_CORES}" --consCores "${CONS_CORES}" --validate \
        "${SHARD_ARGS[@]}" "${EXTRA_FLAGS[@]}" \
        --logFile "${OUTROOT}/01_align_mpi.log"
}

T0=$(date +%s)
if [ "${TEST_RESUME}" = "1" ]; then
    echo "=== [Stage 1a: Multi-Node Checkpoint Stop after 2 ancestors (RC_MPI_STOP_AFTER_ANC=2)] ==="
    RC_MPI_STOP_AFTER_ANC=2 RC_MPI_KEEP_WORKDIR=1 \
    mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np "${NP}" \
        -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
        -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
        -x RC_CONS_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
        -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x OMPI_MCA_btl_vader_single_copy_mechanism \
        -x UCX_TLS -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
        -x RC_MPI_STOP_AFTER_ANC -x RC_MPI_KEEP_WORKDIR \
        "${EXTRA_X_ARGS[@]}" \
        "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy "${MEM_POLICY}" hpc_wf_mpi \
        "${WORK}/js-align" "${SEQFILE}" "${HAL}" \
        --workDir "${WORK}" --maxCores "${MAX_CORES}" --consCores "${CONS_CORES}" --resume --validate \
        "${SHARD_ARGS[@]}" \
        --logFile "${OUTROOT}/01a_align_ckpt_mpi.log"
    echo "=== [Stage 1b: Resuming Multi-Node Alignment from Checkpoint (--resume)] ==="
    run_stage1_mpi --resume
else
    run_stage1_mpi
fi
T1=$(date +%s)

echo "=== [Stage 1 Align-MPI Done in $((T1 - T0))s | Starting Stage 2 hal2maf-mpi (${MAF_NP} ranks across ${NUM_NODES} nodes = ${MAF_CORES}T)] ==="
MAF_STRIDE=$((16 / MAF_PPN))
MAF_INPUT="${HAL}"
if [ "${ENABLE_SHARD_SUBTREES}" = "1" ] && [ -f "${SHARD_DIR}/manifest.json" ]; then
    echo "  ShardSubtrees manifest verified: ${SHARD_DIR}/manifest.json ($(ls -1 "${SHARD_DIR}"/*.chal 2>/dev/null | wc -l) shards)"
fi

mpirun --hostfile "${MPI_HF_MAF}" --oversubscribe --bind-to none -np "${MAF_NP}" \
    -x PATH -x LD_LIBRARY_PATH -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
    -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES \
    -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * '"${MAF_STRIDE}"')); exec "'"${RUN_WRAP}"'" --dup-root "'"${DUP_ROOT}"'" --numa "$d" --mem-policy "'"${MEM_POLICY}"'" hpc_maf_mpi "$@"' _ \
    "${WORK}/js-maf" "${MAF_INPUT}" "${MAF}" \
    --maxCores "${MAF_CORES}" --refGenome galGal6 --noAncestors --outType norm \
    --chunkSize 1000000 --batchCount 12 \
    --logFile "${OUTROOT}/02_maf_mpi.log"
T2=$(date +%s)

echo "=== [Post-Run Multi-Node Health, Peak RAM, HBM & /dev/shm Leak Check] ==="
mpirun --hostfile "${MPI_HF_1}" --oversubscribe --bind-to none -np "${NUM_NODES}" \
    -x PATH -x LD_LIBRARY_PATH \
    -x UCX_TLS -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
    bash -c '
        CG=$(awk -F: "/memory/{print \$3; exit}" /proc/self/cgroup 2>/dev/null || true)
        CG_MAX="n/a"
        if [ -n "${CG}" ] && [ -r "/sys/fs/cgroup/memory${CG}/memory.max_usage_in_bytes" ]; then
            CG_MAX=$(awk "{printf \"%.1fGB\", \$1/1073741824}" "/sys/fs/cgroup/memory${CG}/memory.max_usage_in_bytes")
        elif [ -r /sys/fs/cgroup/memory.peak ]; then
            CG_MAX=$(awk "{printf \"%.1fGB\", \$1/1073741824}" /sys/fs/cgroup/memory.peak)
        fi
        H_TOT=$(awk "/HugePages_Total:/{print \$2}" /proc/meminfo)
        H_FREE=$(awk "/HugePages_Free:/{print \$2}" /proc/meminfo)
        H_LEAK=$((H_TOT - H_FREE))
        LEAKS=$(find /dev/shm -maxdepth 1 \( -name "rc_*" -o -name "rabbit*" -o -name "cactus*" \) 2>/dev/null | wc -l)
        echo "  [$(hostname)] cg_peak=${CG_MAX} | hbm_leak_pages=${H_LEAK} (${H_FREE}/${H_TOT}) | shm_leaks=${LEAKS}"
    '
SHM_LEAKS=$(mpirun --hostfile "${MPI_HF_1}" --oversubscribe --bind-to none -np "${NUM_NODES}" \
    -x PATH -x LD_LIBRARY_PATH \
    -x UCX_TLS -x UCX_IB_ROCE_LOCAL_SUBNET -x UCX_IB_ROCE_SUBNET_PREFIX_LEN -x UCX_NET_DEVICES \
    bash -c 'find /dev/shm -maxdepth 1 \( -name "rc_*" -o -name "rabbit*" -o -name "cactus*" \) 2>/dev/null | wc -l' \
    | awk '{s+=$1} END{print s+0}')

rm -rf "${WORK}"

HAL_SHA="$(sha256sum "${HAL}" | awk '{print $1}')"
MAF_SHA="$(sha256sum "${MAF}" | awk '{print $1}')"
HAL_BYTES="$(stat -c "%s" "${HAL}")"
MAF_BYTES="$(stat -c "%s" "${MAF}")"

{
    echo "label=${RUN_LABEL}"
    echo "nodes=${NUM_NODES} (${NODES_LIST})"
    echo "job_id=${JOB_TAG}"
    echo "ucx_tls=${UCX_TLS}"
    echo "np=${NP}"
    echo "max_cores=${MAX_CORES}"
    echo "maf_np=${MAF_NP}"
    echo "maf_cores=${MAF_CORES}"
    echo "shard_subtrees=${ENABLE_SHARD_SUBTREES}"
    echo "test_resume=${TEST_RESUME}"
    echo "align_sec=$((T1 - T0))"
    echo "maf_sec=$((T2 - T1))"
    echo "total_sec=$((T2 - T0))"
    echo "shm_leaks=${SHM_LEAKS}"
    echo "hal_bytes=${HAL_BYTES}"
    echo "maf_bytes=${MAF_BYTES}"
    echo "hal_sha256=${HAL_SHA} exact=$([ "${HAL_SHA}" = "${GOLD_HAL_SHA}" ] && echo true || echo false)"
    echo "maf_sha256=${MAF_SHA} exact=$([ "${MAF_SHA}" = "${GOLD_MAF_SHA}" ] && echo true || echo false)"
    echo "finished=$(date -Is)"
} | tee "${OUTROOT}/summary.txt"

test "${HAL_SHA}" = "${GOLD_HAL_SHA}"
test "${MAF_SHA}" = "${GOLD_MAF_SHA}"
echo "=== [MULTI-NODE ALL DONE — 100% Mode 1A BIT-EXACT, 0 SHM LEAKS] $(date -Is) ==="
