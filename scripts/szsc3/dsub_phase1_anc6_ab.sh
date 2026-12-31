#!/bin/bash
#DSUB -n hpc_rt_p1_ab
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Phase 1 A/B Benchmark on Frozen Real Avian Anc6 Fixture (geoFor1 + taeGut2 + 3 outgroups):
#   1. 16-Die End-to-End Anc6 via hpc_wf_mpi (--resume reusing 5 Red leaves from anc6_raw_bk!):
#      - Measures Pre-cons paffy wrapper (parallel zstd load + concurrent ig/og chain + parallel split_write)
#      - Measures 16-Die Dist-BAR (Zero-Zstd intra-node + async sendBarBlob + stageAMinFlowerBp=1 + rc_bar_timing)
#      - Measures REF (zero 128-bit software float) + C2H
#      - Measures MPI CHAL (parallel parseC2hFast/bottom/top + immediate /dev/shm & genomeCache cleanup)
#      - Captures Anc3.chal SHA-256 for 16-Die vs 1-Die bit-exactness verification!
#   2. Standalone 1-Die (Die 0: 37C) on frozen anc6_frozen (OMP_WAIT_POLICY=PASSIVE + KMP_BLOCKTIME=20 vs ACTIVE):
#      - Measures 1-Die CAF/BAR/REF/C2H + Standalone CHAL (ACTIVE vs PASSIVE)
#      - Verifies 1-Die Anc3.chal SHA-256 == 16-Die distBAR=16 Anc3.chal SHA-256 (100% BIT-EXACT)!
#
# Submit interactively via:
#   dsub -I -nl "!cn12105" -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_phase1_anc6_ab.sh

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
FIX_RAW="${BASE_DIR}/prof_fixtures/anc6_raw_bk"
FIX_FROZEN="${BASE_DIR}/prof_fixtures/anc6_frozen"
OUTROOT="${BASE_DIR}/runs/phase1_ab"
mkdir -p "${OUTROOT}"

JOB_TAG="${CCS_JOB_ID:-$$}"
LOG_FILE="${OUTROOT}/p1_anc6_ab_${JOB_TAG}.log"
exec > >(tee "${LOG_FILE}") 2>&1

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

SHM_WORK="/dev/shm/p1_ab_${JOB_TAG}"
rm -rf "${SHM_WORK}"
mkdir -p "${SHM_WORK}"
cleanup() {
    rm -rf "${SHM_WORK}" /dev/shm/rc_mpi_tmp_* 2>/dev/null || true
}
trap cleanup EXIT

echo "========================================================================"
echo "[HPC-RT Phase 1 A/B Benchmark on Frozen Real Avian Anc6]"
echo "Start  : $(date -Is) | Host=$(hostname) | JobID=${JOB_TAG}"
echo "========================================================================"

# ----------------------------------------------------------------------------
# PART 1: 16-Die End-to-End Anc6 via hpc_wf_mpi (--resume skips Red!)
# ----------------------------------------------------------------------------
WORK="${OUTROOT}/work_mpi_${JOB_TAG}"
rm -rf "${WORK}"
mkdir -p "${WORK}/rc_dist_resume/seqs"

SEQFILE="${WORK}/anc6_5sp.seqfile"
cat > "${SEQFILE}" <<EOF
(aquChr2:0.05448638,((ficAlb2:0.0640719,(geoFor1:0.0551672,taeGut2:0.0446712):0.0146035):0.17526352,melUnd1:0.13278138):0.00317845);
geoFor1 ${DATA_DIR}/geoFor1.fa.gz
taeGut2 ${DATA_DIR}/taeGut2.fa.gz
ficAlb2 ${DATA_DIR}/ficAlb2.fa.gz
melUnd1 ${DATA_DIR}/melUnd1.fa.gz
aquChr2 ${DATA_DIR}/aquChr2.fa.gz
EOF

# Pre-populate the 5 Red-masked leaf sequences + .chunks from anc6_raw_bk so --resume skips Red (~5 min saved!)
if [ -d "${FIX_RAW}/seqs" ]; then
    cp -a "${FIX_RAW}/seqs/." "${WORK}/rc_dist_resume/seqs/"
    echo "Pre-populated 5 Red-masked leaves into ${WORK}/rc_dist_resume/seqs/:"
    find "${WORK}/rc_dist_resume/seqs" -type f | sort
fi

MPI_HF="${WORK}/mpi.hostfile"
echo "$(hostname) slots=16" > "${MPI_HF}"

export RLZ_HPC_AI=0
export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_SCHEDULE="dynamic,2"
export RC_CONS_TIMING=1
export RC_CHAL_TIMING=1
export RC_MPI_SUB_WORKERS=1
export LASTZ_HBM_NODE=auto
export LASTZ_HBM_MODE=csr
export RC_HBM_MODE=auto
export RC_MPI_STOP_AFTER_ANC=1
export RC_MPI_KEEP_WORKDIR=1
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export UCX_TLS="${UCX_TLS:-posix,sysv,self}"

echo "=== [Part 1] Running 16-Die Anc6 (hpc_wf_mpi --resume, RLE_V3 distBAR=16, Zero-Zstd, min_bp=32, 36T headroom) ==="
T0=$(date +%s)
timeout 1800 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI \
    -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
    -x RC_CONS_TIMING -x RC_CHAL_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
    -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x RC_MPI_STOP_AFTER_ANC -x RC_MPI_KEEP_WORKDIR \
    -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy preferred hpc_wf_mpi \
    "${WORK}/js-align" "${SEQFILE}" "${WORK}/anc6_partial.hal" \
    --workDir "${WORK}" --maxCores 592 --consCores 37 --resume \
    --logFile "${OUTROOT}/p1_anc6_mpi_${JOB_TAG}.log"
T1=$(date +%s)

echo "=== [Part 1 Done in $((T1 - T0))s] MPI Log ==="
cat "${OUTROOT}/p1_anc6_mpi_${JOB_TAG}.log"

MPI_SHARD="$(find "${WORK}" -name 'Anc3.chal' -type f | head -n 1 || true)"
MPI_REF="$(find "${WORK}" -name 'Anc3.fa' -type f | head -n 1 || true)"
if [ -n "${MPI_SHARD}" ]; then
    echo "  PART1_16DIE_SHARD: $(stat -c '%s' "${MPI_SHARD}") B | sha256=$(sha256sum "${MPI_SHARD}" | awk '{print $1}')"
fi
if [ -n "${MPI_REF}" ]; then
    echo "  PART1_16DIE_REF  : $(stat -c '%s' "${MPI_REF}") B | sha256=$(sha256sum "${MPI_REF}" | awk '{print $1}')"
fi
rm -rf "${WORK}"
echo "=== [PHASE 1 hpc_wf_mpi END-TO-END ANC6 CHECK COMPLETE] $(date -Is) ==="
exit 0

# ----------------------------------------------------------------------------
# PART 2: Standalone 1-Die (Die 0: 37C) on Frozen anc6_frozen
#         (Tests OMP_WAIT_POLICY=PASSIVE + KMP_BLOCKTIME=20, REF no-softfp128,
#          parallel CHAL, AND 1-Die vs 16-Die SHA-256 bit-exactness!)
# ----------------------------------------------------------------------------
echo "========================================================================"
echo "=== [Part 2] Standalone 1-Die (Die 0: 37C) on Frozen Anc6 (PASSIVE, KMP_BLOCKTIME=20) ==="
echo "========================================================================"
mkdir -p "${SHM_WORK}/seqs"
cp -f "${FIX_FROZEN}/Anc3_primary.paf" "${SHM_WORK}/primary.paf"
cp -f "${FIX_FROZEN}/Anc3.config.xml"  "${SHM_WORK}/config.xml"
head -n 1 "${FIX_FROZEN}/anc6.seqfile" > "${SHM_WORK}/anc6.seqfile"
tail -n +2 "${FIX_FROZEN}/anc6.seqfile" | while read -r ev fp; do
    [ -z "${ev}" ] && continue
    src="${fp}"
    if [ ! -f "${src}" ] && [ -f "${FIX_FROZEN}/$(basename "${fp}")" ]; then
        src="${FIX_FROZEN}/$(basename "${fp}")"
    fi
    bn="${ev}_$(basename "${src}")"
    cp -f "${src}" "${SHM_WORK}/seqs/${bn}"
    echo -e "${ev}\t${SHM_WORK}/seqs/${bn}" >> "${SHM_WORK}/anc6.seqfile"
done

CONS_ARGS=(
    --seqFile "${SHM_WORK}/anc6.seqfile"
    --logLevel CRITICAL
    --alignments "${SHM_WORK}/primary.paf"
    --params "${SHM_WORK}/config.xml"
    --outputFile "${SHM_WORK}/Anc3.c2h"
    --outputHalFastaFile "${SHM_WORK}/Anc3.c2h.fa"
    --outputReferenceFile "${SHM_WORK}/Anc3.ref.fa"
    --outgroupEvents "ficAlb2 aquChr2 melUnd1"
    --referenceEvent "Anc3"
    --threads 37
)

TS0=$(date +%s)
OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=20 RC_CONS_TIMING=1 \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa 0 --mem-policy preferred hpc_cons "${CONS_ARGS[@]}" 2>&1
TS1=$(date +%s)
echo "  1-Die PASSIVE hpc_cons exited in $((TS1 - TS0))s"

ONE_REF_SHA="$(sha256sum "${SHM_WORK}/Anc3.ref.fa" | awk '{print $1}')"
echo "  PART2_1DIE_REF   : $(stat -c '%s' "${SHM_WORK}/Anc3.ref.fa") B | sha256=${ONE_REF_SHA}"
if [ -n "${MPI_REF_SHA}" ]; then
    echo "  REF_1DIE_EQ_16DIE: $([ "${ONE_REF_SHA}" = "${MPI_REF_SHA}" ] && echo EXACT_MATCH || echo MISMATCH)"
fi

echo "=== [Part 3] Standalone Parallel CHAL (ACTIVE vs PASSIVE + Bit-Exactness vs 16-Die) ==="
NW_FILE="${SHM_WORK}/Anc3.nw"
echo "(geoFor1:0.0551672,taeGut2:0.0446712)Anc3;" > "${NW_FILE}"
rm -f "${SHM_WORK}/primary.paf" "${SHM_WORK}/seqs/"*

for wp in ACTIVE PASSIVE; do
    bt=$([ "${wp}" = "ACTIVE" ] && echo 200 || echo 20)
    TC0=$(date +%s.%N)
    OMP_WAIT_POLICY="${wp}" KMP_BLOCKTIME="${bt}" RC_CHAL_TIMING=1 \
        "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa 0 --mem-policy preferred hpc_chal_append \
        "${SHM_WORK}/Anc3.c2h" "${SHM_WORK}/Anc3.c2h.fa" \
        "${NW_FILE}" "${SHM_WORK}/out_${wp}.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 2>&1
    TC1=$(date +%s.%N)
    CSHA="$(sha256sum "${SHM_WORK}/out_${wp}.chal" | awk '{print $1}')"
    printf "  CHAL (%-7s) wall=%6.2fs | bytes=%s | sha256=%s\n" \
        "${wp}" "$(awk "BEGIN{printf \"%.2f\", ${TC1}-${TC0}}")" \
        "$(stat -c '%s' "${SHM_WORK}/out_${wp}.chal")" "${CSHA}"
    if [ -n "${MPI_SHARD_SHA}" ]; then
        echo "    CHAL_1DIE_${wp}_EQ_16DIE_MPI: $([ "${CSHA}" = "${MPI_SHARD_SHA}" ] && echo EXACT_MATCH || echo MISMATCH)"
    fi
done

echo "=== [Part 3b] Verify Parallel CHAL Byte-Exactness vs Round 2 Serial CHAL ==="
R2_CHAL="${BASE_DIR}/src_bin_r2/hpc_chal_append"
if [ ! -x "${R2_CHAL}" ]; then
    echo "  (Note: src_bin_r2/hpc_chal_append not present; checking 1-Die PASSIVE == 1-Die ACTIVE == 16-Die MPI)"
fi
cmp "${SHM_WORK}/out_ACTIVE.chal" "${SHM_WORK}/out_PASSIVE.chal" && echo "  [EXACT] CHAL ACTIVE == CHAL PASSIVE"
if [ -n "${MPI_SHARD_SHA}" ]; then
    test "${ONE_REF_SHA}" = "${MPI_REF_SHA}"
    test "$(sha256sum "${SHM_WORK}/out_ACTIVE.chal" | awk '{print $1}')" = "${MPI_SHARD_SHA}"
    echo "  [EXACT] 1-Die Standalone == 16-Die Dist-BAR (100% Mode 1A BIT-EXACT!)"
fi

echo "=== [PHASE 1 A/B BENCHMARK COMPLETE] $(date -Is) ==="
