#!/bin/bash
#DSUB -n hpc_rt_stage_prof
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=608;mem=512000MB

set -euo pipefail

REPO="/home/share/nsls_yinzekun/yzk/rabbit-cactus"
BASE_DIR="/home/share/nsls_yinzekun/yzk/hpc_rt_numadup"
DATA_DIR="/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10"
RUN_BASE="${BASE_DIR}/runs/base_v11_592c"

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"
export RLZ_HPC_AI=0
export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export OMPI_MCA_btl_vader_single_copy_mechanism=none

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

echo "=== [Host & HBM Caps] $(hostname) | JobID=${CCS_JOB_ID:-$$} ==="
grep -E "MemFree|HugePages_Total|HugePages_Free" /sys/devices/system/node/node16/meminfo || true

# 1. Stage optimized PGO+ThinLTO binaries & refresh 16-NUMA numa-duplication
echo "=== [1/3] Staging optimized neutral binaries & refreshing 16-NUMA numa-duplication ==="
cd "${REPO}"
SRC_BIN="${BASE_DIR}/src_bin"
mkdir -p "${SRC_BIN}"
cp -f bin/rabbitlastz                  "${SRC_BIN}/hpc_align"
cp -f bin/rabbitlastz-fill             "${SRC_BIN}/hpc_align_fill"
cp -f bin/rabbit-red                   "${SRC_BIN}/hpc_mask"
cp -f bin/rabbit-paffy                 "${SRC_BIN}/hpc_paf"
cp -f bin/rabbit-faffy                 "${SRC_BIN}/hpc_faf"
cp -f bin/rabbit-consolidated          "${SRC_BIN}/hpc_cons"
cp -f bin/rabbit-cactus                "${SRC_BIN}/hpc_wf"
cp -f bin/rabbit-cactus-mpi            "${SRC_BIN}/hpc_wf_mpi"
cp -f bin/rabbit-cactus-hal2maf        "${SRC_BIN}/hpc_maf"
cp -f bin/rabbit-cactus-hal2maf-mpi    "${SRC_BIN}/hpc_maf_mpi"
cp -f bin/rabbit-halStats              "${SRC_BIN}/hpc_hstat"
chmod +x "${SRC_BIN}"/*

cp -f scripts/szsc3/dsub_wf_1node_592c.sh "${BASE_DIR}/scripts/dsub_wf_1node_592c.sh"
chmod +x "${BASE_DIR}/scripts/dsub_wf_1node_592c.sh"

"${BASE_DIR}/scripts/setup_numa_duplication.sh" --out-dir "${BASE_DIR}/noshared_libraries" "${SRC_BIN}"
"${BASE_DIR}/scripts/verify_numa_duplication.sh" "${BASE_DIR}/noshared_libraries" 16

# 2. Quick 25Mx25M LASTZ internal breakdown (RABBITLASTZ_PROF=1) + HBM verification
echo "=== [2/3] 1-Die (37C) LASTZ internal profile & Dual-Mode HBM check ==="
TMP="/dev/shm/hpc_rt_prof_$$"
mkdir -p "${TMP}"
trap 'rm -rf "${TMP}"' EXIT
python3 - <<PYEOF
import gzip
def dump_prefix(gz_path, out_path, max_bp):
    tot = 0
    with gzip.open(gz_path, "rt") as fin, open(out_path, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                if tot > 0: break
                fout.write(line)
            else:
                s = line.strip()
                if tot + len(s) > max_bp:
                    s = s[:max_bp - tot]
                fout.write(s + "\n")
                tot += len(s)
                if tot >= max_bp: break
dump_prefix("${DATA_DIR}/galGal6.fa.gz", "${TMP}/gal25.fa", 25_000_000)
dump_prefix("${DATA_DIR}/cotJap2.fa.gz", "${TMP}/cot25.fa", 25_000_000)
PYEOF

for mode in off csr all; do
    echo "--- LASTZ_HBM_MODE=${mode} ---"
    T0=$(date +%s%3N)
    RABBITLASTZ_PROF=1 RABBITLASTZ_SHM_CACHE=0 LASTZ_HBM_NODE=auto LASTZ_HBM_MODE="${mode}" \
        "${BASE_DIR}/scripts/run_numa_dup.sh" --dup-root "${BASE_DIR}/noshared_libraries" --numa 0 --mem-policy preferred hpc_align \
        "${TMP}/gal25.fa[multiple][nameparse=darkspace]" "${TMP}/cot25.fa[nameparse=darkspace]" \
        --format=paf:wfmash --step=1 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000 -t 37 \
        > /dev/null
    T1=$(date +%s%3N)
    printf "  wall=%.3fs\n" "$(awk "BEGIN{printf \"%.3f\", (${T1}-${T0})/1000.0}")"
done

# 3. Benchmark NUMA-isolated Stage 2 hal2maf-mpi (4 isolated NUMA dies 0,4,8,12 x 37T = 148T)
if [ -f "${RUN_BASE}/outputs/wf10.hal" ]; then
    echo "=== [3/3] NUMA-isolated Stage 2 hal2maf-mpi (4 dies: 0,4,8,12 x 37T = 148T) vs 170s interleave ==="
    MAF_HF="${TMP}/maf.hostfile"
    echo "$(hostname) slots=4" > "${MAF_HF}"
    TM0=$(date +%s)
    mpirun --hostfile "${MAF_HF}" --oversubscribe --bind-to none -np 4 \
        -x PATH -x LD_LIBRARY_PATH -x OMP_WAIT_POLICY -x KMP_BLOCKTIME \
        -x OMPI_MCA_btl_vader_single_copy_mechanism \
        bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * 4)); exec "'"${BASE_DIR}/scripts/run_numa_dup.sh"'" --dup-root "'"${BASE_DIR}/noshared_libraries"'" --numa "$d" --mem-policy preferred hpc_maf_mpi "$@"' _ \
        "${TMP}/js-maf-iso" "${RUN_BASE}/outputs/wf10.hal" "${TMP}/ref_iso.maf.gz" \
        --maxCores 148 --refGenome galGal6 --noAncestors --outType norm \
        --chunkSize 1000000 --batchCount 12 \
        --logFile "${TMP}/maf_iso.log"
    TM1=$(date +%s)
    ISO_SHA="$(sha256sum "${TMP}/ref_iso.maf.gz" | awk '{print $1}')"
    BASE_MAF_SHA="$(sha256sum "${RUN_BASE}/outputs/ref.maf.gz" | awk '{print $1}')"
    echo "  NUMA-isolated 4x37T hal2maf-mpi : $((TM1 - TM0))s (vs 170s single-proc 148T interleave)"
    echo "  sha256=${ISO_SHA} | match_r1=$([ "${ISO_SHA}" = "${BASE_MAF_SHA}" ] && echo true || echo false)"
    cat "${TMP}/maf_iso.log" || true
fi
echo "=== [STAGE + PROF + NUMA-ISO MAF COMPLETE] $(date -Is) ==="
