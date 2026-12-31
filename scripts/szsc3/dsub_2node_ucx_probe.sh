#!/bin/bash
#DSUB -n hpc_rt_2n_probe
#DSUB -q q_hpcapp
#DSUB -N 2
#DSUB -rpn 1
#DSUB -R cpu=16;mem=16000MB

# 2-Node Cache-Mode Multi-Node Diagnostic Probe:
#   1. Enforces 2 DISTINCT physical nodes (-N 2 -rpn 1) & inspects Donau CCS_ALLOC_FILE
#   2. Checks Huawei RoCE HCAs (ibv_devinfo -v, ucx_info -d) & per-node health
#   3. Benchmarks valid Huawei RoCE UCX_TLS transports (both 1ppn single-pair & 16ppn 32-rank aggregate!)
#   4. Runs end-to-end 1-Node (16 ranks) vs 2-Node (32 ranks) synthetic 4-species hpc_wf_mpi
#      (with cross-node Dist-BAR, --shardSubtrees, --resume, and hpc_maf_mpi) verifying 100% SHA-256 bit-exactness!
#
# Submit interactively on Cache-Mode pool:
#   dsub -I -N 2 -rpn 1 -nn 2 -nl "rp_normal_cache_ready" -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_2node_ucx_probe.sh

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
JOB_TAG="${CCS_JOB_ID:-$$}"
OUTROOT="${BASE_DIR}/runs/probe_2n_${JOB_TAG}"
mkdir -p "${OUTROOT}"
exec > >(tee "${OUTROOT}/probe_${JOB_TAG}.log") 2>&1

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

echo "========================================================================"
echo "[HPC-RT 2-Node Multi-Node UCX/RDMA + Dist-BAR End-to-End Probe]"
echo "Start : $(date -Is) | HeadHost=$(hostname) | JobID=${JOB_TAG}"
echo "========================================================================"

echo "=== [1] Donau Multi-Node Environment & Allocation File ==="
env | grep -iE 'CCS|DSUB|HOST|NODE|BATCH' | sort || true
if [ -n "${CCS_ALLOC_FILE:-}" ] && [ -f "${CCS_ALLOC_FILE}" ]; then
    echo "--- CCS_ALLOC_FILE (${CCS_ALLOC_FILE}) ---"
    cat "${CCS_ALLOC_FILE}"
fi

HOSTFILE_1="${OUTROOT}/hosts_1ppn.txt"
HOSTFILE_16="${OUTROOT}/hosts_16ppn.txt"
if [ -n "${CCS_ALLOC_FILE:-}" ] && [ -f "${CCS_ALLOC_FILE}" ]; then
    awk '{print $1}' "${CCS_ALLOC_FILE}" | grep -v '^$' | awk '!seen[$0]++' > "${OUTROOT}/nodes.txt"
else
    hostname > "${OUTROOT}/nodes.txt"
fi
N_NODES=$(wc -l < "${OUTROOT}/nodes.txt")
echo "Detected ${N_NODES} unique physical node(s): $(tr '\n' ' ' < "${OUTROOT}/nodes.txt")"
if [ "${N_NODES}" -lt 2 ]; then
    echo "ERROR: Expected >=2 distinct physical nodes (-N 2 -rpn 1 -nn 2), got N_NODES=${N_NODES}!" >&2
    exit 1
fi
awk '{print $1 " slots=1"}' "${OUTROOT}/nodes.txt" > "${HOSTFILE_1}"
awk '{print $1 " slots=16"}' "${OUTROOT}/nodes.txt" > "${HOSTFILE_16}"
cat "${HOSTFILE_16}"

echo "=== [2] Local RDMA / Huawei RoCE Hardware & UCX Transports ==="
if command -v ibv_devinfo >/dev/null 2>&1; then
    ibv_devinfo -l
    ibv_devinfo -v | grep -E 'hca_id:|port:|state:|active_width:|active_speed:|link_layer:' | head -n 48 || true
fi
if command -v ucx_info >/dev/null 2>&1; then
    ucx_info -d | grep -E 'Transport:|Device:' | grep -v 'loopback' | head -n 60 || true
fi

export OMPI_MCA_btl_vader_single_copy_mechanism=none
export OMPI_MCA_orte_tmpdir_base="/dev/shm/hpc_probe_${JOB_TAG}"
export TMPDIR="${OMPI_MCA_orte_tmpdir_base}"
mkdir -p "${TMPDIR}"

cleanup_probe() {
    mpirun --hostfile "${HOSTFILE_1}" --oversubscribe --bind-to none -np "${N_NODES}" \
        -x PATH -x LD_LIBRARY_PATH -x UCX_TLS="posix,sysv,self,tcp" \
        bash -c 'rm -rf "/dev/shm/hpc_probe_'"${JOB_TAG}"'" /dev/shm/rc_mpi_tmp_* 2>/dev/null || true' >/dev/null 2>&1 || true
}
trap cleanup_probe EXIT

# Build cross-node MPI rendezvous stress binary (64B .. 16MB, verifies payload integrity)
PROBE_SRC="${OUTROOT}/mpi_rdv_probe.c"
PROBE_BIN="${OUTROOT}/mpi_rdv_probe"
cat > "${PROBE_SRC}" <<'CEOF'
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>

int main(int argc, char **argv) {
    int prov = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &prov);
    int r = 0, w = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &r);
    MPI_Comm_size(MPI_COMM_WORLD, &w);
    char host[128] = {0};
    gethostname(host, sizeof(host) - 1);
    MPI_Comm nodeComm;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, r, MPI_INFO_NULL, &nodeComm);
    int nr = 0, ns = 1;
    MPI_Comm_rank(nodeComm, &nr);
    MPI_Comm_size(nodeComm, &ns);
    if (nr == 0) {
        printf("[rank=%d/%d nodeRank=%d/%d host=%s]\n", r, w, nr, ns, host);
        fflush(stdout);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    const size_t sizes[] = { 64, 8192, 262144, 4194304, 16777216 };
    const int nSizes = (int)(sizeof(sizes) / sizeof(sizes[0]));
    const int peer = (r + w / 2) % w; // Cross-node partner when w = 2 * ppn!
    uint8_t *sbuf = (uint8_t *)malloc(16777216);
    uint8_t *rbuf = (uint8_t *)malloc(16777216);
    memset(sbuf, (uint8_t)(r + 17), 16777216);

    for (int s = 0; s < nSizes; s++) {
        size_t sz = sizes[s];
        int iters = (sz <= 262144) ? 20 : 6;
        MPI_Barrier(MPI_COMM_WORLD);
        double t0 = MPI_Wtime();
        for (int it = 0; it < iters; it++) {
            MPI_Request reqs[2];
            MPI_Irecv(rbuf, (int)sz, MPI_BYTE, peer, 100 + s, MPI_COMM_WORLD, &reqs[0]);
            MPI_Isend(sbuf, (int)sz, MPI_BYTE, peer, 100 + s, MPI_COMM_WORLD, &reqs[1]);
            MPI_Waitall(2, reqs, MPI_STATUSES_IGNORE);
            if (rbuf[0] != (uint8_t)(peer + 17) || rbuf[sz - 1] != (uint8_t)(peer + 17)) {
                fprintf(stderr, "DATA CORRUPTION rank=%d peer=%d sz=%zu\n", r, peer, sz);
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
        double dt = MPI_Wtime() - t0;
        if (r == 0) {
            double bw_gbs = ((double)sz * (double)iters * (double)w) / (dt * 1e9);
            double lat_us = (dt / (double)iters) * 1e6;
            printf("  sz=%8zu B | iters=%2d | wall=%.4fs | lat=%.1fus | agg_bi_bw=%.2f GB/s\n",
                   sz, iters, dt, lat_us, bw_gbs);
            fflush(stdout);
        }
    }
    free(sbuf);
    free(rbuf);
    MPI_Comm_free(&nodeComm);
    MPI_Finalize();
    return 0;
}
CEOF
mpicc -O2 "${PROBE_SRC}" -o "${PROBE_BIN}"

echo "=== [3] Cross-Node UCX_TLS Benchmark (Huawei RoCE: 1ppn=${N_NODES}R AND 16ppn=$((N_NODES * 16))R) ==="
if [ -n "${ONLY_TLS:-}" ]; then
    CANDIDATES=("${ONLY_TLS}")
else
    CANDIDATES=(
        "posix,sysv,self,rc_verbs,ud_verbs"
        "posix,sysv,self,rc_fo,ud_verbs"
        "posix,sysv,self,rc,ud"
        "posix,sysv,self,tcp"
    )
fi
BEST_TLS=""
BEST_BW="0"
for tls in "${CANDIDATES[@]}"; do
    echo "--- Testing UCX_TLS=${tls} (1ppn, ${N_NODES} ranks cross-node) ---"
    set +e
    timeout 45 mpirun --hostfile "${HOSTFILE_1}" --oversubscribe --bind-to none -np "${N_NODES}" \
        -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
        -x UCX_TLS="${tls}" \
        bash -c 'mkdir -p /dev/shm/hpc_probe_'"${JOB_TAG}"'; exec "'"${PROBE_BIN}"'"'
    RC1=$?
    echo "  -> [1ppn] UCX_TLS=${tls} exit_code=${RC1}"

    echo "--- Testing UCX_TLS=${tls} (16ppn, $((N_NODES * 16)) ranks cross-node) ---"
    OUT16=$(timeout 60 mpirun --hostfile "${HOSTFILE_16}" --oversubscribe --bind-to none -np $((N_NODES * 16)) \
        -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
        -x UCX_TLS="${tls}" \
        bash -c 'mkdir -p /dev/shm/hpc_probe_'"${JOB_TAG}"'; exec "'"${PROBE_BIN}"'"' 2>&1)
    RC16=$?
    set -e
    echo "${OUT16}"
    echo "  -> [16ppn] UCX_TLS=${tls} exit_code=${RC16}"
    if [ "${RC1}" -eq 0 ] && [ "${RC16}" -eq 0 ]; then
        BW16=$(echo "${OUT16}" | awk '/sz=16777216/{for(i=1;i<=NF;i++) if($i ~ /^agg_bi_bw=/){sub(/^agg_bi_bw=/,"",$i); print $i}}' | tail -n 1)
        if [ -n "${BW16}" ] && awk -v a="${BW16}" -v b="${BEST_BW}" 'BEGIN{exit !(a>b)}'; then
            BEST_BW="${BW16}"
            BEST_TLS="${tls}"
        fi
    fi
done

echo "=== Selected Fastest Clean UCX_TLS: '${BEST_TLS}' (16MB $((N_NODES * 16))-rank agg_bi_bw=${BEST_BW} GB/s) ==="
if [ -z "${BEST_TLS}" ]; then
    echo "ERROR: No UCX_TLS candidate succeeded cleanly across 2 nodes!" >&2
    exit 1
fi

echo "=== [4] Per-Node Health Summary (/dev/shm, /tmp, MemAvailable, HugePages) ==="
mpirun --hostfile "${HOSTFILE_1}" --oversubscribe --bind-to none -np "${N_NODES}" \
    -x PATH -x LD_LIBRARY_PATH -x UCX_TLS="${BEST_TLS}" \
    bash -c 'echo "[$(hostname)] mem_avail=$(awk "/MemAvailable:/{print int(\$2/1024)}" /proc/meminfo)MB huge=$(awk "/HugePages_Total:/{print \$2}" /proc/meminfo) devshm=$(df -h /dev/shm | awk "NR==2{print \$3\"/\"\$2}") tmp=$(df -h /tmp | awk "NR==2{print \$3\"/\"\$2}")"'

echo "=== [5] End-to-End 1-Node (16R) vs 2-Node (32R) hpc_wf_mpi + Cross-Node Dist-BAR + shardSubtrees + resume ==="
SMOKE="${OUTROOT}/smoke_4sp"
mkdir -p "${SMOKE}"
python3 - "${SMOKE}" <<'PYEOF'
import gzip, random, sys
from pathlib import Path
out = Path(sys.argv[1])
rng = random.Random(20261229)
bases = "ACGT"
def mut(seq, sr=0.025, ir=0.003):
    res, i, n = [], 0, len(seq)
    while i < n:
        if rng.random() < ir and i + 5 < n:
            if rng.random() < 0.5:
                i += rng.randint(1, 5); continue
            else:
                res.append("".join(rng.choice(bases) for _ in range(rng.randint(1, 5))))
        c = seq[i]
        res.append(rng.choice([b for b in bases if b != c]) if rng.random() < sr else c)
        i += 1
    return "".join(res)
def wfa(d, p, gz=False):
    lines = []
    for k, v in d.items():
        lines.append(">" + k)
        for i in range(0, len(v), 60): lines.append(v[i:i+60])
    raw = ("\n".join(lines) + "\n").encode()
    if gz:
        with gzip.open(str(p), "wb") as f: f.write(raw)
    else:
        p.write_bytes(raw)
te = "".join(rng.choice(bases) for _ in range(220))
r1 = "".join("".join(rng.choice(bases) for _ in range(3000)) + (te if b % 3 == 0 else "") for b in range(32))
r2 = "".join("".join(rng.choice(bases) for _ in range(2500)) + (te if b % 3 == 0 else "") for b in range(32))
a1, a2 = mut(r1, 0.02, 0.002), mut(r2, 0.02, 0.002)
b1, b2 = mut(r1, 0.02, 0.002), mut(r2, 0.02, 0.002)
wfa({"c1": mut(a1, 0.02), "c2": mut(a2, 0.02)}, out / "spA.fa.gz", True)
wfa({"s1": mut(a1, 0.025), "s2": mut(a2, 0.025)}, out / "spB.fa", False)
wfa({"k1": mut(b1, 0.025), "k2": mut(b2, 0.025)}, out / "spC.fa.gz", True)
wfa({"q1": mut(b1, 0.03), "q2": mut(b2, 0.03)}, out / "spD.fa", False)
(out / "seqfile.txt").write_text(
    "((spA:0.025,spB:0.025):0.02,(spC:0.025,spD:0.03):0.02);\n"
    f"*spA {out}/spA.fa.gz\n"
    f"spB {out}/spB.fa\n"
    f"spC {out}/spC.fa.gz\n"
    f"spD {out}/spD.fa\n"
)
PYEOF

HEAD_NODE=$(head -n 1 "${OUTROOT}/nodes.txt")
HOSTFILE_1N="${SMOKE}/host_1n.txt"
echo "${HEAD_NODE} slots=16" > "${HOSTFILE_1N}"

# Common Mode 1A env (using numa_0..15 duplicated bins without numactl bind since probe only requests 16 cores/node)
MN_NP=$((N_NODES * 16))
MN_MAF_NP=$((N_NODES * 4))
export RLZ_HPC_AI=0
export RC_MPI_DIST_BAR=1
export RC_MPI_DIST_BAR_MAX_HELPERS=$((MN_NP - 1))
export RC_BAR_STAGE_A_MIN_BP=1
export OMP_NUM_THREADS=1
export RC_CONS_TIMING=1
export UCX_TLS="${BEST_TLS}"

echo "--- [5a] 1-Node Baseline (16 ranks on ${HEAD_NODE}) ---"
mpirun --hostfile "${HOSTFILE_1N}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
    -x RC_MPI_DIST_BAR -x RC_MPI_DIST_BAR_MAX_HELPERS -x RC_BAR_STAGE_A_MIN_BP \
    -x OMP_NUM_THREADS -x RC_CONS_TIMING -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK % 16)); export PATH="'"${DUP_ROOT}"'/numa_${d}/bin:${PATH}"; exec "'"${DUP_ROOT}"'/numa_${d}/bin/hpc_wf_mpi" "$@"' _ \
    "${SMOKE}/js1" "${SMOKE}/seqfile.txt" "${SMOKE}/out_1n.hal" \
    --workDir "${SMOKE}/work_1n" --maxCores 16 --consCores 1 --validate \
    --logFile "${SMOKE}/1n_align.log"

echo "--- [5b] ${N_NODES}-Node Checkpoint Stop (${MN_NP} ranks across ${N_NODES} nodes, RC_MPI_STOP_AFTER_ANC=1) + Resume + shardSubtrees ---"
RC_MPI_STOP_AFTER_ANC=1 RC_MPI_KEEP_WORKDIR=1 \
mpirun --hostfile "${HOSTFILE_16}" --oversubscribe --bind-to none -np "${MN_NP}" \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
    -x RC_MPI_DIST_BAR -x RC_MPI_DIST_BAR_MAX_HELPERS -x RC_BAR_STAGE_A_MIN_BP \
    -x RC_MPI_STOP_AFTER_ANC -x RC_MPI_KEEP_WORKDIR \
    -x OMP_NUM_THREADS -x RC_CONS_TIMING -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK % 16)); export PATH="'"${DUP_ROOT}"'/numa_${d}/bin:${PATH}"; exec "'"${DUP_ROOT}"'/numa_${d}/bin/hpc_wf_mpi" "$@"' _ \
    "${SMOKE}/js2" "${SMOKE}/seqfile.txt" "${SMOKE}/out_mn.hal" \
    --workDir "${SMOKE}/work_mn" --maxCores "${MN_NP}" --consCores 1 --resume --validate \
    --shardSubtrees "${SMOKE}/shards_mn" \
    --logFile "${SMOKE}/mn_align_part1.log"

echo "--- [5c] ${N_NODES}-Node Resume Completion (${MN_NP} ranks across ${N_NODES} nodes, --resume --shardSubtrees) ---"
mpirun --hostfile "${HOSTFILE_16}" --oversubscribe --bind-to none -np "${MN_NP}" \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
    -x RC_MPI_DIST_BAR -x RC_MPI_DIST_BAR_MAX_HELPERS -x RC_BAR_STAGE_A_MIN_BP \
    -x OMP_NUM_THREADS -x RC_CONS_TIMING -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK % 16)); export PATH="'"${DUP_ROOT}"'/numa_${d}/bin:${PATH}"; exec "'"${DUP_ROOT}"'/numa_${d}/bin/hpc_wf_mpi" "$@"' _ \
    "${SMOKE}/js2" "${SMOKE}/seqfile.txt" "${SMOKE}/out_mn.hal" \
    --workDir "${SMOKE}/work_mn" --maxCores "${MN_NP}" --consCores 1 --resume --validate \
    --shardSubtrees "${SMOKE}/shards_mn" \
    --logFile "${SMOKE}/mn_align_part2.log"

echo "--- [5d] 1-Node vs ${N_NODES}-Node hpc_maf_mpi ---"
mpirun --hostfile "${HOSTFILE_1N}" --oversubscribe --bind-to none -np 4 \
    -x PATH -x LD_LIBRARY_PATH -x TMPDIR -x OMPI_MCA_orte_tmpdir_base -x OMP_NUM_THREADS \
    -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * 4)); export PATH="'"${DUP_ROOT}"'/numa_${d}/bin:${PATH}"; exec "'"${DUP_ROOT}"'/numa_${d}/bin/hpc_maf_mpi" "$@"' _ \
    "${SMOKE}/jsm1" "${SMOKE}/out_1n.hal" "${SMOKE}/out_1n.maf.gz" \
    --maxCores 4 --refGenome spA --noAncestors --outType norm --chunkSize 50000 --batchCount 4

HOSTFILE_4="${SMOKE}/hosts_4ppn.txt"
awk '{print $1 " slots=4"}' "${OUTROOT}/nodes.txt" > "${HOSTFILE_4}"
mpirun --hostfile "${HOSTFILE_4}" --oversubscribe --bind-to none -np "${MN_MAF_NP}" \
    -x PATH -x LD_LIBRARY_PATH -x TMPDIR -x OMPI_MCA_orte_tmpdir_base -x OMP_NUM_THREADS \
    -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
    bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * 4)); export PATH="'"${DUP_ROOT}"'/numa_${d}/bin:${PATH}"; exec "'"${DUP_ROOT}"'/numa_${d}/bin/hpc_maf_mpi" "$@"' _ \
    "${SMOKE}/jsm2" "${SMOKE}/out_mn.hal" "${SMOKE}/out_mn.maf.gz" \
    --maxCores "${MN_MAF_NP}" --refGenome spA --noAncestors --outType norm --chunkSize 50000 --batchCount 4

SHA_HAL_1N=$(sha256sum "${SMOKE}/out_1n.hal" | awk '{print $1}')
SHA_HAL_MN=$(sha256sum "${SMOKE}/out_mn.hal" | awk '{print $1}')
SHA_MAF_1N=$(sha256sum "${SMOKE}/out_1n.maf.gz" | awk '{print $1}')
SHA_MAF_MN=$(sha256sum "${SMOKE}/out_mn.maf.gz" | awk '{print $1}')
echo "  1N HAL SHA-256 : ${SHA_HAL_1N}"
echo "  ${N_NODES}N HAL SHA-256 : ${SHA_HAL_MN} (exact=$([ "${SHA_HAL_1N}" = "${SHA_HAL_MN}" ] && echo true || echo false))"
echo "  1N MAF SHA-256 : ${SHA_MAF_1N}"
echo "  ${N_NODES}N MAF SHA-256 : ${SHA_MAF_MN} (exact=$([ "${SHA_MAF_1N}" = "${SHA_MAF_MN}" ] && echo true || echo false))"
echo "  ${N_NODES}N ShardDir    : $(ls -la "${SMOKE}/shards_mn" 2>/dev/null | wc -l) entries | manifest=$(test -s "${SMOKE}/shards_mn/manifest.json" && echo OK || echo MISSING)"
grep -E 'Dist-BAR|team=|resume|shardSubtrees|Completed|Finished' "${SMOKE}/mn_align_part1.log" "${SMOKE}/mn_align_part2.log" | tail -n 30 || true

test "${SHA_HAL_1N}" = "${SHA_HAL_MN}"
test "${SHA_MAF_1N}" = "${SHA_MAF_MN}"
test -s "${SMOKE}/shards_mn/manifest.json"

rm -rf "${SMOKE}"
echo "=== [${N_NODES}-NODE PROBE + END-TO-END BIT-EXACT + SHARD + RESUME PASSED] $(date -Is) ==="
