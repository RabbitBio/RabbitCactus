#!/bin/bash
#DSUB -n hpc_rt_numa_dup
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=608;mem=512000MB

# Full-node (16 compute NUMA dies x 37 cores = 592C + 16 paired HBM dies) A/B scaling benchmark
# comparing Shared Binary/Libs vs NUMA-Duplication (DDR & paired HBM HugeTLB).
# Submit interactively via: dsub -I -s /home/share/nsls_yinzekun/yzk/hpc_rt_numadup/scripts/dsub_numa_dup_ab.sh

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
SHARED_BIN="${SHARED_BIN:-${BASE_DIR}/src_bin/hpc_align}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
DATA_SRC="${DATA_SRC:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/v6_microbench}"
LOG_DIR="${BASE_DIR}/logs"
mkdir -p "${LOG_DIR}"

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

export RLZ_HPC_AI=0
export OMP_NUM_THREADS=37
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE
export OMP_SCHEDULE="dynamic,2"
export OMPI_MCA_btl_vader_single_copy_mechanism=none

JOB_TAG="${CCS_JOB_ID:-$$}"
LOG_FILE="${LOG_DIR}/ab_bench_${JOB_TAG}.log"
exec > >(tee "${LOG_FILE}") 2>&1

SHM_ROOT="/dev/shm/hpc_rt_nd_${JOB_TAG}"
cleanup() {
    rm -rf "${SHM_ROOT}" 2>/dev/null || true
}
trap cleanup EXIT

echo "========================================================================"
echo "[HPC-RT NUMA-Duplication 16-NUMA A/B Benchmark]"
echo "Date   : $(date -Is)"
echo "Host   : $(hostname)"
echo "JobID  : ${JOB_TAG}"
echo "Cores  : $(nproc --all) total | Initial shell affinity: $(taskset -pc $$)"
grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status || true
# Under Donau interactive (dsub -I), the login shell often lands on the 16 OS cores (37,75,...,607).
# Restore the standard 592 compute-core affinity mask (37 compute cores per NUMA die 0..15) so
# `numactl --cpunodebind=$i --membind=$i` binds all 37 compute cores cleanly without touching OS cores.
COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
if taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1; then
    echo "Compute: widened shell affinity to 592 compute cores (37C x 16 NUMA dies)"
fi
echo "Node0  : $(numactl --cpunodebind=0 bash -c 'taskset -pc $$' 2>&1 || true)"
echo "Node15 : $(numactl --cpunodebind=15 bash -c 'taskset -pc $$' 2>&1 || true)"
echo "Base   : ${BASE_DIR}"
echo "Log    : ${LOG_FILE}"
echo "========================================================================"

echo ""
echo "--- Compute NUMA topology (Nodes 0..15) ---"
numactl --hardware | grep -E '^(available:|node ([0-9]|1[0-5]) cpus:|node (0|15|16|31) size:)'

snapshot_hbm_hugepages() {
    local total_free=0
    local total_res=0
    local line=""
    for n in $(seq 16 31); do
        local f
        f="$(awk '/HugePages_Free:/{print $4}' "/sys/devices/system/node/node${n}/meminfo" 2>/dev/null || echo 0)"
        local t
        t="$(awk '/HugePages_Total:/{print $4}' "/sys/devices/system/node/node${n}/meminfo" 2>/dev/null || echo 0)"
        total_free=$((total_free + f))
        total_res=$((total_res + t))
        line="${line} n${n}:${f}/${t}"
    done
    echo "${total_free} ${total_res} |${line}"
}

HBM_INIT_STR="$(snapshot_hbm_hugepages)"
HBM_INIT_FREE="$(awk '{print $1}' <<< "${HBM_INIT_STR}")"
echo ""
echo "--- Initial HBM HugePages (Nodes 16..31 free/total) ---"
echo "HBM_INIT: ${HBM_INIT_STR}"

# Stage real avian microbench FASTA pair into /dev/shm (eliminates shared FS jitter)
mkdir -p "${SHM_ROOT}/in" "${SHM_ROOT}/out" "${SHM_ROOT}/times"
cp "${DATA_SRC}/galGal6_0.fa" "${SHM_ROOT}/in/t.fa"
cp "${DATA_SRC}/cotJap2_0.fa" "${SHM_ROOT}/in/q.fa"
GOLD_SHA="ca27b4cb34bac799ef1461852978c58a8517723298b4f24f8eb92c9e3cc8d4c5"
LZ_ARGS=(
    "${SHM_ROOT}/in/t.fa[multiple][nameparse=darkspace]"
    "${SHM_ROOT}/in/q.fa[nameparse=darkspace]"
    --format=paf:wfmash --step=48 --ambiguous=iupac,100,100
    --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000 -t 37
)

echo ""
echo "--- Input staged in ${SHM_ROOT}/in ---"
ls -lh "${SHM_ROOT}/in"

# Quick warmup on Die 0 so shared binary & system .so pages sit in Node 0 page cache (realistic Linux default)
echo ""
echo "--- Warmup (Die 0, shared path, populating Node 0 page cache) ---"
numactl --cpunodebind=0 --membind=0 "${SHARED_BIN}" "${LZ_ARGS[@]}" --output="${SHM_ROOT}/out/warm.paf"
WARM_SHA="$(sha256sum "${SHM_ROOT}/out/warm.paf" | awk '{print $1}')"
echo "Warmup SHA-256: ${WARM_SHA} (match=$([ "${WARM_SHA}" = "${GOLD_SHA}" ] && echo PASS || echo FAIL))"
test "${WARM_SHA}" = "${GOLD_SHA}"
rm -f "${SHM_ROOT}/out/warm.paf"

RESULTS_TSV="${LOG_DIR}/ab_summary_${JOB_TAG}.tsv"
echo -e "mode\tdies\tcores\tbatch_wall_s\tavg_task_s\tmin_task_s\tmax_task_s\tthroughput_tasks_per_min\tbatch_eff_pct\ttask_eff_pct\tsha_ok\thbm_leak_pages" > "${RESULTS_TSV}"

declare -A BASE_T1_BATCH=()
declare -A BASE_T1_AVG=()

run_scale_point() {
    local mode="$1"   # shared_ddr | numadup_ddr | numadup_hbm
    local ndies="$2"  # 1 | 4 | 8 | 16
    local cores=$((ndies * 37))

    rm -f "${SHM_ROOT}/out/"*.paf "${SHM_ROOT}/times/"*.txt "${SHM_ROOT}/times/"*.numa_maps

    local hbm_before
    hbm_before="$(awk '{print $1}' <<< "$(snapshot_hbm_hugepages)")"

    local t_batch_start t_batch_end
    t_batch_start="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"

    local -a pids=()
    local -a task_pids=()
    for ((d = 0; d < ndies; d++)); do
        (
            local t0 t1
            t0="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"
            if [ "${mode}" = "shared_ddr" ]; then
                LASTZ_HBM_NODE=off \
                    numactl --cpunodebind="${d}" --membind="${d}" \
                    "${SHARED_BIN}" "${LZ_ARGS[@]}" --output="${SHM_ROOT}/out/die_${d}.paf" &
                local cpid=$!
            elif [ "${mode}" = "numadup_ddr" ]; then
                LASTZ_HBM_NODE=off \
                    PATH="${DUP_ROOT}/numa_${d}/bin:${PATH}" \
                    numactl --cpunodebind="${d}" --membind="${d}" \
                    "${DUP_ROOT}/numa_${d}/bin/hpc_align" "${LZ_ARGS[@]}" --output="${SHM_ROOT}/out/die_${d}.paf" &
                local cpid=$!
            elif [ "${mode}" = "numadup_hbm" ]; then
                LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr \
                    PATH="${DUP_ROOT}/numa_${d}/bin:${PATH}" \
                    numactl --cpunodebind="${d}" --membind="${d}" \
                    "${DUP_ROOT}/numa_${d}/bin/hpc_align" "${LZ_ARGS[@]}" --output="${SHM_ROOT}/out/die_${d}.paf" &
                local cpid=$!
            fi

            # Sample /proc/<pid>/numa_maps on Die 15 (at K=16) after 2s to prove kernel-level page placement
            if [ "${ndies}" -eq 16 ] && { [ "${d}" -eq 0 ] || [ "${d}" -eq 15 ]; }; then
                (
                    sleep 2
                    if [ -r "/proc/${cpid}/numa_maps" ]; then
                        grep -E 'hpc_align|libomp|libc\.so|libm\.so|anon_hugepage|kernelpagesize_kB=2048' "/proc/${cpid}/numa_maps" \
                            > "${SHM_ROOT}/times/${mode}_die${d}.numa_maps" 2>/dev/null || true
                    fi
                ) &
            fi

            wait "${cpid}"
            t1="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"
            python3 -c "print(f'{${t1} - ${t0}:.4f}')" > "${SHM_ROOT}/times/die_${d}.txt"
        ) &
        pids+=("$!")
    done

    local rc=0
    for p in "${pids[@]}"; do
        if ! wait "${p}"; then rc=1; fi
    done
    if [ "${rc}" -ne 0 ]; then
        echo "ERROR: One or more tasks failed in mode=${mode} ndies=${ndies}" >&2
        exit 1
    fi

    t_batch_end="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"

    # Verify SHA-256 on ALL dies
    local sha_bad=0
    for ((d = 0; d < ndies; d++)); do
        local s
        s="$(sha256sum "${SHM_ROOT}/out/die_${d}.paf" | awk '{print $1}')"
        if [ "${s}" != "${GOLD_SHA}" ]; then
            echo "ERROR: SHA mismatch mode=${mode} die=${d}: ${s} != ${GOLD_SHA}" >&2
            sha_bad=$((sha_bad + 1))
        fi
    done

    local hbm_after_str hbm_after hbm_leak
    hbm_after_str="$(snapshot_hbm_hugepages)"
    hbm_after="$(awk '{print $1}' <<< "${hbm_after_str}")"
    hbm_leak=$((hbm_before - hbm_after))

    # Compute exact summary statistics
    local stats
    stats="$(python3 - "${SHM_ROOT}/times" "${ndies}" "${t_batch_start}" "${t_batch_end}" \
        "${BASE_T1_BATCH[$mode]:-0}" "${BASE_T1_AVG[$mode]:-0}" <<'PYEOF'
import os, sys
tdir, ndies = sys.argv[1], int(sys.argv[2])
tb = float(sys.argv[4]) - float(sys.argv[3])
t1_b, t1_a = float(sys.argv[5]), float(sys.argv[6])
vals = [float(open(os.path.join(tdir, f"die_{d}.txt")).read().strip()) for d in range(ndies)]
avg_t = sum(vals) / len(vals)
min_t = min(vals)
max_t = max(vals)
tput = ndies * 60.0 / tb
if t1_b <= 0.0:
    t1_b = tb
if t1_a <= 0.0:
    t1_a = avg_t
beff = 100.0 * t1_b / tb
teff = 100.0 * t1_a / avg_t
print(f"{tb:.3f} {avg_t:.3f} {min_t:.3f} {max_t:.3f} {tput:.2f} {beff:.2f} {teff:.2f}")
PYEOF
    )"
    read -r batch_s avg_s min_s max_s tput beff teff <<< "${stats}"

    if [ "${ndies}" -eq 1 ]; then
        BASE_T1_BATCH["${mode}"]="${batch_s}"
        BASE_T1_AVG["${mode}"]="${avg_s}"
    fi

    local sha_ok="PASS(${ndies}/${ndies})"
    if [ "${sha_bad}" -ne 0 ]; then sha_ok="FAIL(${sha_bad})"; fi

    printf "[%-11s | %2d Die | %3dC] batch=%6.3fs  avg=%6.3fs (min=%6.3f max=%6.3f)  tput=%6.2f tasks/min  batch_eff=%6.2f%%  task_eff=%6.2f%%  SHA=%s  HBM_leak=%d\n" \
        "${mode}" "${ndies}" "${cores}" "${batch_s}" "${avg_s}" "${min_s}" "${max_s}" "${tput}" "${beff}" "${teff}" "${sha_ok}" "${hbm_leak}"

    echo -e "${mode}\t${ndies}\t${cores}\t${batch_s}\t${avg_s}\t${min_s}\t${max_s}\t${tput}\t${beff}\t${teff}\t${sha_ok}\t${hbm_leak}" >> "${RESULTS_TSV}"

    # Print /proc/<pid>/numa_maps proof for K=16 (code, libs & HBM hugepages)
    if [ "${ndies}" -eq 16 ]; then
        echo "  --- Kernel /proc/<pid>/numa_maps proof (${mode}, K=16) ---"
        for sd in 0 15; do
            if [ -s "${SHM_ROOT}/times/${mode}_die${sd}.numa_maps" ]; then
                echo "  [Die ${sd}]"
                grep -E 'mapped=|anon_hugepage|kernelpagesize_kB=2048' "${SHM_ROOT}/times/${mode}_die${sd}.numa_maps" \
                    | head -n 16 | sed 's/^/    /' || true
            fi
        done
    fi

    test "${sha_bad}" -eq 0
}

echo ""
echo "========================================================================"
echo "=== [Part 1] Weak-Scaling A/B: 1 Die -> 4 Die -> 8 Die -> 16 Die (592C) ==="
echo "========================================================================"
MODES_LIST="${MODES_LIST:-shared_ddr numadup_ddr numadup_hbm}"
SCALES_LIST="${SCALES_LIST:-1 4 8 16}"
for mode in ${MODES_LIST}; do
    echo ""
    echo ">>> Mode: ${mode} <<<"
    for ndies in ${SCALES_LIST}; do
        run_scale_point "${mode}" "${ndies}"
    done
done

echo ""
echo "========================================================================"
echo "=== [Part 2] Multi-Binary MPI (16 Ranks x 16 NUMA Dies) Workflow Check ==="
echo "========================================================================"
MPI_WORK="${SHM_ROOT}/mpi_smoke"
mkdir -p "${MPI_WORK}/in" "${MPI_WORK}/out"
python3 - "${MPI_WORK}/in" <<'PYEOF'
import os, random, sys
out = sys.argv[1]
rng = random.Random(20261225)
bases = "ACGT"
root = "".join(rng.choice(bases) for _ in range(120000))
def mutate(seq, rate, seed):
    r = random.Random(seed)
    arr = list(seq)
    for i in range(len(arr)):
        if r.random() < rate:
            arr[i] = r.choice("ACGT")
    return "".join(arr)
anc1 = mutate(root, 0.015, 11)
anc2 = mutate(root, 0.015, 22)
seqs = {
    "spA": mutate(anc1, 0.012, 101),
    "spB": mutate(anc1, 0.012, 102),
    "spC": mutate(anc2, 0.012, 201),
    "spD": mutate(anc2, 0.012, 202),
}
for k, v in seqs.items():
    with open(os.path.join(out, f"{k}.fa"), "w") as f:
        f.write(f">chr1\n")
        for i in range(0, len(v), 80):
            f.write(v[i:i+80] + "\n")
with open(os.path.join(out, "tree.txt"), "w") as f:
    f.write("((spA:0.02,spB:0.02):0.03,(spC:0.02,spD:0.02):0.03);\n")
    for k in seqs:
        f.write(f"{k} {os.path.join(out, k + '.fa')}\n")
PYEOF

# Reference: 1 rank on Die 0 via numa_0 replica
LOCAL_HOST="$(hostname)"
MPI_HF="${SHM_ROOT}/mpi.hostfile"
echo "${LOCAL_HOST} slots=16" > "${MPI_HF}"
T_M0="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"
LASTZ_HBM_NODE=off mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 1 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OMP_PLACES -x LASTZ_HBM_NODE -x OMPI_MCA_btl_vader_single_copy_mechanism \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto hpc_wf_mpi \
    "${MPI_WORK}/js1" "${MPI_WORK}/in/tree.txt" "${MPI_WORK}/out/ref1.hal" \
    --workDir "${MPI_WORK}/w1" --maxCores 37 --consCores 37 --validate
T_M1="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"

# 16 ranks across all 16 NUMA dies (each rank launches from numa_$i/bin/hpc_wf_mpi -> numa_$i/bin/{lastz,paffy,faffy,cactus_consolidated})
LASTZ_HBM_NODE=off RC_MPI_SUB_WORKERS=1 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OMP_PLACES -x LASTZ_HBM_NODE -x RC_MPI_SUB_WORKERS -x OMPI_MCA_btl_vader_single_copy_mechanism \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto hpc_wf_mpi \
    "${MPI_WORK}/js16" "${MPI_WORK}/in/tree.txt" "${MPI_WORK}/out/mpi16.hal" \
    --workDir "${MPI_WORK}/w16" --maxCores 592 --consCores 37 --validate
T_M2="$(python3 -c 'import time; print(f"{time.monotonic():.6f}")')"

LASTZ_HBM_NODE=off mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x OMP_WAIT_POLICY -x OMP_PROC_BIND -x OMP_PLACES -x OMPI_MCA_btl_vader_single_copy_mechanism \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto hpc_maf_mpi \
    "${MPI_WORK}/jsmaf" "${MPI_WORK}/out/mpi16.hal" "${MPI_WORK}/out/mpi16.maf.gz" \
    --maxCores 592 --refGenome spA --noAncestors --outType norm --chunkSize 50000 --batchCount 4

SHA_HAL1="$(sha256sum "${MPI_WORK}/out/ref1.hal" | awk '{print $1}')"
SHA_HAL16="$(sha256sum "${MPI_WORK}/out/mpi16.hal" | awk '{print $1}')"
MAF_BYTES="$(stat -c '%s' "${MPI_WORK}/out/mpi16.maf.gz")"
echo "MPI 1-rank (Die 0)  HAL SHA-256 : ${SHA_HAL1} ($(python3 -c "print(f'{${T_M1}-${T_M0}:.2f}s')"))"
echo "MPI 16-rank (16Die) HAL SHA-256 : ${SHA_HAL16} ($(python3 -c "print(f'{${T_M2}-${T_M1}:.2f}s')"))"
echo "MPI 16-rank == 1-rank EXACT     : $([ "${SHA_HAL1}" = "${SHA_HAL16}" ] && echo PASS || echo FAIL)"
echo "MPI 16-rank MAF.gz bytes        : ${MAF_BYTES}"
test "${SHA_HAL1}" = "${SHA_HAL16}"
test "${MAF_BYTES}" -gt 100

echo ""
echo "========================================================================"
echo "=== [Final HBM HugePages Leak Check & Summary Table] ==="
echo "========================================================================"
HBM_FINAL_STR="$(snapshot_hbm_hugepages)"
HBM_FINAL_FREE="$(awk '{print $1}' <<< "${HBM_FINAL_STR}")"
HBM_TOTAL_LEAK=$((HBM_INIT_FREE - HBM_FINAL_FREE))
echo "HBM_INIT  : ${HBM_INIT_STR}"
echo "HBM_FINAL : ${HBM_FINAL_STR}"
echo "HBM_LEAK  : ${HBM_TOTAL_LEAK} pages (expected 0)"
test "${HBM_TOTAL_LEAK}" -eq 0

echo ""
echo "--- Summary TSV (${RESULTS_TSV}) ---"
column -t -s $'\t' "${RESULTS_TSV}" || cat "${RESULTS_TSV}"
echo ""
echo "=== [ALL VERIFICATIONS & 16-NUMA A/B BENCHMARKS PASSED] $(date -Is) ==="
