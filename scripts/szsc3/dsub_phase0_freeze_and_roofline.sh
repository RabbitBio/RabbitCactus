#!/bin/bash
#DSUB -n hpc_rt_p0_prof
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Phase 0 Part A:
#   1. Hardware Roofline microbenchmark on ARMv9 hip12 (SVE width, 1x/2x/4x/8x FP64 FMA pipes & latency,
#      L1/L2/local-DDR/local-HBM/remote-DDR pointer-chase latency & STREAM Triad bandwidth, perf PMU check).
#   2. Generate & permanently freeze exact birds10 Anc6 (geoFor1 + taeGut2 + 3 outgroups ficAlb2/aquChr2/melUnd1)
#      profiling fixture via unmodified Round-2 opt_v11_592c binaries (RC_MPI_STOP_AFTER_ANC=1, RC_CHAL_TIMING=1),
#      while sampling live hpc_cons VmRSS/numa_maps and profiling standalone CHAL build/save (/dev/shm vs /home/share).

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
OUTROOT="${BASE_DIR}/runs/phase0_prof"
FIXTURE_DIR="${BASE_DIR}/prof_fixtures/anc6"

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

mkdir -p "${OUTROOT}/work" "${FIXTURE_DIR}"
JOB_TAG="${CCS_JOB_ID:-$$}"
CONSOLE_LOG="${OUTROOT}/console_partA_${JOB_TAG}.log"
exec > >(tee "${CONSOLE_LOG}") 2>&1

echo "========================================================================"
echo "[Phase 0 Part A | Roofline + Anc6 Fixture Freeze + Dist-BAR/CHAL Profile]"
echo "Start  : $(date -Is)"
echo "Host   : $(hostname) | JobID=${JOB_TAG}"
echo "Paranoid: $(cat /proc/sys/kernel/perf_event_paranoid 2>/dev/null || echo N/A)"
echo "========================================================================"

# ----------------------------------------------------------------------------
# 1. Hardware Roofline Microbenchmark & Perf PMU Capability Probe (~25s)
# ----------------------------------------------------------------------------
ROOF_SRC="/dev/shm/p0_roof_${JOB_TAG}.c"
ROOF_BIN="/dev/shm/p0_roof_${JOB_TAG}"
cat > "${ROOF_SRC}" <<'EOF'
#define _GNU_SOURCE
#include <arm_sve.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>

#ifndef MPOL_BIND
#define MPOL_BIND 2
#endif
#ifndef MPOL_MF_STRICT
#define MPOL_MF_STRICT (1u << 0)
#endif
#ifndef MPOL_MF_MOVE
#define MPOL_MF_MOVE (1u << 1)
#endif

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void *alloc_on_node(size_t bytes, int node, int hugetlb) {
    int flags = MAP_PRIVATE | MAP_ANONYMOUS | (hugetlb ? MAP_HUGETLB : 0);
    void *p = mmap(NULL, bytes, PROT_READ | PROT_WRITE, flags, -1, 0);
    if (p == MAP_FAILED && hugetlb) {
        p = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    }
    if (p == MAP_FAILED) return NULL;
    unsigned long mask = 1UL << node;
    if (syscall(SYS_mbind, p, bytes, MPOL_BIND, &mask, 64UL, MPOL_MF_MOVE | MPOL_MF_STRICT) != 0) {
        munmap(p, bytes);
        return NULL;
    }
    memset(p, 0, bytes);
    return p;
}

__attribute__((noinline))
static double bench_fma(int accs, int64_t iters) {
    svbool_t pg = svptrue_b64();
    svfloat64_t a = svdup_n_f64(1.0000001), b = svdup_n_f64(0.9999999);
    svfloat64_t c0 = svdup_n_f64(1.0), c1 = svdup_n_f64(2.0), c2 = svdup_n_f64(3.0), c3 = svdup_n_f64(4.0);
    svfloat64_t c4 = svdup_n_f64(5.0), c5 = svdup_n_f64(6.0), c6 = svdup_n_f64(7.0), c7 = svdup_n_f64(8.0);
    double t0 = now_s();
    if (accs == 1) {
        for (int64_t i = 0; i < iters; i++) c0 = svmla_f64_x(pg, c0, a, b);
    } else if (accs == 2) {
        for (int64_t i = 0; i < iters; i++) {
            c0 = svmla_f64_x(pg, c0, a, b);
            c1 = svmla_f64_x(pg, c1, a, b);
        }
    } else if (accs == 4) {
        for (int64_t i = 0; i < iters; i++) {
            c0 = svmla_f64_x(pg, c0, a, b);
            c1 = svmla_f64_x(pg, c1, a, b);
            c2 = svmla_f64_x(pg, c2, a, b);
            c3 = svmla_f64_x(pg, c3, a, b);
        }
    } else {
        for (int64_t i = 0; i < iters; i++) {
            c0 = svmla_f64_x(pg, c0, a, b);
            c1 = svmla_f64_x(pg, c1, a, b);
            c2 = svmla_f64_x(pg, c2, a, b);
            c3 = svmla_f64_x(pg, c3, a, b);
            c4 = svmla_f64_x(pg, c4, a, b);
            c5 = svmla_f64_x(pg, c5, a, b);
            c6 = svmla_f64_x(pg, c6, a, b);
            c7 = svmla_f64_x(pg, c7, a, b);
        }
    }
    double dt = now_s() - t0;
    volatile double sink = svaddv_f64(pg, svadd_f64_x(pg, svadd_f64_x(pg, c0, c1), svadd_f64_x(pg, svadd_f64_x(pg, c2, c3), svadd_f64_x(pg, svadd_f64_x(pg, c4, c5), svadd_f64_x(pg, c6, c7)))));
    (void)sink;
    return dt;
}

static double bench_lat(size_t bytes, int node, int hugetlb) {
    size_t n = bytes / sizeof(uint64_t);
    size_t stride = 8; // 64B cache line
    size_t m = n / stride;
    uint64_t *buf = (uint64_t *)alloc_on_node(bytes, node, hugetlb);
    if (!buf) return -1.0;
    // Sattolo random single-cycle permutation over m cache lines
    uint64_t *perm = (uint64_t *)malloc(m * sizeof(uint64_t));
    for (size_t i = 0; i < m; i++) perm[i] = i;
    uint64_t rng = 0x123456789abcdefULL;
    for (size_t i = m - 1; i > 0; i--) {
        rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
        size_t j = (size_t)(rng % i);
        uint64_t tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
    }
    for (size_t i = 0; i < m; i++) {
        buf[perm[i] * stride] = perm[(i + 1) % m] * stride;
    }
    free(perm);
    uint64_t idx = 0;
    const int64_t steps = (bytes <= (1ULL << 20)) ? 20000000LL : 4000000LL;
    double t0 = now_s();
    for (int64_t s = 0; s < steps; s++) idx = buf[idx];
    double dt = now_s() - t0;
    volatile uint64_t sink = idx;
    (void)sink;
    munmap(buf, bytes);
    return (dt * 1e9) / (double)steps;
}

static double bench_triad(size_t bytes, int node, int hugetlb, int nth) {
    size_t n = bytes / sizeof(double);
    double *a = (double *)alloc_on_node(bytes, node, hugetlb);
    double *b = (double *)alloc_on_node(bytes, node, hugetlb);
    double *c = (double *)alloc_on_node(bytes, node, hugetlb);
    if (!a || !b || !c) {
        if (a) munmap(a, bytes);
        if (b) munmap(b, bytes);
        if (c) munmap(c, bytes);
        return -1.0;
    }
    #pragma omp parallel for num_threads(nth) schedule(static)
    for (size_t i = 0; i < n; i++) { b[i] = 1.5; c[i] = 2.5; }
    const double q = 3.0;
    const int reps = 10;
    double best = 1e9;
    for (int r = 0; r < reps; r++) {
        double t0 = now_s();
        #pragma omp parallel for num_threads(nth) schedule(static)
        for (size_t i = 0; i < n; i++) a[i] = b[i] + q * c[i];
        double dt = now_s() - t0;
        if (dt < best) best = dt;
    }
    volatile double sink = a[n / 2];
    (void)sink;
    munmap(a, bytes); munmap(b, bytes); munmap(c, bytes);
    return (3.0 * (double)bytes / 1e9) / best;
}

int main(void) {
    uint64_t vl_b = svcntb(), vl_d = svcntd();
    printf("ROOF_SVE: svcntb=%llu bytes (%llu bits), svcntd=%llu doubles\n",
           (unsigned long long)vl_b, (unsigned long long)(vl_b * 8), (unsigned long long)vl_d);
    const int64_t iters = 100000000LL;
    for (int accs = 1; accs <= 8; accs *= 2) {
        double dt = bench_fma(accs, iters / accs);
        double fmas = (double)iters;
        double gflops = (fmas * (double)vl_d * 2.0) / (dt * 1e9);
        double fma_per_ns = fmas / (dt * 1e9);
        printf("ROOF_FMA_1C: accs=%d  time=%.4fs  GFLOP/s=%.2f  FMA_insns/ns=%.3f  (at 2.0GHz: %.3f FMA/cyc)\n",
               accs, dt, gflops, fma_per_ns, fma_per_ns / 2.0);
    }
    // 37-core aggregate FMA
    double t0 = now_s();
    #pragma omp parallel num_threads(37)
    {
        (void)bench_fma(8, iters / 8);
    }
    double dt37 = now_s() - t0;
    printf("ROOF_FMA_37C: accs=8  time=%.4fs  GFLOP/s=%.2f\n",
           dt37, (37.0 * (double)iters * (double)vl_d * 2.0) / (dt37 * 1e9));

    printf("ROOF_LAT: L1(16KB)=%.2fns  L2(256KB)=%.2fns  LocalDDR_N0(128MB)=%.2fns  LocalHBM_N16_2M(128MB)=%.2fns  RemoteDDR_N1(128MB)=%.2fns  RemoteDDR_N8(128MB)=%.2fns\n",
           bench_lat(16ULL << 10, 0, 0),
           bench_lat(256ULL << 10, 0, 0),
           bench_lat(128ULL << 20, 0, 0),
           bench_lat(128ULL << 20, 16, 1),
           bench_lat(128ULL << 20, 1, 0),
           bench_lat(128ULL << 20, 8, 0));

    printf("ROOF_BW_1C : LocalDDR_N0=%.2f GB/s  LocalHBM_N16_2M=%.2f GB/s  RemoteDDR_N1=%.2f GB/s  RemoteDDR_N8=%.2f GB/s\n",
           bench_triad(128ULL << 20, 0, 0, 1),
           bench_triad(128ULL << 20, 16, 1, 1),
           bench_triad(128ULL << 20, 1, 0, 1),
           bench_triad(128ULL << 20, 8, 0, 1));

    printf("ROOF_BW_37C: LocalDDR_N0=%.2f GB/s  LocalHBM_N16_2M=%.2f GB/s  RemoteDDR_N1=%.2f GB/s  RemoteDDR_N8=%.2f GB/s\n",
           bench_triad(128ULL << 20, 0, 0, 37),
           bench_triad(128ULL << 20, 16, 1, 37),
           bench_triad(128ULL << 20, 1, 0, 37),
           bench_triad(128ULL << 20, 8, 0, 37));
    return 0;
}
EOF
clang -O3 -mcpu=hip12 -fopenmp "${ROOF_SRC}" -o "${ROOF_BIN}"
echo "=== [1] Roofline Microbenchmark (Die 0: CPUs 0-36) ==="
OMP_PROC_BIND=close OMP_PLACES=cores numactl --cpunodebind=0 --membind=0 "${ROOF_BIN}"

echo "=== [2] Perf PMU Probe on Compute Node ==="
perf stat -e cycles:u,instructions:u,L1-dcache-loads:u,L1-dcache-load-misses:u,l2d_cache:u,l2d_cache_refill:u,branch-instructions:u,branch-misses:u \
    numactl --cpunodebind=0 --membind=0 "${ROOF_BIN}" >/dev/null 2>&1 && echo "PERF_STAT_HW=OK" || echo "PERF_STAT_HW=LIMITED"
perf stat -e cycles:u,instructions:u,L1-dcache-load-misses:u,branch-misses:u \
    numactl --cpunodebind=0 --membind=0 bash -c 'for i in $(seq 1 10000); do :; done' 2>&1 | sed 's/^/  /' || true
perf record -F 99 -e cycles:u -o "/dev/shm/p0_test_${JOB_TAG}.perf" -- \
    numactl --cpunodebind=0 --membind=0 "${ROOF_BIN}" >/dev/null 2>&1 && echo "PERF_REC_CYCLES=OK" || {
    perf record -F 99 -e cpu-clock:u -o "/dev/shm/p0_test_${JOB_TAG}.perf" -- \
        numactl --cpunodebind=0 --membind=0 "${ROOF_BIN}" >/dev/null 2>&1 && echo "PERF_REC_CLOCK=OK" || echo "PERF_REC=FAILED"
}
rm -f "${ROOF_SRC}" "${ROOF_BIN}" "/dev/shm/p0_test_${JOB_TAG}.perf"

# ----------------------------------------------------------------------------
# 2. Run Exact birds10 Anc6 (5-species subproblem, RC_MPI_STOP_AFTER_ANC=1)
#    Freeze ancDir + seqs + c2h/fa + sample live numa_maps + capture CHAL timing
# ----------------------------------------------------------------------------
WORK="${OUTROOT}/work"
rm -rf "${WORK:?}/"* "${OUTROOT}/anc6_partial.hal"
SEQFILE="${OUTROOT}/anc6_5sp.seqfile"
cat > "${SEQFILE}" <<EOF
(aquChr2:0.05448638,((ficAlb2:0.0640719,(geoFor1:0.0551672,taeGut2:0.0446712):0.0146035):0.17526352,melUnd1:0.13278138):0.00317845);
geoFor1 ${DATA_DIR}/geoFor1.fa.gz
taeGut2 ${DATA_DIR}/taeGut2.fa.gz
ficAlb2 ${DATA_DIR}/ficAlb2.fa.gz
melUnd1 ${DATA_DIR}/melUnd1.fa.gz
aquChr2 ${DATA_DIR}/aquChr2.fa.gz
EOF

LOCAL_HOST="$(hostname)"
MPI_HF="${WORK}/mpi.hostfile"
echo "${LOCAL_HOST} slots=16" > "${MPI_HF}"

SNAP_SHM="/dev/shm/p0_anc6_snap_${JOB_TAG}"
rm -rf "${SNAP_SHM}"
mkdir -p "${SNAP_SHM}/anc" "${SNAP_SHM}/c2h"
NUMA_LOG="${OUTROOT}/anc6_distbar_numamaps_${JOB_TAG}.log"
: > "${NUMA_LOG}"

# Background watcher:
#   - Hardlinks ancDir inputs as soon as *_primary.paf & *.seqfile appear (0 bytes extra tmpfs!)
#   - Samples VmRSS/VmHWM/Threads + per-NUMA page distribution of live hpc_cons every 5s
#   - Hardlinks .c2h / .c2h.fa / .nw as soon as hpc_cons exits (before hpc_wf_mpi deletes ancDir!)
(
    IN_CAPTURED=0
    C2H_CAPTURED=0
    CONS_PID=""
    CONS_ANC_DIR=""
    T_START=$(date +%s)
    while true; do
        NOW=$(date +%s)
        ELAP=$((NOW - T_START))
        # Find main hpc_cons (not RC_BAR_WORKER_MODE=1 helpers -> pick one with --alignments in cmdline)
        if [ -z "${CONS_PID}" ] || [ ! -d "/proc/${CONS_PID}" ]; then
            if [ -n "${CONS_PID}" ] && [ "${C2H_CAPTURED}" -eq 0 ] && [ -n "${CONS_ANC_DIR}" ] && [ -d "${CONS_ANC_DIR}" ]; then
                for f in "${CONS_ANC_DIR}"/*.c2h "${CONS_ANC_DIR}"/*.c2h.fa "${CONS_ANC_DIR}"/*.nw "${CONS_ANC_DIR}"/*.ref.fa; do
                    [ -f "$f" ] && ln -f "$f" "${SNAP_SHM}/c2h/" 2>/dev/null || cp -f "$f" "${SNAP_SHM}/c2h/" 2>/dev/null || true
                done
                echo "[WATCH +${ELAP}s] Captured c2h outputs after hpc_cons PID=${CONS_PID} exited" >> "${NUMA_LOG}"
                C2H_CAPTURED=1
            fi
            NEW_PID=""
            NEW_ALN=""
            for p in /proc/[0-9]*/cmdline; do
                [ -r "$p" ] || continue
                CMD="$(tr '\0' ' ' 2>/dev/null < "$p" || true)"
                if echo "${CMD}" | grep -qE '(hpc_cons|cactus_consolidated|rabbit-consolidated).*--alignments'; then
                    NEW_PID="$(basename "$(dirname "$p")")"
                    NEW_ALN="$(echo "${CMD}" | awk '{for(i=1;i<=NF;i++) if($i=="--alignments"){print $(i+1); exit}}')"
                    break
                fi
            done
            if [ -n "${NEW_PID}" ]; then
                CONS_PID="${NEW_PID}"
                [ -n "${NEW_ALN}" ] && CONS_ANC_DIR="$(dirname "${NEW_ALN}")"
                echo "[WATCH +${ELAP}s] Attached main hpc_cons PID=${CONS_PID} ancDir=${CONS_ANC_DIR}" >> "${NUMA_LOG}"
                if [ "${IN_CAPTURED}" -eq 0 ] && [ -n "${CONS_ANC_DIR}" ] && [ -d "${CONS_ANC_DIR}" ]; then
                    for f in "${CONS_ANC_DIR}"/*; do
                        [ -f "$f" ] && ln -f "$f" "${SNAP_SHM}/anc/" 2>/dev/null || cp -f "$f" "${SNAP_SHM}/anc/" 2>/dev/null || true
                    done
                    echo "[WATCH +${ELAP}s] Hardlinked ancDir inputs from ${CONS_ANC_DIR}" >> "${NUMA_LOG}"
                    IN_CAPTURED=1
                fi
            fi
        fi

        if [ -n "${CONS_PID}" ] && [ -d "/proc/${CONS_PID}" ]; then
            # Capture .nw too if it appears later
            if [ "${C2H_CAPTURED}" -eq 0 ] && [ -n "${CONS_ANC_DIR}" ]; then
                for f in "${CONS_ANC_DIR}"/*.c2h "${CONS_ANC_DIR}"/*.c2h.fa "${CONS_ANC_DIR}"/*.nw; do
                    [ -f "$f" ] && [ ! -f "${SNAP_SHM}/c2h/$(basename "$f")" ] && ln -f "$f" "${SNAP_SHM}/c2h/" 2>/dev/null || true
                done
            fi
            RSS="$(awk '/VmRSS:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
            HWM="$(awk '/VmHWM:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
            THR="$(awk '/Threads:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
            CPU_ALLOWED="$(awk '/Cpus_allowed_list:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo ?)"
            NUMA_SUM="$(awk '
                {
                    ps = ($0 ~ /kernelpagesize_kB=2048/) ? 2048 : 4;
                    for (i = 1; i <= NF; i++) {
                        if ($i ~ /^N[0-9]+=[0-9]+$/) {
                            split($i, a, "=");
                            nid = substr(a[1], 2) + 0;
                            kb[nid] += a[2] * ps;
                        }
                    }
                }
                END {
                    ddr_tot = 0; hbm_tot = 0; max_ddr = 0; max_nid = -1;
                    for (k in kb) {
                        if (k < 16) {
                            ddr_tot += kb[k];
                            if (kb[k] > max_ddr) { max_ddr = kb[k]; max_nid = k; }
                        } else {
                            hbm_tot += kb[k];
                        }
                    }
                    rem_ddr = ddr_tot - max_ddr;
                    printf("homeN=%d homeDDR=%.2fGiB remDDR=%.2fGiB hbm=%.2fGiB",
                           max_nid, max_ddr/1048576.0, rem_ddr/1048576.0, hbm_tot/1048576.0);
                }
            ' "/proc/${CONS_PID}/numa_maps" 2>/dev/null || echo "numa=N/A")"
            printf "[NUMA +%4ds] PID=%s cpus=%s thr=%s VmRSS=%.2fGiB VmHWM=%.2fGiB %s\n" \
                "${ELAP}" "${CONS_PID}" "${CPU_ALLOWED}" "${THR}" \
                "$(awk "BEGIN{printf \"%.2f\", ${RSS}/1048576.0}")" \
                "$(awk "BEGIN{printf \"%.2f\", ${HWM}/1048576.0}")" \
                "${NUMA_SUM}" >> "${NUMA_LOG}"
        fi
        sleep 5
    done
) &
WATCH_PID=$!
trap 'kill "${WATCH_PID}" 2>/dev/null || true' EXIT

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

echo "=== [3] Running 5-species exact Anc6 (RC_MPI_STOP_AFTER_ANC=1, RC_CHAL_TIMING=1) ==="
T0=$(date +%s)
mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI \
    -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
    -x RC_CONS_TIMING -x RC_CHAL_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
    -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x RC_MPI_STOP_AFTER_ANC -x RC_MPI_KEEP_WORKDIR \
    -x OMPI_MCA_btl_vader_single_copy_mechanism \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy preferred hpc_wf_mpi \
    "${WORK}/js-align" "${SEQFILE}" "${OUTROOT}/anc6_partial.hal" \
    --workDir "${WORK}" --maxCores 592 --consCores 37 \
    --logFile "${OUTROOT}/01_anc6_mpi.log"
T1=$(date +%s)
kill "${WATCH_PID}" 2>/dev/null || true
wait "${WATCH_PID}" 2>/dev/null || true

echo "=== Anc6 MPI Stage Done in $((T1 - T0))s ==="
cat "${OUTROOT}/01_anc6_mpi.log"
echo "=== Live hpc_cons NUMA & RSS Profile ==="
cat "${NUMA_LOG}"

# ----------------------------------------------------------------------------
# 3. Persist Frozen Anc6 Fixture to /home/share (self-contained for all future A/B!)
# ----------------------------------------------------------------------------
echo "=== [4] Freezing Self-Contained Anc6 Fixture to ${FIXTURE_DIR} ==="
rm -rf "${FIXTURE_DIR:?}/"*
mkdir -p "${FIXTURE_DIR}/seqs" "${FIXTURE_DIR}/c2h"
cp -f "${SNAP_SHM}/anc/"* "${FIXTURE_DIR}/" 2>/dev/null || true
cp -f "${SNAP_SHM}/c2h/"* "${FIXTURE_DIR}/c2h/" 2>/dev/null || true

# Copy the masked/unmasked leaf FASTAs referenced in the captured seqfile and rewrite paths
CAPTURED_SF="$(ls "${FIXTURE_DIR}"/*.seqfile 2>/dev/null | head -n 1 || true)"
if [ -n "${CAPTURED_SF}" ]; then
    REWRITTEN_SF="${FIXTURE_DIR}/anc6.seqfile"
    head -n 1 "${CAPTURED_SF}" > "${REWRITTEN_SF}"
    tail -n +2 "${CAPTURED_SF}" | while read -r ev fpath; do
        [ -z "${ev}" ] && continue
        bname="${ev}_$(basename "${fpath}")"
        if [ -f "${fpath}" ]; then
            cp -f "${fpath}" "${FIXTURE_DIR}/seqs/${bname}"
            echo -e "${ev}\t${FIXTURE_DIR}/seqs/${bname}" >> "${REWRITTEN_SF}"
        elif [ -f "${FIXTURE_DIR}/$(basename "${fpath}")" ]; then
            mv -f "${FIXTURE_DIR}/$(basename "${fpath}")" "${FIXTURE_DIR}/seqs/${bname}"
            echo -e "${ev}\t${FIXTURE_DIR}/seqs/${bname}" >> "${REWRITTEN_SF}"
        else
            echo "WARNING: missing sequence file ${fpath} for ${ev}" >&2
            echo -e "${ev}\t${fpath}" >> "${REWRITTEN_SF}"
        fi
    done
    echo "Frozen seqfile:"
    cat "${REWRITTEN_SF}"
fi
ls -lh "${FIXTURE_DIR}" "${FIXTURE_DIR}/seqs" "${FIXTURE_DIR}/c2h"

# ----------------------------------------------------------------------------
# 4. Standalone CHAL Profile: /dev/shm vs /home/share + perf stat/record!
# ----------------------------------------------------------------------------
CHAL_BIN="/home/share/nsls_yinzekun/yzk/rabbit-cactus/bin/rabbit-halAppendCactusSubtree"
[ ! -x "${CHAL_BIN}" ] && CHAL_BIN="/home/share/nsls_yinzekun/yzk/rabbit-cactus/components/chal/rabbit-halAppendCactusSubtree"
C2H_FILE="$(ls "${FIXTURE_DIR}/c2h/"*.c2h 2>/dev/null | head -n 1 || true)"
FA_FILE="$(ls "${FIXTURE_DIR}/c2h/"*.c2h.fa 2>/dev/null | head -n 1 || true)"
if [ -n "${C2H_FILE}" ] && [ -n "${FA_FILE}" ] && [ -x "${CHAL_BIN}" ]; then
    echo "=== [5] Standalone CHAL Profiling (/dev/shm vs /home/share, bin=${CHAL_BIN}) ==="
    ANC_EV="$(basename "${C2H_FILE}" .c2h)"
    NW_FILE="${FIXTURE_DIR}/c2h/anc6.nw"
    echo "(geoFor1:0.0551672,taeGut2:0.0446712)${ANC_EV};" > "${NW_FILE}"
    cp -f "${C2H_FILE}" "/dev/shm/p0_c2h_${JOB_TAG}.c2h"
    cp -f "${FA_FILE}"  "/dev/shm/p0_c2h_${JOB_TAG}.fa"
    ls -lh "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa"

    echo "--- CHAL Case 1: Output to /dev/shm (tmpfs) ---"
    TC0=$(date +%s.%N)
    RC_CHAL_TIMING=1 perf stat -e cycles:u,instructions:u,L1-dcache-loads:u,L1-dcache-load-misses:u,l2d_cache:u,l2d_cache_refill:u,branch-misses:u -- \
        numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa" \
        "${NW_FILE}" "/dev/shm/p0_out_${JOB_TAG}.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 2>&1 || true
    TC1=$(date +%s.%N)
    awk "BEGIN{printf \"CHAL_TMPFS_WALL=%.2fs\n\", ${TC1}-${TC0}}"

    echo "--- CHAL Case 2: Output to /home/share (shared FS) ---"
    TC2=$(date +%s.%N)
    RC_CHAL_TIMING=1 numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa" \
        "${NW_FILE}" "${OUTROOT}/p0_out_${JOB_TAG}.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 2>&1 || true
    TC3=$(date +%s.%N)
    awk "BEGIN{printf \"CHAL_SHAREDFS_WALL=%.2fs\n\", ${TC3}-${TC2}}"

    echo "--- CHAL Perf Record Top-25 Hotspots ---"
    PERF_EV="cycles:u"
    perf record -F 99 -e "${PERF_EV}" -o "/dev/shm/p0_chal_${JOB_TAG}.perf" -- \
        numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa" \
        "${NW_FILE}" "/dev/shm/p0_out2_${JOB_TAG}.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 >/dev/null 2>&1 || true
    if [ ! -s "/dev/shm/p0_chal_${JOB_TAG}.perf" ]; then
        perf record -F 99 -e cpu-clock:u -o "/dev/shm/p0_chal_${JOB_TAG}.perf" -- \
            numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
            "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa" \
            "${NW_FILE}" "/dev/shm/p0_out2_${JOB_TAG}.chal" \
            --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 >/dev/null 2>&1 || true
    fi
    if [ -s "/dev/shm/p0_chal_${JOB_TAG}.perf" ]; then
        perf report --stdio --no-children --percent-limit 0.5 -i "/dev/shm/p0_chal_${JOB_TAG}.perf" 2>/dev/null | head -n 45 || true
    fi
    rm -f "/dev/shm/p0_c2h_${JOB_TAG}.c2h" "/dev/shm/p0_c2h_${JOB_TAG}.fa" \
          "/dev/shm/p0_out_${JOB_TAG}.chal" "/dev/shm/p0_out2_${JOB_TAG}.chal" \
          "/dev/shm/p0_chal_${JOB_TAG}.perf" "${OUTROOT}/p0_out_${JOB_TAG}.chal"
fi

rm -rf "${SNAP_SHM}" "${WORK}" /dev/shm/rc_* 2>/dev/null || true
echo "=== [Phase 0 Part A COMPLETE] $(date -Is) ==="
