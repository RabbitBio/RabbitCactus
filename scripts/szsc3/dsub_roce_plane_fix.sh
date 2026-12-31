#!/bin/bash
#DSUB -n hpc_rt_roce_fix
#DSUB -q q_hpcapp
#DSUB -N 2
#DSUB -rpn 1
#DSUB -R cpu=16;mem=16000MB
set -eu

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0
HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"

JOB_TAG="${CCS_JOB_ID:-$$}"
OUT="/home/share/nsls_yinzekun/yzk/hpc_rt_numadup/runs/roce_fix_${JOB_TAG}"
mkdir -p "${OUT}"
awk '{print $1}' "${CCS_ALLOC_FILE}" | grep -v '^$' | awk '!seen[$0]++' > "${OUT}/nodes.txt"
awk '{print $1 " slots=16"}' "${OUT}/nodes.txt" > "${OUT}/hf16.txt"
awk '{print $1 " slots=1"}' "${OUT}/nodes.txt" > "${OUT}/hf1.txt"
echo "Nodes: $(tr '\n' ' ' < "${OUT}/nodes.txt")"

export OMPI_MCA_btl_vader_single_copy_mechanism=none
export TMPDIR="/dev/shm/roce_fix_${JOB_TAG}"
export OMPI_MCA_orte_tmpdir_base="${TMPDIR}"
mkdir -p "${TMPDIR}"

echo "=== [1] All 8 roceroh0..7 GIDs & NUMA topology on BOTH nodes ==="
mpirun --hostfile "${OUT}/hf1.txt" --oversubscribe --bind-to none -np 2 \
    -x PATH -x LD_LIBRARY_PATH -x UCX_TLS="posix,sysv,self,tcp" \
    bash -c '
        echo "--- Host: $(hostname) ---"
        for d in /sys/class/infiniband/roceroh*; do
            n=$(basename "$d")
            numa=$(cat "$d/device/numa_node" 2>/dev/null || echo "?")
            gid1=$(ibv_devinfo -v -d "$n" 2>/dev/null | awk "/GID\[  1\]/{print \$3; exit}")
            echo "  $n: numa_node=$numa gid1=$gid1"
        done
        ip -o -4 addr show | grep -E "roh[0-7]" || true
    '

echo "=== [2] Check HUCX subnet/reachability/roce env knobs ==="
(ucx_info -f | grep -iE "ROCE_LOCAL_SUBNET|ROCE_SUBNET_PREFIX|UCX_UD_TIMEOUT|UCX_RC_TIMEOUT" || true) | head -n 45 || true

cat > "${OUT}/ping32.c" <<'CEOF'
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
int main(int argc, char **argv) {
    int prov=0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &prov);
    int r=0, w=1;
    MPI_Comm_rank(MPI_COMM_WORLD, &r);
    MPI_Comm_size(MPI_COMM_WORLD, &w);
    char msg[64] = {0};
    MPI_Barrier(MPI_COMM_WORLD);
    if (r == 0) {
        for (int i = 1; i < w; i++) MPI_Send(msg, 64, MPI_BYTE, i, 1, MPI_COMM_WORLD);
        for (int i = 1; i < w; i++) MPI_Recv(msg, 64, MPI_BYTE, i, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    } else {
        MPI_Recv(msg, 64, MPI_BYTE, 0, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Send(msg, 64, MPI_BYTE, 0, 2, MPI_COMM_WORLD);
    }
    int peer = (r + w / 2) % w;
    size_t sz = 4194304;
    char *sb = malloc(sz), *rb = malloc(sz);
    memset(sb, (char)(r+1), sz);
    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();
    for (int it = 0; it < 6; it++) {
        MPI_Request rq[2];
        MPI_Irecv(rb, (int)sz, MPI_BYTE, peer, 10, MPI_COMM_WORLD, &rq[0]);
        MPI_Isend(sb, (int)sz, MPI_BYTE, peer, 10, MPI_COMM_WORLD, &rq[1]);
        MPI_Waitall(2, rq, MPI_STATUSES_IGNORE);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    double dt = MPI_Wtime() - t0;
    if (r == 0) printf("  4MB %dR agg_bi_bw = %.2f GB/s\n", w, ((double)sz * 6.0 * (double)w) / (dt * 1e9));
    double tp = MPI_Wtime();
    while (MPI_Wtime() - tp < 10.0) {
        int f = 0; MPI_Status st;
        MPI_Iprobe(MPI_ANY_SOURCE, 99, MPI_COMM_WORLD, &f, &st);
        usleep(1000);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (r == 0) printf("  PASS 10s idle-probe + barriers (UCX_UD_TIMEOUT=6s)!\n");
    free(sb); free(rb);
    MPI_Finalize();
    return 0;
}
CEOF
mpicc -O2 "${OUT}/ping32.c" -o "${OUT}/ping32"

PLANE_A=$(for d in /sys/class/infiniband/roceroh*; do n=$(basename "$d"); ibv_devinfo -v -d "$n" 2>/dev/null | grep -q "::ffff:1\.74\." && echo "${n}:1"; done | paste -sd,)
PLANE_B=$(for d in /sys/class/infiniband/roceroh*; do n=$(basename "$d"); ibv_devinfo -v -d "$n" 2>/dev/null | grep -q "::ffff:1\.10\." && echo "${n}:1"; done | paste -sd,)
echo "Detected PLANE_A (1.74.x.x): ${PLANE_A}"
echo "Detected PLANE_B (1.10.x.x): ${PLANE_B}"

set +e
echo "--- CASE A: Deliberate cross-plane (roceroh0[1.74] vs roceroh1[1.10], expect ud_ep FAIL in 6s!) ---"
timeout 25 mpirun --hostfile "${OUT}/hf1.txt" --oversubscribe --bind-to none -np 2 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; if [ "$OMPI_COMM_WORLD_RANK" = "0" ]; then export UCX_NET_DEVICES=roceroh0:1; else export UCX_NET_DEVICES=roceroh1:1; fi; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE A exit_code=${PIPESTATUS[0]}"

echo "--- CASE B: PLANE_A only (${PLANE_A}) + rc_fo,ud_verbs (32 ranks, 10s > 6s timeout) ---"
timeout 35 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_NET_DEVICES="${PLANE_A}" -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE B exit_code=${PIPESTATUS[0]}"

echo "--- CASE C: PLANE_A only (${PLANE_A}) + rc_verbs,ud_verbs (32 ranks, 10s > 6s timeout) ---"
timeout 35 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_verbs,ud_verbs" -x UCX_NET_DEVICES="${PLANE_A}" -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE C exit_code=${PIPESTATUS[0]}"

echo "--- CASE D: Per-rank spread across ALL 4 PLANE_A HCAs (simulating 16-NUMA binding!) ---"
timeout 35 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; IFS=, read -ra A <<< "'"${PLANE_A}"'"; export UCX_NET_DEVICES="${A[$((OMPI_COMM_WORLD_LOCAL_RANK % ${#A[@]}))]}"; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE D exit_code=${PIPESTATUS[0]}"

echo "--- CASE E: ALL 8 HCAs WITH UCX_IB_ROCE_LOCAL_SUBNET=y + PREFIX_LEN=auto (32 ranks, 10s > 6s timeout!) ---"
timeout 35 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_IB_ROCE_LOCAL_SUBNET=y -x UCX_IB_ROCE_SUBNET_PREFIX_LEN=auto -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE E exit_code=${PIPESTATUS[0]}"

echo "--- CASE F: Asymmetric HCA preference (R0..15 prefers Plane-A, R16..31 prefers Plane-B) WITH LOCAL_SUBNET=y ---"
timeout 35 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_IB_ROCE_LOCAL_SUBNET=y -x UCX_IB_ROCE_SUBNET_PREFIX_LEN=auto -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; if [ $((OMPI_COMM_WORLD_RANK % 2)) -eq 0 ]; then export UCX_NET_DEVICES="roceroh0:1,roceroh1:1"; else export UCX_NET_DEVICES="roceroh1:1,roceroh0:1"; fi; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE F exit_code=${PIPESTATUS[0]}"

echo "--- CASE G: Per-rank mixed ALL 8 HCAs WITHOUT LOCAL_SUBNET (confirm FAIL reproducing Job 2798645!) ---"
timeout 25 mpirun --hostfile "${OUT}/hf16.txt" --oversubscribe --bind-to none -np 32 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x UCX_TLS="posix,sysv,self,rc_fo,ud_verbs" -x UCX_UD_TIMEOUT=6s \
    bash -c 'mkdir -p "'"${TMPDIR}"'"; d=$((OMPI_COMM_WORLD_LOCAL_RANK % 8)); export UCX_NET_DEVICES="roceroh${d}:1"; exec "'"${OUT}/ping32"'"' 2>&1 | head -n 15
echo "  -> CASE G exit_code=${PIPESTATUS[0]}"
set -e

rm -rf "${OUT}"
echo "=== [ROCE PLANE DIAGNOSTIC COMPLETE] ==="
