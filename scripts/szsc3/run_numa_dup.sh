#!/usr/bin/env bash
# run_numa_dup.sh — Strict per-NUMA launcher for numa-duplication replicas (standalone or MPI).
#
# Usage:
#   # Explicit NUMA die (0..15):
#   run_numa_dup.sh --dup-root <dir> --numa <0..15> <app_name> [args...]
#
#   # Inside mpirun -np 16 (auto-maps OMPI_COMM_WORLD_LOCAL_RANK -> NUMA die 0..15):
#   mpirun --bind-to none -np 16 run_numa_dup.sh --dup-root <dir> --numa auto <app_name> [args...]
#
# Memory policy:
#   Always executes:
#     PATH="<dup_root>/numa_<i>/bin:$PATH" numactl --cpunodebind=<i> --membind=<i> <dup_root>/numa_<i>/bin/<app> ...
#   so code pages (.text/.so) and regular data fault strictly in local DDR Node i.
#   When LASTZ_HBM_NODE=auto is set in the environment, the app's internal 2MB HugeTLB allocator
#   binds hot CSR buffers to paired HBM Node i+16 while preserving --membind=<i> for DDR.

set -euo pipefail

DUP_ROOT="${NUMA_DUP_ROOT:-./noshared_libraries}"
NUMA_ID="auto"
NUM_NUMA="${NUMA_DUP_COUNT:-16}"
MEM_POLICY="${NUMA_DUP_MEM_POLICY:-bind}"

while [ $# -gt 0 ]; do
    case "$1" in
        --dup-root)   DUP_ROOT="$2"; shift 2 ;;
        --numa)       NUMA_ID="$2"; shift 2 ;;
        --num-numa)   NUM_NUMA="$2"; shift 2 ;;
        --mem-policy) MEM_POLICY="$2"; shift 2 ;;
        --)           shift; break ;;
        *)            break ;;
    esac
done

if [ $# -lt 1 ]; then
    echo "Usage: $0 [--dup-root <dir>] [--numa <id|auto>] <app_name> [args...]" >&2
    exit 2
fi

APP_NAME="$1"
shift

if [ "${NUMA_ID}" = "auto" ]; then
    LOCAL_RANK="${OMPI_COMM_WORLD_LOCAL_RANK:-${PMI_LOCAL_RANK:-${SLURM_LOCALID:-0}}}"
    NUMA_ID=$((LOCAL_RANK % NUM_NUMA))
fi

ABS_DUP_ROOT="$(readlink -f "${DUP_ROOT}")"
NUMA_BIN_DIR="${ABS_DUP_ROOT}/numa_${NUMA_ID}/bin"
NUMA_LIB_DIR="${ABS_DUP_ROOT}/numa_${NUMA_ID}/lib"
APP_PATH="${NUMA_BIN_DIR}/${APP_NAME}"

if [ ! -x "${APP_PATH}" ]; then
    echo "Error: Replica executable not found or not executable: ${APP_PATH}" >&2
    exit 1
fi

# Do NOT prepend NUMA_LIB_DIR to LD_LIBRARY_PATH before `numactl`: otherwise `numactl` itself
# would fault numa_${NUMA_ID}/lib/libc.so.6 on the parent shell's NUMA node before --membind takes effect!
# The patchelf-rewritten DT_NEEDED + DT_RPATH already resolves 100% of libs strictly from NUMA_LIB_DIR.
export PATH="${NUMA_BIN_DIR}:${PATH}"

# Always pin strictly to the target NUMA die's 37 compute cores (38*i .. 38*i+36),
# excluding the 38th OS housekeeping core (38*i+37) on ALL nodes (head + remote drun nodes).
if [ "${NUMA_ID}" -lt 16 ]; then
    C0=$((NUMA_ID * 38))
    C1=$((C0 + 36))
    taskset -pc "${C0}-${C1}" $$ >/dev/null 2>&1 || true
fi

if [ "${MEM_POLICY}" = "preferred" ]; then
    exec numactl --cpunodebind="${NUMA_ID}" --preferred="${NUMA_ID}" "${APP_PATH}" "$@"
else
    exec numactl --cpunodebind="${NUMA_ID}" --membind="${NUMA_ID}" "${APP_PATH}" "$@"
fi
