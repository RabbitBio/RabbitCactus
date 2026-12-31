#!/usr/bin/env bash
# Build RabbitCactus v11 (standalone + MPI + dropin) for szsc3 ARMv9 (SVE2 + SME)
# Safe to run on login09 (ARMv8.2) — targets compute-node ARMv9 via explicit ISA=armv9 flags.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${SCRIPT_DIR}/env_bisheng_hmpi.sh"

JOBS="${BUILD_JOBS:-32}"
ISA_TARGET="${ISA:-armv9}"

echo "=== RabbitCactus ARMv9 Build on $(hostname) ==="
echo "REPO_ROOT : ${REPO_ROOT}"
echo "CC        : ${CC} ($("${CC}" --version | head -n 1))"
echo "CXX       : ${CXX}"
echo "MPICXX    : ${MPICXX}"
echo "ISA       : ${ISA_TARGET}"
echo "SIMDE_DIR : ${SIMDE_DIR}"
echo "JOBS      : ${JOBS}"

cd "${REPO_ROOT}"

if [ "${CLEAN_BUILD:-0}" = "1" ]; then
    make clean
fi

# Build standalone engine + all drop-in tools + MPI cluster suite
make -j"${JOBS}" \
    CC="${CC}" \
    CXX="${CXX}" \
    MPICXX="${MPICXX}" \
    ISA="${ISA_TARGET}" \
    SIMDE_DIR="${SIMDE_DIR}" \
    EXTRA_LDFLAGS="${RC_ARMV9_RPATH}" \
    dropin mpi

# Build in-process LASTZ C unit test binary as well
make -C components/lastz \
    CC="${CC}" \
    ISA="${ISA_TARGET}" \
    EXTRA_LDFLAGS="${RC_ARMV9_RPATH}" \
    tests/test_p2_inproc_lib

echo ""
echo "=== Verifying built binaries (ldd & ARMv9 SVE2 codegen) ==="
FAIL=0
for b in \
    bin/rabbit-cactus \
    bin/rabbit-cactus-mpi \
    bin/rabbit-cactus-hal2maf-mpi \
    bin/rabbitlastz \
    bin/rabbitlastz-fill \
    bin/rabbit-red \
    bin/rabbit-paffy \
    bin/rabbit-faffy \
    bin/rabbit-consolidated \
    bin/rabbit-cactus-hal2maf \
    bin/rabbit-halStats \
    bin/rabbit-taffy \
    components/lastz/tests/test_p2_inproc_lib
do
    if [ ! -x "${b}" ]; then
        echo "[FAIL] Missing binary: ${b}"
        FAIL=1
        continue
    fi
    MISS="$(ldd "${b}" 2>&1 | grep -c "not found" || true)"
    if [ "${MISS}" -gt 0 ]; then
        echo "[FAIL] Unresolved shared libs in ${b}:"
        ldd "${b}" | grep "not found"
        FAIL=1
    else
        echo "[OK]   ${b} ($(stat -c '%s' "${b}") bytes)"
    fi
done

SVE_BRIDGE="$(objdump -d components/lastz/fast_cli_bridge.o 2>/dev/null | grep -cE '\bz[0-9]+\.' || true)"
SVE_GAP="$(objdump -d components/lastz/lz_glue/gapped_extend.o 2>/dev/null | grep -cE '\bz[0-9]+\.' || true)"
echo "SVE/SVE2 vector instructions: fast_cli_bridge.o=${SVE_BRIDGE}, gapped_extend.o=${SVE_GAP}"

if [ "${FAIL}" -ne 0 ]; then
    echo "=== BUILD VERIFICATION FAILED ==="
    exit 1
fi
echo "=== RabbitCactus ARMv9 BUILD & LDD VERIFICATION PASSED ==="
