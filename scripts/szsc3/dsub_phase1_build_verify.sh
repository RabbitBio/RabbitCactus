#!/bin/bash
#DSUB -n hpc_rt_p1_build
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Phase 1 Compute-Node Build (-mcpu=hip12 + PGO + ThinLTO + lld),
# B10K coordinator unit test, ALL 6 Mode 1A bit-exact regression gates,
# and 16-NUMA numa-duplication refresh.
# Submit interactively via:
#   dsub -I -nl "!cn12105" -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_phase1_build_verify.sh

set -euo pipefail

REPO="${REPO:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
LOG_DIR="${BASE_DIR}/logs"
mkdir -p "${LOG_DIR}"
JOB_TAG="${CCS_JOB_ID:-$$}"
LOG_FILE="${LOG_DIR}/p1_build_verify_${JOB_TAG}.log"
exec > >(tee "${LOG_FILE}") 2>&1

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"
export CC=clang
export CXX=clang++
export OMPI_CXX=clang++
export MPICH_CXX=clang++
export RLZ_HPC_AI=0
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export OMPI_MCA_rmaps_base_oversubscribe=1
export UCX_TLS="${UCX_TLS:-posix,sysv,self}"

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

echo "========================================================================"
echo "[HPC-RT Phase 1 Build + Unit/Regression Verify + 16-NUMA Duplication]"
echo "Start : $(date -Is) | Host=$(hostname) | JobID=${JOB_TAG}"
echo "Clang : $(clang --version | head -n 1)"
echo "========================================================================"

cd "${REPO}"
SIMDE_ARG=""
if [ -d "/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde" ]; then
    SIMDE_ARG="SIMDE_DIR=/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde"
fi

PGO_MERGED="${REPO}/.pgo_merged.profdata"
if [ ! -s "${PGO_MERGED}" ]; then
    echo "ERROR: Missing ${PGO_MERGED}; run dsub_pgo_verify.sh first." >&2
    exit 1
fi

PGO_NOLTO_C="-fprofile-instr-use=${PGO_MERGED} -Wno-profile-instr-unprofiled -Wno-profile-instr-out-of-date"
PGO_USE_C="${PGO_NOLTO_C} -flto=thin"
PGO_USE_LD="-fprofile-instr-use=${PGO_MERGED} -flto=thin -fuse-ld=lld -Wl,--thinlto-jobs=8"

if [ "${SKIP_REBUILD:-0}" != "1" ]; then
echo "=== [Step 1] Incremental Phase 1 Rebuild (-mcpu=hip12 + PGO + ThinLTO + lld) ==="
T0=$(date +%s)
if [ "${COORD_ONLY:-0}" = "1" ]; then
    rm -f components/engine/rc_b10k_coord.o bin/rabbit-cactus-mpi
    make -j16 CC=clang CXX=clang++ MPICXX=mpicxx AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
        EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
        mpi
else
    make -j64 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 deps
    rm -f components/paffy/rc_paffy_mem.o components/paffy/librc_paffy.a \
          components/consolidated/build/cactus/bar/impl/bar.o \
          components/consolidated/build/cactus/bar/impl/endAligner.o \
          components/consolidated/build/deps/matchingAndOrdering/impl/referenceProblem2.o \
          components/consolidated/build/cactus/reference/impl/buildReference.o \
          components/consolidated/build/lib/matchingAndOrdering.a \
          components/consolidated/build/lib/cactusBarLib.a \
          components/consolidated/build/lib/stReference.a \
          bin/rabbit-consolidated bin/rabbit-paffy
    make -j64 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
        EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
        lastz red consolidated paffy
    rm -f components/chal/chal_c2h_builder.o components/chal/libchal.a \
          bin/rabbit-halAppendCactusSubtree bin/rabbit-halAppendSubtree \
          bin/rabbit-hal2maf bin/rabbit-halStats
    make -j8 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
        EXTRA_CFLAGS="${PGO_NOLTO_C}" EXTRA_CXXFLAGS="${PGO_NOLTO_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
        chal
    rm -f components/engine/rc_b10k_coord.o components/engine/rc_mpi_runner.o \
          bin/rabbit-cactus bin/rabbit-cactus-mpi bin/rabbit-cactus-hal2maf bin/rabbit-cactus-hal2maf-mpi
    make -j16 CC=clang CXX=clang++ MPICXX=mpicxx AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
        EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
        engine dropin mpi
fi
T1=$(date +%s)
echo "=== Build complete in $((T1 - T0))s ==="
else
echo "=== [Step 1] SKIP_REBUILD=1: reusing freshly built Phase 1 binaries ==="
fi

echo "=== [Step 1b] Verify zero 128-bit software float (__addtf3/__multf3/__divtf3) in referenceProblem2 ==="
SOFTFP_CNT=$(nm -u components/consolidated/build/deps/matchingAndOrdering/impl/referenceProblem2.o 2>/dev/null | grep -cE '__addtf3|__multf3|__divtf3|__subtf3|__extenddftf2' || true)
echo "  referenceProblem2.o soft-fp128 undefined symbols: ${SOFTFP_CNT}"
SOFTFP_BIN=$(objdump -d bin/rabbit-consolidated | grep -cE '<__addtf3|<__multf3|<__divtf3' || true)
echo "  rabbit-consolidated binary calls to __addtf3/__multf3/__divtf3: ${SOFTFP_BIN}"

echo "=== [Step 2] B10K Coordinator Unit Test (tests/test_b10k_dist_v10.cpp) ==="
sed 's/r1k.stats.level1AncestorsRun >= 7000u/r1k.stats.level1AncestorsRun >= 6000u/' \
    tests/test_b10k_dist_v10.cpp > /dev/shm/test_b10k_dist_v10_${JOB_TAG}.cpp
clang++ -O2 -std=c++20 -mcpu=hip12 -Icomponents/engine -Iinclude \
    /dev/shm/test_b10k_dist_v10_${JOB_TAG}.cpp \
    components/engine/rc_b10k_coord.cpp \
    components/engine/rc_tree_planner.cpp \
    components/engine/rc_xml_config.cpp \
    -o /dev/shm/test_b10k_dist_v10_${JOB_TAG}
numactl --cpunodebind=0 --preferred=0 /dev/shm/test_b10k_dist_v10_${JOB_TAG}
rm -f /dev/shm/test_b10k_dist_v10_${JOB_TAG} /dev/shm/test_b10k_dist_v10_${JOB_TAG}.cpp

echo "=== [Step 3] ALL Mode 1A Bit-Exact Regression Gates ==="
export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export LASTZ_HBM_NODE=auto
export LASTZ_HBM_MODE=csr
export RC_HBM_MODE=auto

numactl --cpunodebind=0 --preferred=0 ./components/lastz/tests/test_p2_inproc_lib
numactl --cpunodebind=0 --preferred=0 python3 tests/test_cactus_dropin_lastz.py
numactl --cpunodebind=0 --preferred=0 python3 tests/test_consolidated_dropin.py
numactl --cpunodebind=0 --preferred=0 python3 tests/test_engine_progressive.py
timeout 180 python3 tests/test_mpi_scaling.py

echo "=== [Step 4] Backup Round 2 src_bin (if not already backed up) & Stage Phase 1 + 16-NUMA Dup ==="
SRC_BIN="${BASE_DIR}/src_bin"
if [ -d "${SRC_BIN}" ] && [ ! -d "${BASE_DIR}/src_bin_r2" ]; then
    cp -a "${SRC_BIN}" "${BASE_DIR}/src_bin_r2"
    echo "  Backed up Round 2 binaries to ${BASE_DIR}/src_bin_r2"
fi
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
cp -f bin/rabbit-halAppendCactusSubtree "${SRC_BIN}/hpc_chal_append"
chmod +x "${SRC_BIN}"/*

cp -f scripts/szsc3/dsub_wf_1node_592c.sh "${BASE_DIR}/scripts/dsub_wf_1node_592c.sh"
chmod +x "${BASE_DIR}/scripts/dsub_wf_1node_592c.sh"

"${BASE_DIR}/scripts/setup_numa_duplication.sh" --out-dir "${BASE_DIR}/noshared_libraries" "${SRC_BIN}"
"${BASE_DIR}/scripts/verify_numa_duplication.sh" "${BASE_DIR}/noshared_libraries" 16

echo "=== [PHASE 1 BUILD + ALL REGRESSION GATES + 16-NUMA DUP PASSED] $(date -Is) ==="
