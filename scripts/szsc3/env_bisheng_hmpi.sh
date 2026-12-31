#!/usr/bin/env bash
# Environment setup for RabbitCactus v11 (ARMv9 SVE2+SME, Traditional LASTZ Mode) on szsc3
# Toolchain: Pure BiSheng Enterprise 5.3.0 (Clang 19.1.7) + HMPI 4.1.6 (no bisheng 5.0.0 header pollution)

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"

export CC="$(command -v clang)"
export CXX="$(command -v clang++)"
export OMPI_CC="${CC}"
export OMPI_CXX="${CXX}"
export MPICXX="$(command -v mpicxx)"
export MPIRUN="$(command -v mpirun)"

BISHENG_ROOT="$(cd "$(dirname "${CC}")/.." && pwd)"
BISHENG_LIB="${BISHENG_ROOT}/lib"
BISHENG_ARCH_LIB="${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu"
HMPI_LIB="${HMPI_REL}/hmpi/lib"
HUCX_LIB="${HMPI_REL}/hucx/lib"
XUCG_LIB="${HMPI_REL}/xucg/lib"

export LD_LIBRARY_PATH="${BISHENG_LIB}:${BISHENG_ARCH_LIB}:${HMPI_LIB}:${HUCX_LIB}:${XUCG_LIB}:${LD_LIBRARY_PATH:-}"
export CPATH="${HMPI_REL}/hmpi/include:${HMPI_REL}/hucx/include:${HMPI_REL}/xucg/include"
export LIBRARY_PATH="${HMPI_LIB}:${HUCX_LIB}:${XUCG_LIB}:${BISHENG_LIB}:${BISHENG_ARCH_LIB}"
export RC_ARMV9_RPATH="-Wl,-rpath,${BISHENG_LIB} -Wl,-rpath,${BISHENG_ARCH_LIB} -Wl,-rpath,${HMPI_LIB} -Wl,-rpath,${HUCX_LIB} -Wl,-rpath,${XUCG_LIB}"
export SIMDE_DIR="/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde"

# Traditional Mode 1A bit-exact LASTZ (AI twilight rescue disabled)
export RLZ_HPC_AI=0
export OMP_WAIT_POLICY=PASSIVE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export UCX_TLS="${UCX_TLS:-^sdma}"
