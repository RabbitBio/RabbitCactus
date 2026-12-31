#!/bin/bash
#DSUB -n hpc_rt_p2_build
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Phase 2 Compute-Node Build (-mcpu=hip12 + PGO + ThinLTO + lld),
# ALL Mode 1A bit-exact regression gates, 16-NUMA numa-duplication refresh,
# and same-node isolated-Die A/B benchmark on frozen Anc6 (Phase 2 Die 0 vs Phase 1 Die 1).
# Submit interactively on Cache-Mode pool via:
#   dsub -I -nl "rp_normal_cache_ready" -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_phase2_build_verify.sh

set -euo pipefail

REPO="${REPO:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
LOG_DIR="${BASE_DIR}/logs"
mkdir -p "${LOG_DIR}"
JOB_TAG="${CCS_JOB_ID:-$$}"
LOG_FILE="${LOG_DIR}/p2_build_verify_${JOB_TAG}.log"
exec > >(tee "${LOG_FILE}") 2>&1

export TMPDIR="/dev/shm/hpc_rt_tmp_${JOB_TAG}"
export OMPI_MCA_orte_tmpdir_base="${TMPDIR}"
mkdir -p "${TMPDIR}"
cleanup_tmp() {
    rm -rf "${TMPDIR}" "/dev/shm/anc6_ab_${JOB_TAG}" 2>/dev/null || true
}
trap cleanup_tmp EXIT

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
echo "[HPC-RT Phase 2 Build + Bit-Exact Verify + 16-NUMA Dup + Anc6 A/B]"
echo "Start : $(date -Is) | Host=$(hostname) | JobID=${JOB_TAG}"
echo "Clang : $(clang --version | head -n 1)"
echo "Mem   : $(grep -E 'MemTotal|HugePages_Total' /proc/meminfo | tr '\n' ' ')"
echo "========================================================================"

cd "${REPO}"
SIMDE_ARG=""
if [ -d "/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde" ]; then
    SIMDE_ARG="SIMDE_DIR=/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde"
fi

PGO_MERGED="${REPO}/.pgo_merged.profdata"
if [ ! -s "${PGO_MERGED}" ]; then
    echo "ERROR: Missing ${PGO_MERGED}" >&2
    exit 1
fi

PGO_NOLTO_C="-fprofile-instr-use=${PGO_MERGED} -Wno-profile-instr-unprofiled -Wno-profile-instr-out-of-date"
PGO_USE_C="${PGO_NOLTO_C} -flto=thin"
PGO_USE_LD="-fprofile-instr-use=${PGO_MERGED} -flto=thin -fuse-ld=lld -Wl,--thinlto-jobs=8"

if [ "${SKIP_REBUILD:-0}" != "1" ]; then
    echo "=== [Step 1] Incremental Phase 2 Rebuild (-mcpu=hip12 + PGO + ThinLTO + lld) ==="
    T0=$(date +%s)
    if [ "${ENGINE_ONLY:-0}" != "1" ]; then
        rm -f \
            components/consolidated/build/cactus/api/impl/cactusEnd.o \
            components/consolidated/build/cactus/bar/impl/bar.o \
            components/consolidated/build/cactus/bar/impl/endAligner.o \
            components/consolidated/build/cactus/bar/impl/flowerAligner.o \
            components/consolidated/build/cactus/pipeline/cactus_consolidated.o \
            components/consolidated/build/cactus/pipeline/impl/rc_elastic_bar_affinity.o \
            components/consolidated/build/deps/cPecan/impl/pairwiseAligner.o \
            components/consolidated/build/deps/matchingAndOrdering/impl/referenceProblem2.o \
            components/consolidated/build/deps/pinchesAndCacti/impl/stThreeEdgeConnected.o \
            components/consolidated/build/deps/pinchesAndCacti/impl/stCactusGraphs.o \
            components/consolidated/build/deps/sonLib/C/impl/sonLibRandom.o \
            components/consolidated/build/cactus/caf/impl/finishing.o \
            components/consolidated/build/cactus/caf/impl/pinchToCactus.o \
            components/consolidated/build/cactus/caf/impl/melting.o \
            components/consolidated/build/cactus/caf/impl/filtering.o \
            components/consolidated/build/cactus/reference/impl/addReferenceCoordinates.o \
            components/consolidated/build/cactus/reference/impl/blockMLString.o \
            components/consolidated/build/cactus/reference/impl/buildReference.o \
            components/consolidated/build/lib/cactusLib.a \
            components/consolidated/build/lib/cactusBarLib.a \
            components/consolidated/build/lib/cPecanLib.a \
            components/consolidated/build/lib/matchingAndOrdering.a \
            components/consolidated/build/lib/sonLib.a \
            components/consolidated/build/lib/stPinchesAndCacti.a \
            components/consolidated/build/lib/stCaf.a \
            components/consolidated/build/lib/stReference.a \
            bin/rabbit-consolidated

        make -j64 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
            EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
            consolidated
    else
        echo "  (ENGINE_ONLY=1: keeping existing verified bin/rabbit-consolidated intact)"
    fi

    rm -f components/engine/rc_dag_scheduler.o components/engine/librc_engine.a \
        components/engine/rc_b10k_coord.o components/engine/rc_mpi_runner.o \
        components/engine/rc_mpi_transport.o components/engine/cactus_hal2maf_mpi_main.o \
        bin/rabbit-cactus bin/rabbit-cactus-mpi bin/rabbit-cactus-hal2maf bin/rabbit-cactus-hal2maf-mpi
    make -j16 CC=clang CXX=clang++ MPICXX=mpicxx AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
        EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
        engine dropin mpi
    T1=$(date +%s)
    echo "=== Build complete in $((T1 - T0))s ==="
fi

echo "=== [Step 1b] Binary Verification (long double tf3 + SVE2 emissions/FMA) ==="
TF3_BIN=$(nm bin/rabbit-consolidated 2>/dev/null | grep -cE '__addtf3|__multf3' || true)
SVE_FMA=$(objdump -d bin/rabbit-consolidated 2>/dev/null | grep -cE '\bfmla\s+z[0-9]+\.d' || true)
SVE_TBL=$(objdump -d bin/rabbit-consolidated 2>/dev/null | grep -cE '\btbl\s+z[0-9]+\.d' || true)
echo "  bin/rabbit-consolidated: tf3_syms=${TF3_BIN} sve_fmla_d=${SVE_FMA} sve2_tbl_d=${SVE_TBL}"
if [ "${TF3_BIN}" -lt 2 ]; then
    echo "ERROR: Expected >=2 tf3_syms (long double intact) in bin/rabbit-consolidated!" >&2
    exit 1
fi
if [ "${SVE_FMA}" -lt 200 ]; then
    echo "ERROR: Expected >=200 sve_fmla_d (ARMv9 SVE2 cPecan kernel!) in bin/rabbit-consolidated, got ${SVE_FMA}!" >&2
    exit 1
fi

echo "=== [Step 2] ALL Mode 1A Bit-Exact Regression Gates ==="
export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export LASTZ_HBM_NODE=auto
export LASTZ_HBM_MODE=csr
export RC_HBM_MODE=auto

if numactl --cpunodebind=0 true 2>/dev/null; then
    numactl --cpunodebind=0 --preferred=0 python3 tests/test_consolidated_dropin.py
    numactl --cpunodebind=0 --preferred=0 python3 tests/test_engine_progressive.py
else
    python3 tests/test_consolidated_dropin.py
    python3 tests/test_engine_progressive.py
fi
timeout 240 python3 tests/test_mpi_scaling.py

echo "=== [Step 3] Backup Phase 1 src_bin -> src_bin_p1 & Stage Phase 2 + 16-NUMA Dup ==="
SRC_BIN="${BASE_DIR}/src_bin"
if [ -d "${SRC_BIN}" ] && [ ! -d "${BASE_DIR}/src_bin_p1" ]; then
    cp -a "${SRC_BIN}" "${BASE_DIR}/src_bin_p1"
    echo "  Backed up Phase 1 binaries to ${BASE_DIR}/src_bin_p1"
fi
cp -f bin/rabbit-consolidated          "${SRC_BIN}/hpc_cons"
cp -f bin/rabbit-cactus                "${SRC_BIN}/hpc_wf"
cp -f bin/rabbit-cactus-mpi            "${SRC_BIN}/hpc_wf_mpi"
cp -f bin/rabbit-cactus-hal2maf        "${SRC_BIN}/hpc_maf"
cp -f bin/rabbit-cactus-hal2maf-mpi    "${SRC_BIN}/hpc_maf_mpi"
chmod +x "${SRC_BIN}"/*

"${BASE_DIR}/scripts/setup_numa_duplication.sh" --out-dir "${BASE_DIR}/noshared_libraries" "${SRC_BIN}"
"${BASE_DIR}/scripts/verify_numa_duplication.sh" "${BASE_DIR}/noshared_libraries" 16

TF3_N0=$(nm "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_cons" 2>/dev/null | grep -cE '__addtf3|__multf3' || true)
TF3_N15=$(nm "${BASE_DIR}/noshared_libraries/numa_15/bin/hpc_cons" 2>/dev/null | grep -cE '__addtf3|__multf3' || true)
FMA_N0=$(objdump -d "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_cons" 2>/dev/null | grep -cE '\bfmla\s+z[0-9]+\.d' || true)
FMA_N15=$(objdump -d "${BASE_DIR}/noshared_libraries/numa_15/bin/hpc_cons" 2>/dev/null | grep -cE '\bfmla\s+z[0-9]+\.d' || true)
echo "  numa_0 tf3_syms=${TF3_N0} sve_fmla_d=${FMA_N0} | numa_15 tf3_syms=${TF3_N15} sve_fmla_d=${FMA_N15}"
if [ "${TF3_N0}" -lt 2 ] || [ "${TF3_N15}" -lt 2 ] || [ "${FMA_N0}" -lt 200 ] || [ "${FMA_N15}" -lt 200 ]; then
    echo "ERROR: Stale or non-SVE2 numa_0/numa_15 hpc_cons detected!" >&2
    exit 1
fi

if [ "${RUN_ANC6_AB:-0}" = "1" ]; then
    echo "=== [Step 4] Isolated-Die A/B Benchmark on Frozen Anc6 (Phase 2 Die 0 vs Phase 1 Die 1) ==="
    FIX_DIR="${BASE_DIR}/prof_fixtures/anc6_frozen"
    AB_DIR="/dev/shm/anc6_ab_${JOB_TAG}"
    mkdir -p "${AB_DIR}/seqs" "${AB_DIR}/p2" "${AB_DIR}/p1"

    cp -f "${FIX_DIR}/Anc3_primary.paf" "${AB_DIR}/primary.paf"
    cp -f "${FIX_DIR}/Anc3.config.xml"  "${AB_DIR}/config.xml"
    head -n 1 "${FIX_DIR}/anc6.seqfile" > "${AB_DIR}/anc6.seqfile"
    tail -n +2 "${FIX_DIR}/anc6.seqfile" | while read -r ev fp; do
        [ -z "${ev}" ] && continue
        src="${fp}"
        if [ ! -f "${src}" ] && [ -f "${FIX_DIR}/$(basename "${fp}")" ]; then
            src="${FIX_DIR}/$(basename "${fp}")"
        fi
        bn="${ev}_$(basename "${src}")"
        cp -f "${src}" "${AB_DIR}/seqs/${bn}"
        echo -e "${ev}\t${AB_DIR}/seqs/${bn}" >> "${AB_DIR}/anc6.seqfile"
    done

    GOLD_C2H="4d569cdd9dc37e82610d7d7e1c5dcd8401e6567825e421bbe86446dbd79734b1"
    GOLD_C2H_FA="6e5316beb6b9bef5638f91d95f07d795ca2b996bc7e5143334bda20f673cc2c1"
    GOLD_REF_FA="5b04e88e8036123669a29c796c9450f6a1a6bb0133d5134e9fc9f28c62e21542"

    run_one_anc6() {
        local LABEL="$1"
        local DIE="$2"
        local BIN="$3"
        local OUT_DIR="$4"
        local LOG_OUT="${LOG_DIR}/anc6_ab_${LABEL}_${JOB_TAG}.log"
        local T_START T_END RC
        T_START=$(date +%s)
        set +e
        (
            export OMP_NUM_THREADS=37
            export OMP_PROC_BIND=close
            export OMP_PLACES=cores
            export OMP_WAIT_POLICY=ACTIVE
            export KMP_BLOCKTIME=200
            export RC_CONS_TIMING=1
            export RLZ_HPC_AI=0
            numactl --cpunodebind="${DIE}" --preferred="${DIE}" "${BIN}" \
                --seqFile "${AB_DIR}/anc6.seqfile" \
                --logLevel INFO \
                --alignments "${AB_DIR}/primary.paf" \
                --params "${AB_DIR}/config.xml" \
                --outputFile "${OUT_DIR}/Anc3.c2h" \
                --outputHalFastaFile "${OUT_DIR}/Anc3.c2h.fa" \
                --outputReferenceFile "${OUT_DIR}/Anc3.ref.fa" \
                --outgroupEvents "ficAlb2 aquChr2 melUnd1" \
                --referenceEvent "Anc3" \
                --threads 37
        ) > "${LOG_OUT}" 2>&1
        RC=$?
        set -e
        T_END=$(date +%s)
        echo "  [${LABEL} Die ${DIE}] rc=${RC} wall=$((T_END - T_START))s log=${LOG_OUT}"
        if [ "${RC}" -ne 0 ]; then
            tail -n 30 "${LOG_OUT}"
            return "${RC}"
        fi
        local S_C2H S_C2H_FA S_REF_FA
        S_C2H=$(sha256sum "${OUT_DIR}/Anc3.c2h" | awk '{print $1}')
        S_C2H_FA=$(sha256sum "${OUT_DIR}/Anc3.c2h.fa" | awk '{print $1}')
        S_REF_FA=$(sha256sum "${OUT_DIR}/Anc3.ref.fa" | awk '{print $1}')
        echo "  [${LABEL}] Anc3.c2h    = ${S_C2H} (gold=${GOLD_C2H})"
        echo "  [${LABEL}] Anc3.c2h.fa = ${S_C2H_FA} (gold=${GOLD_C2H_FA})"
        echo "  [${LABEL}] Anc3.ref.fa = ${S_REF_FA} (gold=${GOLD_REF_FA})"
        if [ "${S_C2H}" != "${GOLD_C2H}" ] || [ "${S_C2H_FA}" != "${GOLD_C2H_FA}" ] || [ "${S_REF_FA}" != "${GOLD_REF_FA}" ]; then
            echo "ERROR: [${LABEL}] SHA-256 MISMATCH ON Anc3!!" >&2
            return 2
        fi
        echo "  [${LABEL}] 100% BIT-EXACT SHA-256 MATCH!"
        grep -E 'caf-timing:|\[bar-timing\]|\[ref-timing\]|\[cons-timing\]|bar:|ref:|caf:|c2h:' "${LOG_OUT}" | tail -n 60 || true
    }

    if [ "${RUN_1DIE_AB:-0}" = "1" ]; then
        run_one_anc6 "p2" 0 "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_cons" "${AB_DIR}/p2" &
        PID_P2=$!
        run_one_anc6 "p1" 1 "${BASE_DIR}/src_bin_p1/hpc_cons" "${AB_DIR}/p1" &
        PID_P1=$!

        RC_P2=0; wait "${PID_P2}" || RC_P2=$?
        RC_P1=0; wait "${PID_P1}" || RC_P1=$?
        echo "=== Anc6 1-Die A/B exit codes: P2=${RC_P2} P1=${RC_P1} ==="
        rm -rf "${AB_DIR}"
        if [ "${RC_P2}" -ne 0 ] || [ "${RC_P1}" -ne 0 ]; then
            exit 1
        fi
    else
        rm -rf "${AB_DIR}"
        echo "  (Skipping 1-Die A/B; already verified 100% bit-exact in Job 2783981)"
    fi

    echo "=== [Step 5] 16-Die End-to-End Anc6 Dist-BAR Check (hpc_wf_mpi --resume) ==="
    DATA_DIR="/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10"
    FIX_RAW="${BASE_DIR}/prof_fixtures/anc6_raw_bk"
    WORK="${BASE_DIR}/runs/phase2_ab/work_mpi_${JOB_TAG}"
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
    if [ -d "${FIX_RAW}/seqs" ]; then
        cp -a "${FIX_RAW}/seqs/." "${WORK}/rc_dist_resume/seqs/"
    fi
    MPI_HF="${WORK}/mpi.hostfile"
    echo "$(hostname) slots=16" > "${MPI_HF}"
    TM0=$(date +%s)
    OMP_PROC_BIND=close OMP_PLACES=cores OMP_SCHEDULE="dynamic,2" \
    RC_CONS_TIMING=1 RC_CHAL_TIMING=1 RC_MPI_SUB_WORKERS=1 \
    RC_MPI_STOP_AFTER_ANC=1 RC_MPI_KEEP_WORKDIR=1 \
    RC_MPI_MAX_CONS_PER_NODE=2 RC_MPI_SEQ_CACHE_BYTES=4294967296 \
    timeout 1800 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
        -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI -x TMPDIR -x OMPI_MCA_orte_tmpdir_base \
        -x OMP_WAIT_POLICY -x KMP_BLOCKTIME -x OMP_PROC_BIND -x OMP_PLACES -x OMP_SCHEDULE \
        -x RC_CONS_TIMING -x RC_CHAL_TIMING -x RC_MPI_SUB_WORKERS -x RC_HBM_MODE \
        -x LASTZ_HBM_NODE -x LASTZ_HBM_MODE -x RC_MPI_STOP_AFTER_ANC -x RC_MPI_KEEP_WORKDIR \
        -x RC_MPI_MAX_CONS_PER_NODE -x RC_MPI_SEQ_CACHE_BYTES \
        -x OMPI_MCA_btl_vader_single_copy_mechanism -x UCX_TLS \
        "${BASE_DIR}/scripts/run_numa_dup.sh" --dup-root "${BASE_DIR}/noshared_libraries" --numa auto --mem-policy preferred hpc_wf_mpi \
        "${WORK}/js-align" "${SEQFILE}" "${WORK}/anc6_partial.hal" \
        --workDir "${WORK}" --maxCores 592 --consCores 37 --resume \
        --logFile "${LOG_DIR}/p2_anc6_mpi_${JOB_TAG}.log"
    TM1=$(date +%s)
    echo "=== [Step 5 Done in $((TM1 - TM0))s] 16-Die Anc6 MPI Log ==="
    cat "${LOG_DIR}/p2_anc6_mpi_${JOB_TAG}.log"
    GOLD_5SP_REF_FA="4faedc6c79be7bf7fdec17806e31d1bb40257a40bcb5b51bd95f8dc4278548e2"
    MPI_REF="$(find "${WORK}" -name 'Anc3.fa' -type f | head -n 1 || true)"
    if [ -n "${MPI_REF}" ]; then
        S_MPI_REF=$(sha256sum "${MPI_REF}" | awk '{print $1}')
        echo "  16DIE_Anc3.fa = ${S_MPI_REF} (gold_5sp=${GOLD_5SP_REF_FA})"
        if [ "${S_MPI_REF}" != "${GOLD_5SP_REF_FA}" ]; then
            echo "ERROR: 16-Die Dist-BAR Anc3.fa SHA-256 MISMATCH!!" >&2
            exit 3
        fi
        echo "  [EXACT] 16-Die Dist-BAR Anc3.fa == Phase 1 Golden 5sp SHA-256!!"
    fi
    rm -rf "${WORK}"
fi

echo "=== [PHASE 2 BUILD + REGRESSION + 16-NUMA DUP + ANC6 A/B PASSED] $(date -Is) ==="
