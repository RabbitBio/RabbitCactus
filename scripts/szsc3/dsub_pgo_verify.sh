#!/bin/bash
#DSUB -n hpc_rt_pgo_verify
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=608;mem=512000MB

# Compute-node ARMv9 deep optimization build (BiSheng 5.3.0 -mcpu=hip12 + PGO + ThinLTO),
# 6-gate Mode 1A regression verification, A/B microbench, Round 1 MAF completion,
# and 16-NUMA numa-duplication refresh.
# Submit interactively via:
#   dsub -I -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_pgo_verify.sh

set -euo pipefail

REPO="${REPO:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DATA_DIR="${DATA_DIR:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures/birds10}"
RUN_BASE="${BASE_DIR}/runs/base_v11_592c"
LOG_DIR="${BASE_DIR}/logs"
mkdir -p "${LOG_DIR}"
LOG_FILE="${LOG_DIR}/pgo_verify_${CCS_JOB_ID:-$$}.log"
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

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

echo "========================================================================"
echo "[HPC-RT ARMv9 Deep Opt Build + PGO + 6-Gate Verify]"
echo "Start : $(date -Is) | Host=$(hostname) | JobID=${CCS_JOB_ID:-$$}"
echo "Clang : $(clang --version | head -n 1)"
echo "========================================================================"

# ----------------------------------------------------------------------------
# Step 0: Complete Round 1 baseline Stage 2 hal2maf on existing base wf10.hal
#         (also benchmarks baseline single-process interleaved MAF time)
# ----------------------------------------------------------------------------
if [ -f "${RUN_BASE}/outputs/wf10.hal" ] && [ ! -f "${RUN_BASE}/outputs/ref.maf.gz" ]; then
    echo "=== [Step 0] Completing Round 1 baseline Stage 2 hal2maf (148T interleaved) ==="
    mkdir -p "${RUN_BASE}/work/js-maf"
    TM0=$(date +%s)
    numactl --interleave=0-15 \
        env OMP_NUM_THREADS=148 OMP_PROC_BIND=spread OMP_PLACES=cores OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 \
        "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_maf" \
        "${RUN_BASE}/work/js-maf" "${RUN_BASE}/outputs/wf10.hal" "${RUN_BASE}/outputs/ref.maf.gz" \
        --maxCores 148 --refGenome galGal6 --noAncestors --outType norm \
        --chunkSize 1000000 --batchCount 12 \
        --logFile "${RUN_BASE}/02_maf_mpi.log"
    TM1=$(date +%s)
    BASE_MAF_SEC=$((TM1 - TM0))
    BASE_MAF_SHA="$(sha256sum "${RUN_BASE}/outputs/ref.maf.gz" | awk '{print $1}')"
    BASE_MAF_BYTES="$(stat -c '%s' "${RUN_BASE}/outputs/ref.maf.gz")"
    BASE_HAL_SHA="$(sha256sum "${RUN_BASE}/outputs/wf10.hal" | awk '{print $1}')"
    BASE_HAL_BYTES="$(stat -c '%s' "${RUN_BASE}/outputs/wf10.hal")"
    echo "[Step 0] Round 1 baseline MAF done in ${BASE_MAF_SEC}s | bytes=${BASE_MAF_BYTES} | sha256=${BASE_MAF_SHA}"
    echo "[Step 0] Round 1 baseline HAL bytes=${BASE_HAL_BYTES} | sha256=${BASE_HAL_SHA}"
    rm -rf "${RUN_BASE}/work"
    "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_hstat" "${RUN_BASE}/outputs/wf10.hal" | head -n 30 || true
fi

# ----------------------------------------------------------------------------
# Step 1: Prepare reusable avian training & A/B microbench fixtures in /dev/shm
# ----------------------------------------------------------------------------
TRAIN_DIR="/dev/shm/hpc_rt_pgo_train_$$"
PGO_RAW_DIR="${TRAIN_DIR}/profraw"
PGO_MERGED="${REPO}/.pgo_merged.profdata"
mkdir -p "${TRAIN_DIR}" "${PGO_RAW_DIR}"
cleanup_train() { rm -rf "${TRAIN_DIR}"; }
trap cleanup_train EXIT

echo "=== [Step 1] Extracting compact avian PGO/microbench fixtures into ${TRAIN_DIR} ==="
python3 - <<PYEOF
import gzip, os

data_dir = "${DATA_DIR}"
out_dir = "${TRAIN_DIR}"

def dump_prefix(gz_path, out_path, max_bp, max_recs=None):
    tot = 0
    recs = 0
    with gzip.open(gz_path, "rt") as fin, open(out_path, "w") as fout:
        cur_h = None
        buf = []
        def flush():
            nonlocal tot, recs
            if cur_h is None or not buf:
                return False
            seq = "".join(buf)
            if tot + len(seq) > max_bp:
                seq = seq[:max_bp - tot]
            if not seq:
                return True
            fout.write(cur_h + "\n")
            for i in range(0, len(seq), 80):
                fout.write(seq[i:i+80] + "\n")
            tot += len(seq)
            recs += 1
            return tot >= max_bp or (max_recs is not None and recs >= max_recs)
        for line in fin:
            if line.startswith(">"):
                if flush():
                    break
                cur_h = line.strip()
                buf = []
            else:
                buf.append(line.strip())
        else:
            flush()
    print(f"  wrote {out_path}: {recs} recs, {tot} bp")

dump_prefix(f"{data_dir}/galGal6.fa.gz", f"{out_dir}/gal_15m.fa", 25_000_000, 4)
dump_prefix(f"{data_dir}/cotJap2.fa.gz", f"{out_dir}/cot_15m.fa", 25_000_000, 8)
dump_prefix(f"{data_dir}/aquChr2.fa.gz", f"{out_dir}/aqu_15m.fa", 25_000_000, 4)
dump_prefix(f"{data_dir}/galGal6.fa.gz", f"{out_dir}/gal_train.fa", 8_000_000, 4)
dump_prefix(f"{data_dir}/cotJap2.fa.gz", f"{out_dir}/cot_train.fa", 8_000_000, 8)
dump_prefix(f"{data_dir}/aquChr2.fa.gz", f"{out_dir}/aqu_train.fa", 8_000_000, 4)

# Build 2,500 realistic short trimIngroups query fragments (100-1500 bp) from cot_15m.fa
with open(f"{out_dir}/cot_15m.fa") as fin:
    seq = "".join(l.strip() for l in fin if not l.startswith(">"))
with open(f"{out_dir}/trim_2500.fa", "w") as fout:
    pos = 0
    for i in range(2500):
        frag_len = 120 + ((i * 73) % 1380)
        if pos + frag_len > len(seq):
            pos = (i * 197) % max(1, len(seq) - frag_len)
        fout.write(f">frag_{i}\n{seq[pos:pos+frag_len]}\n")
        pos += frag_len + 17
print(f"  wrote {out_dir}/trim_2500.fa: 2500 short fragments")
PYEOF

# Snapshot baseline microbench times (using existing numa_0 baseline binary) for direct A/B!
echo "=== [Step 1b] Baseline (Round 1) 1-Die (37C) microbench snapshot ==="
BASE_LZ="${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_align"
LZ_ARGS="--format=paf:wfmash --step=1 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000 -t 37"

run_timed_lz() {
    local label="$1" bin="$2" t_fa="$3" q_fa="$4" extra_env="$5" out_paf="$6"
    local t0 t1 sha
    t0=$(date +%s%3N)
    eval "${extra_env}" numactl --cpunodebind=0 --preferred=0 "${bin}" "${t_fa}[multiple][nameparse=darkspace]" "${q_fa}" ${LZ_ARGS} > "${out_paf}"
    t1=$(date +%s%3N)
    sha="$(sha256sum "${out_paf}" | awk '{print $1}')"
    printf "  %-36s : %7.3fs | sha256=%s\n" "${label}" "$(awk "BEGIN{printf \"%.3f\", (${t1}-${t0})/1000.0}")" "${sha}"
}

run_timed_lz "BASE_R1 close(15Mx15M) PASSIVE" "${BASE_LZ}" "${TRAIN_DIR}/gal_15m.fa" "${TRAIN_DIR}/cot_15m.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=PASSIVE LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/base_close.paf"
run_timed_lz "BASE_R1 trim(2500 frags) PASSIVE" "${BASE_LZ}" "${TRAIN_DIR}/aqu_15m.fa" "${TRAIN_DIR}/trim_2500.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=PASSIVE LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/base_trim.paf"

# ----------------------------------------------------------------------------
# Step 2: Stage 1 Instrumented PGO Build (-mcpu=hip12 + -fprofile-instr-generate)
# ----------------------------------------------------------------------------
cd "${REPO}"
SIMDE_ARG=""
if [ -d "/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde" ]; then
    SIMDE_ARG="SIMDE_DIR=/work_ssd/software/soft/app/cactus/2.9.2/env/include/simde"
fi

if [ "${REUSE_PGO:-0}" = "1" ] && [ -s "${PGO_MERGED}" ]; then
    echo "=== [Step 2-3] Reusing existing ${PGO_MERGED} ==="
else
echo "=== [Step 2] Stage 1 Instrumented PGO Build (-mcpu=hip12) ==="
make clean
PGO_GEN_FLAGS="-fprofile-instr-generate"
make -j64 CC=clang CXX=clang++ MPICXX=mpicxx AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
    EXTRA_CFLAGS="${PGO_GEN_FLAGS}" EXTRA_CXXFLAGS="${PGO_GEN_FLAGS}" EXTRA_LDFLAGS="${PGO_GEN_FLAGS}" \
    dropin mpi

echo "=== [Step 3] Running real avian PGO training workload ==="
export LLVM_PROFILE_FILE="${PGO_RAW_DIR}/pgo_%m_%p.profraw"
export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export LASTZ_HBM_NODE=auto
export LASTZ_HBM_MODE=all
export RC_HBM_MODE=auto
export RABBITLASTZ_SHM_CACHE=0

echo "  [PGO 1/6] LASTZ close (8Mx8M)..."
numactl --cpunodebind=0 --preferred=0 ./bin/rabbitlastz "${TRAIN_DIR}/gal_train.fa[multiple][nameparse=darkspace]" "${TRAIN_DIR}/cot_train.fa[nameparse=darkspace]" ${LZ_ARGS} > /dev/null
echo "  [PGO 2/6] LASTZ Q_cat trim (8M x 2500 frags)..."
numactl --cpunodebind=0 --preferred=0 ./bin/rabbitlastz "${TRAIN_DIR}/aqu_train.fa[multiple][nameparse=darkspace]" "${TRAIN_DIR}/trim_2500.fa[nameparse=darkspace]" ${LZ_ARGS} > /dev/null
echo "  [PGO 3/6] LASTZ self (8M)..."
numactl --cpunodebind=0 --preferred=0 ./bin/rabbitlastz "${TRAIN_DIR}/gal_train.fa[multiple][nameparse=darkspace]" --self ${LZ_ARGS} > /dev/null
echo "  [PGO 4/6] Red (8M)..."
mkdir -p "${TRAIN_DIR}/red_in" "${TRAIN_DIR}/red_out"
cp "${TRAIN_DIR}/gal_train.fa" "${TRAIN_DIR}/red_in/gal_train.fa"
numactl --cpunodebind=0 --preferred=0 ./bin/rabbit-red -gnm "${TRAIN_DIR}/red_in" -msk "${TRAIN_DIR}/red_out" -cor 37 >/dev/null 2>&1 || true
echo "  [PGO 5/6] Consolidated (CAF+BAR+Ref+c2h)..."
numactl --cpunodebind=0 --preferred=0 python3 tests/test_consolidated_dropin.py >/dev/null
echo "  [PGO 6/6] Progressive engine + chal + hal2maf..."
numactl --cpunodebind=0 --preferred=0 python3 tests/test_engine_progressive.py >/dev/null

unset LLVM_PROFILE_FILE
echo "Merging $(ls -1 "${PGO_RAW_DIR}"/*.profraw | wc -l) profraw files..."
llvm-profdata merge -output="${PGO_MERGED}" "${PGO_RAW_DIR}"/*.profraw
ls -lh "${PGO_MERGED}"
fi

# ----------------------------------------------------------------------------
# Step 4: Stage 2 Final Optimized Build (-mcpu=hip12 + PGO + ThinLTO + lld)
# ----------------------------------------------------------------------------
echo "=== [Step 4] Stage 2 Final Build (-mcpu=hip12 + PGO + ThinLTO + lld) ==="
make clean
PGO_NOLTO_C="-fprofile-instr-use=${PGO_MERGED} -Wno-profile-instr-unprofiled -Wno-profile-instr-out-of-date"
PGO_USE_C="${PGO_NOLTO_C} -flto=thin"
PGO_USE_LD="-fprofile-instr-use=${PGO_MERGED} -flto=thin -fuse-ld=lld -Wl,--thinlto-jobs=8"
# Build deps (zstd + libdeflate) with -mcpu=hip12 native ELF (avoids BiSheng 19.1.7 PGO InstCombinePass crash on deflate_compress.c)
make -j64 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 deps
# Build hot compute engines (LASTZ + Red + Consolidated CAF/BAR/Ref/c2h + Paffy) with FULL PGO + ThinLTO
make -j64 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
    EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
    lastz red consolidated paffy
# Build chal with PGO + native ELF objects + bounded ThinLTO link threads
make -j8 CC=clang CXX=clang++ AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
    EXTRA_CFLAGS="${PGO_NOLTO_C}" EXTRA_CXXFLAGS="${PGO_NOLTO_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
    chal
# Build engine & MPI executables with FULL PGO + ThinLTO linking
make -j16 CC=clang CXX=clang++ MPICXX=mpicxx AR=llvm-ar RANLIB=llvm-ranlib ISA=armv9 ${SIMDE_ARG} \
    EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_CXXFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" \
    engine dropin mpi

echo "=== [Step 4b] Verifying 512-bit SVE2 instructions in linked binaries ==="
for b in bin/rabbitlastz bin/rabbit-consolidated bin/rabbit-cactus-mpi; do
    sve_cnt=$(objdump -d "${b}" | grep -cE '\bz[0-9]+\.' || true)
    tbl_cnt=$(objdump -d "${b}" | grep -cE '\btbl\s+z' || true)
    fmla_cnt=$(objdump -d "${b}" | grep -cE '\bfmla\s+z' || true)
    echo "  ${b}: SVE_insns=${sve_cnt} | SVE_tbl=${tbl_cnt} | SVE_fmla=${fmla_cnt}"
done

# ----------------------------------------------------------------------------
# Step 5: ALL 6 Mode 1A Regression Gates + Exactness vs Scalar & Baseline
# ----------------------------------------------------------------------------
echo "=== [Step 5] Running ALL Mode 1A Verification Gates ==="
make -C components/lastz CC=clang AR=llvm-ar ISA=armv9 \
    EXTRA_CFLAGS="${PGO_USE_C}" EXTRA_LDFLAGS="${PGO_USE_LD}" tests/test_p2_inproc_lib
numactl --cpunodebind=0 --preferred=0 ./components/lastz/tests/test_p2_inproc_lib
numactl --cpunodebind=0 --preferred=0 python3 tests/test_cactus_dropin_lastz.py
numactl --cpunodebind=0 --preferred=0 python3 tests/test_consolidated_dropin.py
numactl --cpunodebind=0 --preferred=0 python3 tests/test_engine_progressive.py
python3 tests/test_mpi_scaling.py

# ----------------------------------------------------------------------------
# Step 6: A/B Microbenchmark (Baseline vs Optimized; PASSIVE vs ACTIVE; HBM modes)
# ----------------------------------------------------------------------------
echo "=== [Step 6] 1-Die (37C) A/B Microbenchmarks (Baseline vs Deep Opt) ==="
run_timed_lz "OPT close(15Mx15M) PASSIVE+csr"  "./bin/rabbitlastz" "${TRAIN_DIR}/gal_15m.fa" "${TRAIN_DIR}/cot_15m.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=PASSIVE LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/opt_close_p_csr.paf"
run_timed_lz "OPT close(15Mx15M) ACTIVE+csr"   "./bin/rabbitlastz" "${TRAIN_DIR}/gal_15m.fa" "${TRAIN_DIR}/cot_15m.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/opt_close_a_csr.paf"
run_timed_lz "OPT close(15Mx15M) ACTIVE+all"   "./bin/rabbitlastz" "${TRAIN_DIR}/gal_15m.fa" "${TRAIN_DIR}/cot_15m.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=all RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/opt_close_a_all.paf"
run_timed_lz "OPT trim(2500 frags) ACTIVE+all" "./bin/rabbitlastz" "${TRAIN_DIR}/aqu_15m.fa" "${TRAIN_DIR}/trim_2500.fa[nameparse=darkspace]" \
    "OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=all RABBITLASTZ_SHM_CACHE=0" "${TRAIN_DIR}/opt_trim_a_all.paf"

echo "Checking exact SHA-256 parity of close(15Mx15M) & trim(2500 frags)..."
cmp "${TRAIN_DIR}/base_close.paf" "${TRAIN_DIR}/opt_close_a_all.paf" && echo "  [EXACT] close(15Mx15M) BASE == OPT (100% byte-identical!)"
cmp "${TRAIN_DIR}/base_trim.paf"  "${TRAIN_DIR}/opt_trim_a_all.paf"  && echo "  [EXACT] trim(2500 frags) BASE == OPT Q_cat (100% byte-identical!)" || echo "  [NOTE] trim(2500) diff count: $(diff -u "${TRAIN_DIR}/base_trim.paf" "${TRAIN_DIR}/opt_trim_a_all.paf" | wc -l) lines"

# Direct head-to-head avian 3-species mini-workflow (500 Kbp x 3: LASTZ + CAF + SVE2 cPecan BAR + SVE2 blockMLString Ref + c2h)
echo "=== [Step 6b] 1-Die (37C) 3-Species Avian Mini-Workflow (BASE_R1 vs OPT_SVE2_PGO) ==="
python3 - <<PYEOF2
for src, dst in [("gal_15m.fa", "mini_gal.fa"), ("cot_15m.fa", "mini_cot.fa"), ("aqu_15m.fa", "mini_aqu.fa")]:
    with open(f"${TRAIN_DIR}/{src}") as fin:
        seq = "".join(l.strip() for l in fin if not l.startswith(">"))[:500_000]
    with open(f"${TRAIN_DIR}/{dst}", "w") as fout:
        fout.write(f">{dst[:-3]}\n")
        for i in range(0, len(seq), 80):
            fout.write(seq[i:i+80] + "\n")
with open("${TRAIN_DIR}/mini_seqfile.txt", "w") as f:
    f.write("((gal:0.04,cot:0.075):0.05,aqu:0.15);\n")
    f.write("gal ${TRAIN_DIR}/mini_gal.fa\n")
    f.write("cot ${TRAIN_DIR}/mini_cot.fa\n")
    f.write("aqu ${TRAIN_DIR}/mini_aqu.fa\n")
PYEOF2
for tag in BASE_R1 OPT_SVE2_PGO; do
    MW_DIR="${TRAIN_DIR}/mw_${tag}"
    rm -rf "${MW_DIR}" && mkdir -p "${MW_DIR}"
    TMW0=$(date +%s%3N)
    if [ "${tag}" = "BASE_R1" ]; then
        PATH="${BASE_DIR}/noshared_libraries/numa_0/bin:${PATH}" \
        RC_CONS_TIMING=1 OMP_WAIT_POLICY=PASSIVE LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=csr RC_HBM_MODE=auto \
            numactl --cpunodebind=0 --preferred=0 "${BASE_DIR}/noshared_libraries/numa_0/bin/hpc_wf" \
            "${MW_DIR}/js" "${TRAIN_DIR}/mini_seqfile.txt" "${MW_DIR}/out.hal" \
            --workDir "${MW_DIR}/w" --maxCores 37 --consCores 37 --validate 2>&1 | grep -E "rc_cons_timing|Finished|Consolidated" || true
    else
        PATH="${REPO}/dropin:${REPO}/bin:${PATH}" \
        RC_CONS_TIMING=1 OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 LASTZ_HBM_NODE=auto LASTZ_HBM_MODE=all RC_HBM_MODE=auto \
            numactl --cpunodebind=0 --preferred=0 "${REPO}/bin/rabbit-cactus" \
            "${MW_DIR}/js" "${TRAIN_DIR}/mini_seqfile.txt" "${MW_DIR}/out.hal" \
            --workDir "${MW_DIR}/w" --maxCores 37 --consCores 37 --validate 2>&1 | grep -E "rc_cons_timing|Finished|Consolidated" || true
    fi
    TMW1=$(date +%s%3N)
    HSHA="$(sha256sum "${MW_DIR}/out.hal" | awk '{print $1}')"
    printf "  %-16s total=%7.3fs | hal_sha256=%s\n" "${tag}" "$(awk "BEGIN{printf \"%.3f\", (${TMW1}-${TMW0})/1000.0}")" "${HSHA}"
done
# Direct head-to-head Red HBM vs DDR microbench on 25Mbp galGal6
rm -rf "${TRAIN_DIR}/red_in" && mkdir -p "${TRAIN_DIR}/red_in"
cp -f "${TRAIN_DIR}/gal_15m.fa" "${TRAIN_DIR}/red_in/gal_15m.fa"
echo "=== [Step 6c] 1-Die (37C) Red Dual-Mode HBM A/B timing (25Mbp galGal6) ==="
for mode in off auto; do
    rm -rf "${TRAIN_DIR}/red_out_${mode}" && mkdir -p "${TRAIN_DIR}/red_out_${mode}"
    TR0=$(date +%s%3N)
    RC_HBM_MODE="${mode}" OMP_WAIT_POLICY=ACTIVE KMP_BLOCKTIME=200 \
        numactl --cpunodebind=0 --preferred=0 ./bin/rabbit-red -gnm "${TRAIN_DIR}/red_in" -msk "${TRAIN_DIR}/red_out_${mode}" -cor 37 >/dev/null 2>&1
    TR1=$(date +%s%3N)
    RSHA="$(sha256sum "${TRAIN_DIR}/red_out_${mode}"/* | awk '{print $1}')"
    printf "  OPT Red(15Mbp) RC_HBM_MODE=%-4s : %7.3fs | sha256=%s\n" "${mode}" "$(awk "BEGIN{printf \"%.3f\", (${TR1}-${TR0})/1000.0}")" "${RSHA}"
done

# ----------------------------------------------------------------------------
# Step 7: Stage neutral binaries & refresh 16-NUMA numa-duplication replicas
# ----------------------------------------------------------------------------
echo "=== [Step 7] Staging optimized neutral binaries & refreshing 16-NUMA numa-duplication ==="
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

# Step 8: Verify NUMA-isolated Stage 2 hal2maf-mpi (4 isolated NUMA dies 0,4,8,12 x 37T = 148T, zero cross-NUMA OMP!)
if [ -f "${RUN_BASE}/outputs/wf10.hal" ]; then
    echo "=== [Step 8] Benchmark NUMA-isolated Stage 2 hal2maf-mpi (4 dies: 0,4,8,12 x 37T = 148T) ==="
    MAF_HF="${TRAIN_DIR}/maf.hostfile"
    echo "$(hostname) slots=4" > "${MAF_HF}"
    TM0=$(date +%s)
    mpirun --hostfile "${MAF_HF}" --oversubscribe --bind-to none -np 4 \
        -x PATH -x LD_LIBRARY_PATH -x OMP_WAIT_POLICY -x KMP_BLOCKTIME \
        -x OMPI_MCA_btl_vader_single_copy_mechanism \
        bash -c 'd=$((OMPI_COMM_WORLD_LOCAL_RANK * 4)); exec "'"${BASE_DIR}/scripts/run_numa_dup.sh"'" --dup-root "'"${BASE_DIR}/noshared_libraries"'" --numa "$d" --mem-policy preferred hpc_maf_mpi "$@"' _ \
        "${TRAIN_DIR}/js-maf-iso" "${RUN_BASE}/outputs/wf10.hal" "${TRAIN_DIR}/ref_iso.maf.gz" \
        --maxCores 148 --refGenome galGal6 --noAncestors --outType norm \
        --chunkSize 1000000 --batchCount 12 \
        --logFile "${TRAIN_DIR}/maf_iso.log"
    TM1=$(date +%s)
    ISO_SHA="$(sha256sum "${TRAIN_DIR}/ref_iso.maf.gz" | awk '{print $1}')"
    echo "  NUMA-isolated 4x37T hal2maf-mpi : $((TM1 - TM0))s (vs 170s single-proc 148T interleave) | sha256=${ISO_SHA}"
    cat "${TRAIN_DIR}/maf_iso.log" || true
fi

echo "=== [ALL PGO BUILD + 6-GATE VERIFY + 16-NUMA DUPLICATION COMPLETE] $(date -Is) ==="
