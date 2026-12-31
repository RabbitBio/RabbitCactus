#!/bin/bash
#DSUB -n hpc_rt_p0_cons
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Phase 0 Part B (All-in-One Complete Non-LASTZ Microarchitecture Profile on Die 0: 37C):
#   0. If `prof_fixtures/anc6/*_primary.paf` isn't frozen yet, reconstruct it in ~60-75s from
#      `prof_fixtures/anc6_raw_bk/` using exact Mode 1A `librc_paffy` + `CactusConfig` calls,
#      measuring exact per-step pre-cons wrapper timing (Zstd load / OG invert / IG+OG chain /
#      trimOutgroups+upconvert / primary+secondary split write) and persisting the frozen fixture!
#   1. Run unmodified Round-2 PGO+ThinLTO `hpc_cons --logLevel INFO --threads 37` strictly on
#      Die 0 (CPUs 0-36, --preferred=0), with log-synchronized per-phase `perf stat` (HW PMU) +
#      `perf record -e cycles:u` Top-25 hotspots + 5s `/proc/$PID/numa_maps` separately for:
#         CAF | BAR | REF | C2H
#   2. Run standalone `rabbit-halAppendCactusSubtree` (`RC_CHAL_TIMING=1`) on the generated `.c2h`/`.fa`
#      comparing `/dev/shm` vs `/home/share` output + `perf stat` + `perf record` Top-25 hotspots!

set -euo pipefail

BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
REPO_DIR="/home/share/nsls_yinzekun/yzk/rabbit-cactus"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
FIXTURE_DIR="${BASE_DIR}/prof_fixtures/anc6_frozen"
RAW_BK_DIR="${BASE_DIR}/prof_fixtures/anc6_raw_bk"
OUTROOT="${BASE_DIR}/runs/phase0_prof"

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${LD_LIBRARY_PATH:-}"

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

JOB_TAG="${CCS_JOB_ID:-$$}"
mkdir -p "${OUTROOT}" "${FIXTURE_DIR}/seqs"
CONSOLE_LOG="${OUTROOT}/console_partB_${JOB_TAG}.log"
exec > >(tee "${CONSOLE_LOG}") 2>&1

echo "========================================================================"
echo "[Phase 0 Part B | Full Non-LASTZ Microarchitecture Profile (Die 0: 37C)]"
echo "Start  : $(date -Is)"
echo "Host   : $(hostname) | JobID=${JOB_TAG}"
echo "========================================================================"

SHM_WORK="/dev/shm/p0_cons_${JOB_TAG}"
rm -rf "${SHM_WORK}"
mkdir -p "${SHM_WORK}/seqs"
trap 'rm -rf "${SHM_WORK}" 2>/dev/null || true' EXIT

export OMP_WAIT_POLICY=ACTIVE
export KMP_BLOCKTIME=200
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_SCHEDULE="dynamic,2"
export RC_CONS_TIMING=1
export RC_CHAL_TIMING=1
export RC_HBM_MODE=auto

# ----------------------------------------------------------------------------
# Step 0: Build & time exact pre-cons wrapper inputs from anc6_raw_bk (if needed)
# ----------------------------------------------------------------------------
if [ ! -f "${FIXTURE_DIR}/Anc3_primary.paf" ] || [ ! -f "${FIXTURE_DIR}/anc6.seqfile" ] || [ ! -f "${FIXTURE_DIR}/Anc3.config.xml" ]; then
    echo "=== [0] Reconstructing & Profiling Pre-Cons Wrapper from ${RAW_BK_DIR} ==="
    PREP_SRC="${SHM_WORK}/p0_prep_anc6.cpp"
    PREP_BIN="${SHM_WORK}/p0_prep_anc6"
    cat > "${PREP_SRC}" <<'EOF'
#include "rc_core/rc_paffy_api.h"
#include "rc_xml_config.h"
#include "zstd.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace fs = std::filesystem;

static std::string readZstdFile(const fs::path &p) {
    std::ifstream ifs(p, std::ios::binary | std::ios::ate);
    if (!ifs) throw std::runtime_error("Cannot open " + p.string());
    size_t csz = static_cast<size_t>(ifs.tellg());
    ifs.seekg(0);
    std::string cbuf(csz, '\0');
    if (csz > 0) ifs.read(cbuf.data(), static_cast<std::streamsize>(csz));
    unsigned long long rsz = ZSTD_getFrameContentSize(cbuf.data(), cbuf.size());
    if (rsz == ZSTD_CONTENTSIZE_ERROR) throw std::runtime_error("Bad zstd frame: " + p.string());
    if (rsz != ZSTD_CONTENTSIZE_UNKNOWN) {
        std::string out(static_cast<size_t>(rsz), '\0');
        size_t got = ZSTD_decompress(out.data(), out.size(), cbuf.data(), cbuf.size());
        if (ZSTD_isError(got)) throw std::runtime_error(ZSTD_getErrorName(got));
        out.resize(got);
        return out;
    }
    ZSTD_DStream *ds = ZSTD_createDStream();
    ZSTD_initDStream(ds);
    ZSTD_inBuffer in{cbuf.data(), cbuf.size(), 0};
    std::string out;
    std::vector<char> tmp(1 << 20);
    while (in.pos < in.size) {
        ZSTD_outBuffer ob{tmp.data(), tmp.size(), 0};
        size_t ret = ZSTD_decompressStream(ds, &ob, &in);
        if (ZSTD_isError(ret)) { ZSTD_freeDStream(ds); throw std::runtime_error(ZSTD_getErrorName(ret)); }
        out.append(tmp.data(), ob.pos);
    }
    ZSTD_freeDStream(ds);
    return out;
}

static std::string runChain(const std::vector<std::string> &bufs, bool includeInv,
                            const rc_engine::CactusConfig &cfg, int threads) {
    size_t tot = 0;
    for (const auto &b : bufs) tot += b.size();
    std::string merged;
    merged.reserve(includeInv ? (tot * 2 + 1024) : tot);
    for (const auto &b : bufs) merged += b;
    if (includeInv && !merged.empty()) {
        char *invBuf = nullptr; size_t invLen = 0;
        if (rc_paffy_invert_mem(merged.data(), merged.size(), threads, &invBuf, &invLen) != 0)
            throw std::runtime_error("invert failed");
        if (invBuf && invLen) merged.append(invBuf, invLen);
        std::free(invBuf);
    }
    RcPaffyChainParams pp;
    rc_paffy_params_init_default(&pp);
    pp.max_gap_length              = cfg.chainMaxGapLength;
    pp.chain_gap_open              = cfg.chainGapOpen;
    pp.chain_gap_extend            = cfg.chainGapExtend;
    pp.trim_fraction_chain         = cfg.chainTrimFraction;
    pp.do_tile                     = true;
    pp.do_trim_tails               = true;
    pp.trim_by_identity            = true;
    pp.trim_identity_frac          = cfg.pafTrimIdentity;
    pp.trim_end_frac               = 1.0f;
    pp.cactus_filter_mode          = true;
    pp.output_secondary_alignments = cfg.outputSecondaryAlignments;
    pp.min_primary_chain_score     = cfg.minPrimaryChainScore;
    pp.threads                     = threads;
    char *outBuf = nullptr; size_t outLen = 0;
    if (rc_paffy_pipeline_mem(merged.data(), merged.size(), &pp, &outBuf, &outLen) != 0)
        throw std::runtime_error("pipeline failed");
    std::string out(outBuf ? outBuf : "", outLen);
    std::free(outBuf);
    return out;
}

int main(int argc, char **argv) {
    if (argc < 4) { std::cerr << "Usage: p0_prep_anc6 <raw_bk_dir> <out_dir> <chain_threads>\n"; return 2; }
    fs::path rawDir(argv[1]), outDir(argv[2]);
    int chainT = std::atoi(argv[3]);
    fs::create_directories(outDir);

    auto cfg = rc_engine::CactusConfig::load();
    double t0 = omp_get_wtime();

    // 1. Load ZSTD PAF shards (matching rc_mpi_runner exact sequential load order)
    std::string igPaf;
    for (int b = 0; ; ++b) {
        fs::path bp = rawDir / "paf" / ("ig_0_s0_b" + std::to_string(b) + ".paf.zst");
        if (!fs::is_regular_file(bp)) break;
        igPaf += readZstdFile(bp);
    }
    std::vector<std::string> ogRaw(2);
    for (int ki = 0; ki < 2; ++ki) {
        for (int s = 0; s < 3; ++s) {
            fs::path mp = rawDir / "paf" / ("og_merged_" + std::to_string(ki) + "_s" + std::to_string(s) + ".paf.zst");
            if (fs::is_regular_file(mp)) ogRaw[ki] += readZstdFile(mp);
        }
    }
    double t1 = omp_get_wtime();

    // 2. Invert outgroups (trimIngroups=true)
    std::vector<std::string> ogBufs;
    for (int ki = 0; ki < 2; ++ki) {
        char *invBuf = nullptr; size_t invLen = 0;
        if (rc_paffy_invert_mem(ogRaw[ki].data(), ogRaw[ki].size(), chainT, &invBuf, &invLen) != 0)
            throw std::runtime_error("og invert failed");
        ogBufs.emplace_back(invBuf ? invBuf : "", invLen);
        std::free(invBuf);
        ogRaw[ki].clear(); ogRaw[ki].shrink_to_fit();
    }
    double t2 = omp_get_wtime();

    // 3. Chain IG + OG separately (matching pickIngroupPrimarySeparately=true)
    std::vector<std::string> igVec = {std::move(igPaf)};
    std::string chainedIg = runChain(igVec, true, cfg, chainT);
    igVec.clear();
    double t3 = omp_get_wtime();

    std::string chainedOg = runChain(ogBufs, false, cfg, chainT);
    ogBufs.clear();
    double t4 = omp_get_wtime();

    std::string chainedFinal;
    chainedFinal.reserve(chainedIg.size() + chainedOg.size());
    chainedFinal += chainedIg;
    chainedFinal += chainedOg;
    chainedIg.clear(); chainedIg.shrink_to_fit();
    chainedOg.clear(); chainedOg.shrink_to_fit();

    // 4. trimOutgroups + upconvert
    auto findSeq = [&](const std::string &ev) -> std::string {
        for (auto &ent : fs::recursive_directory_iterator(rawDir / "seqs")) {
            if (ent.is_regular_file() && ent.path().filename() == (ev + ".fa")) return ent.path().string();
        }
        throw std::runtime_error("Missing seq " + ev);
    };
    std::string fGeo = findSeq("geoFor1"), fTae = findSeq("taeGut2");
    std::vector<std::string> ogNames = {"ficAlb2", "aquChr2", "melUnd1"};
    std::vector<std::string> ogIn, ogOut;
    std::vector<const char *> ogInP, ogOutP;
    for (size_t i = 0; i < ogNames.size(); ++i) {
        ogIn.push_back(findSeq(ogNames[i]));
        ogOut.push_back((outDir / ("og_" + std::to_string(i) + ".trim.fa")).string());
    }
    for (auto &s : ogIn) ogInP.push_back(s.c_str());
    for (auto &s : ogOut) ogOutP.push_back(s.c_str());

    char *upBuf = nullptr; size_t upLen = 0;
    if (rc_paffy_trim_outgroups_upconvert_mem(
            chainedFinal.data(), chainedFinal.size(),
            ogInP.data(), ogOutP.data(), ogNames.size(),
            cfg.trimOutgroupFlanking, chainT, &upBuf, &upLen) != 0)
        throw std::runtime_error("trim_outgroups_upconvert failed");
    chainedFinal.assign(upBuf ? upBuf : "", upLen);
    std::free(upBuf);
    double t5 = omp_get_wtime();

    // 5. Split primary / secondary / constraint PAFs
    fs::path primPath = outDir / "Anc3_primary.paf";
    fs::path secPath  = outDir / "Anc3_secondary.paf";
    fs::path conPath  = outDir / "Anc3_constraint.paf";
    FILE *fpPrim = std::fopen(primPath.c_str(), "wb");
    FILE *fpSec  = cfg.outputSecondaryAlignments ? std::fopen(secPath.c_str(), "wb") : nullptr;
    FILE *fpCon  = nullptr;
    const char *p = chainedFinal.data(), *end = p + chainedFinal.size();
    while (p < end) {
        const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? (nl + 1) : end;
        size_t len = static_cast<size_t>(le - p);
        std::string_view sv(p, len);
        bool isSec = (sv.find("tp:A:S") != std::string_view::npos);
        bool isCon = (sv.find("\tct:i:1\t") != std::string_view::npos ||
                      sv.find("\tct:i:1\n") != std::string_view::npos ||
                      sv.find("\tct:i:1\r") != std::string_view::npos);
        if (isCon) { if (!fpCon) fpCon = std::fopen(conPath.c_str(), "wb"); std::fwrite(p, 1, len, fpCon); }
        else if (isSec) { if (fpSec) std::fwrite(p, 1, len, fpSec); }
        else { std::fwrite(p, 1, len, fpPrim); }
        p = le;
    }
    std::fclose(fpPrim);
    if (fpSec) std::fclose(fpSec);
    if (fpCon) std::fclose(fpCon);
    double t6 = omp_get_wtime();

    // 6. Write exact Anc3.config.xml & anc6.seqfile
    uint64_t maxBytes = std::max(fs::file_size(fGeo), fs::file_size(fTae));
    for (auto &o : ogOut) maxBytes = std::max<uint64_t>(maxBytes, fs::file_size(o));
    std::string cfgXml = cfg.buildAncestorConfigXml(2, 0.0551672 + 0.0446712, maxBytes);
    { std::ofstream ofs(outDir / "Anc3.config.xml"); ofs << cfgXml; }
    {
        std::ofstream ofs(outDir / "anc6.seqfile");
        // Exact scaled spanning tree of Anc6 in birds10
        ofs << "((geoFor1:0.0551672,taeGut2:0.0446712)Anc3:0.0146035,ficAlb2:0.0640719,(melUnd1:0.13278138,aquChr2:0.05766483):0.17526352);\n";
        ofs << "geoFor1\t" << fGeo << "\n";
        ofs << "taeGut2\t" << fTae << "\n";
        for (size_t i = 0; i < ogNames.size(); ++i) ofs << ogNames[i] << "\t" << ogOut[i] << "\n";
    }
    std::printf("[M::p0_precons_timing] chainT=%d zstd_load=%.3fs og_invert=%.3fs ig_chain=%.3fs og_chain=%.3fs trim_upconv=%.3fs split_write=%.3fs total=%.3fs prim_MB=%.1f\n",
                chainT, t1-t0, t2-t1, t3-t2, t4-t3, t5-t4, t6-t5, t6-t0,
                static_cast<double>(fs::file_size(primPath)) / (1024.0 * 1024.0));
    return 0;
}
EOF
    clang++ -O3 -std=c++20 -mcpu=hip12 -fopenmp -flto=thin -fuse-ld=lld -Wl,--thinlto-jobs=8 \
        -I"${REPO_DIR}/include" -I"${REPO_DIR}/components/engine" -I"${REPO_DIR}/deps/zstd" \
        "${PREP_SRC}" \
        -Wl,--start-group \
        "${REPO_DIR}/components/engine/librc_engine.a" \
        "${REPO_DIR}/components/paffy/librc_paffy.a" \
        "${REPO_DIR}/components/consolidated/build/lib/stPaf.a" \
        "${REPO_DIR}/components/consolidated/build/lib/sonLib.a" \
        "${REPO_DIR}/deps/zstd/libzstd.a" \
        "${REPO_DIR}/deps/libdeflate/libdeflate.a" \
        -Wl,--end-group -lz -lpthread -lm -o "${PREP_BIN}"

    echo "--- Running pre-cons wrapper profile (chainT=18, exact production setting) ---"
    perf stat -e cycles:u,instructions:u,L1-dcache-loads:u,L1-dcache-load-misses:u,l2d_cache:u,l2d_cache_refill:u,branch-misses:u -- \
        numactl --cpunodebind=0 --preferred=0 "${PREP_BIN}" "${RAW_BK_DIR}" "${SHM_WORK}/prep" 18 2>&1
    cp -f "${SHM_WORK}/prep/"* "${FIXTURE_DIR}/"
    ls -lh "${FIXTURE_DIR}"
fi

# ----------------------------------------------------------------------------
# Step 1: Stage Anc6 inputs into /dev/shm & run 1-Die (37C) hpc_cons --logLevel INFO
# ----------------------------------------------------------------------------
PRIM_SRC="${FIXTURE_DIR}/Anc3_primary.paf"
SEC_SRC="${FIXTURE_DIR}/Anc3_secondary.paf"
CON_SRC="${FIXTURE_DIR}/Anc3_constraint.paf"
CFG_SRC="${FIXTURE_DIR}/Anc3.config.xml"
SF_SRC="${FIXTURE_DIR}/anc6.seqfile"
REF_EV="Anc3"

echo "=== [1] Staging Anc6 inputs into /dev/shm (Die 0) ==="
cp -f "${PRIM_SRC}" "${SHM_WORK}/primary.paf"
[ -f "${SEC_SRC}" ] && cp -f "${SEC_SRC}" "${SHM_WORK}/secondary.paf"
[ -f "${CON_SRC}" ] && cp -f "${CON_SRC}" "${SHM_WORK}/constraint.paf"
cp -f "${CFG_SRC}" "${SHM_WORK}/config.xml"

head -n 1 "${SF_SRC}" > "${SHM_WORK}/anc6.seqfile"
tail -n +2 "${SF_SRC}" | while read -r ev fp; do
    [ -z "${ev}" ] && continue
    bn="${ev}_$(basename "${fp}")"
    cp -f "${fp}" "${SHM_WORK}/seqs/${bn}"
    echo -e "${ev}\t${SHM_WORK}/seqs/${bn}" >> "${SHM_WORK}/anc6.seqfile"
done
ls -lh "${SHM_WORK}" "${SHM_WORK}/seqs"

PERF_REC_EV="cycles:u"
PERF_STAT_EV="cycles:u,instructions:u,L1-dcache-loads:u,L1-dcache-load-misses:u,l2d_cache:u,l2d_cache_refill:u,branch-instructions:u,branch-misses:u"

INFO_LOG="${OUTROOT}/anc6_cons_info_${JOB_TAG}.log"
NUMA_LOG="${OUTROOT}/anc6_cons_numa_${JOB_TAG}.log"
: > "${INFO_LOG}"
: > "${NUMA_LOG}"

CONS_ARGS=(
    --seqFile "${SHM_WORK}/anc6.seqfile"
    --logLevel INFO
    --alignments "${SHM_WORK}/primary.paf"
    --params "${SHM_WORK}/config.xml"
    --outputFile "${SHM_WORK}/${REF_EV}.c2h"
    --outputHalFastaFile "${SHM_WORK}/${REF_EV}.c2h.fa"
    --outputReferenceFile "${SHM_WORK}/${REF_EV}.ref.fa"
    --outgroupEvents "ficAlb2 aquChr2 melUnd1"
    --referenceEvent "${REF_EV}"
    --threads 37
)
[ -f "${SHM_WORK}/secondary.paf" ] && CONS_ARGS+=(--secondaryAlignments "${SHM_WORK}/secondary.paf")
[ -f "${SHM_WORK}/constraint.paf" ] && CONS_ARGS+=(--constraintAlignments "${SHM_WORK}/constraint.paf")

echo "=== [2] Launching 1-Die (Die 0: 37C) hpc_cons --logLevel INFO ==="
T0=$(date +%s)
"${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa 0 --mem-policy preferred hpc_cons "${CONS_ARGS[@]}" > "${INFO_LOG}" 2>&1 &
CONS_PID=$!

CUR_PHASE="INIT"
STAT_PID=""
REC_PID=""

stop_phase_perf() {
    if [ -n "${STAT_PID}" ]; then
        kill -INT "${STAT_PID}" 2>/dev/null || true
        wait "${STAT_PID}" 2>/dev/null || true
        STAT_PID=""
    fi
    if [ -n "${REC_PID}" ]; then
        kill -INT "${REC_PID}" 2>/dev/null || true
        wait "${REC_PID}" 2>/dev/null || true
        REC_PID=""
    fi
}

start_phase_perf() {
    local ph="$1"
    stop_phase_perf
    CUR_PHASE="${ph}"
    echo "[PROF +$(($(date +%s) - T0))s] >>> ENTER PHASE ${ph} (PID=${CONS_PID})" | tee -a "${NUMA_LOG}"
    # Run perf collector strictly on Die 1 so Die 0 compute cores are 100% undisturbed!
    numactl --cpunodebind=1 --membind=1 \
        perf stat -p "${CONS_PID}" -e "${PERF_STAT_EV}" -o "${OUTROOT}/perf_stat_${ph}_${JOB_TAG}.txt" >/dev/null 2>&1 &
    STAT_PID=$!
    numactl --cpunodebind=1 --membind=1 \
        perf record -F 99 -e "${PERF_REC_EV}" -p "${CONS_PID}" -o "${SHM_WORK}/perf_rec_${ph}.data" >/dev/null 2>&1 &
    REC_PID=$!
}

LAST_NUMA=0
while kill -0 "${CONS_PID}" 2>/dev/null; do
    if [ "${CUR_PHASE}" = "INIT" ] && grep -q "Starting annealing round" "${INFO_LOG}" 2>/dev/null; then
        start_phase_perf "CAF"
    elif [ "${CUR_PHASE}" = "CAF" ] && grep -q "Ran extended flowers ready for bar" "${INFO_LOG}" 2>/dev/null; then
        start_phase_perf "BAR"
    elif [ "${CUR_PHASE}" = "BAR" ] && grep -q "Ran cactus bar" "${INFO_LOG}" 2>/dev/null; then
        start_phase_perf "REF"
    elif [ "${CUR_PHASE}" = "REF" ] && grep -q "Ran cactus make reference top down" "${INFO_LOG}" 2>/dev/null; then
        start_phase_perf "C2H"
    fi

    NOW=$(date +%s)
    if [ $((NOW - LAST_NUMA)) -ge 5 ]; then
        LAST_NUMA="${NOW}"
        ELAP=$((NOW - T0))
        RSS="$(awk '/VmRSS:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
        HWM="$(awk '/VmHWM:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
        THR="$(awk '/Threads:/{print $2}' "/proc/${CONS_PID}/status" 2>/dev/null || echo 0)"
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
                d0 = kb[0] + 0; h16 = kb[16] + 0; s0_rem = 0; s1_rem = 0;
                for (k in kb) {
                    if (k >= 1 && k < 8) s0_rem += kb[k];
                    else if (k >= 8 && k < 16) s1_rem += kb[k];
                }
                printf("N0_DDR=%.2fGiB sameSktRem=%.2fGiB xSktRem=%.2fGiB N16_HBM=%.2fGiB",
                       d0/1048576.0, s0_rem/1048576.0, s1_rem/1048576.0, h16/1048576.0);
            }
        ' "/proc/${CONS_PID}/numa_maps" 2>/dev/null || echo "numa=N/A")"
        printf "[NUMA +%4ds | %-4s] thr=%2s VmRSS=%6.2fGiB VmHWM=%6.2fGiB %s\n" \
            "${ELAP}" "${CUR_PHASE}" "${THR}" \
            "$(awk "BEGIN{printf \"%.2f\", ${RSS}/1048576.0}")" \
            "$(awk "BEGIN{printf \"%.2f\", ${HWM}/1048576.0}")" \
            "${NUMA_SUM}" >> "${NUMA_LOG}"
    fi
    sleep 1
done

wait "${CONS_PID}"
CONS_RC=$?
stop_phase_perf
T1=$(date +%s)
echo "=== hpc_cons exited rc=${CONS_RC} in $((T1 - T0))s ==="

echo "=== [3] Detailed Sub-Stage Timings from INFO_LOG ==="
grep -E "caf-timing:|Ran extended|Ran cactus|Dumped |rc_cons_timing" "${INFO_LOG}" || true

echo "=== [4] Per-Phase Peak Memory & Same-Socket vs Cross-Socket NUMA Spill ==="
awk '
/\[NUMA / {
    ph = $4; gsub(/\]/, "", ph);
    for (i = 1; i <= NF; i++) {
        if ($i ~ /^VmRSS=/)      { v = substr($i, 7);  sub(/GiB/, "", v); if (v+0 > mrss[ph]+0) mrss[ph] = v+0; }
        if ($i ~ /^N0_DDR=/)     { v = substr($i, 8);  sub(/GiB/, "", v); if (v+0 > mn0[ph]+0)  mn0[ph]  = v+0; }
        if ($i ~ /^sameSktRem=/) { v = substr($i, 12); sub(/GiB/, "", v); if (v+0 > ms0[ph]+0)  ms0[ph]  = v+0; }
        if ($i ~ /^xSktRem=/)    { v = substr($i, 9);  sub(/GiB/, "", v); if (v+0 > ms1[ph]+0)  ms1[ph]  = v+0; }
        if ($i ~ /^N16_HBM=/)    { v = substr($i, 9);  sub(/GiB/, "", v); if (v+0 > mhbm[ph]+0) mhbm[ph] = v+0; }
    }
    seen[ph] = 1;
}
END {
    for (ph in seen) {
        printf("  %-5s | peakVmRSS=%6.2f GiB | N0_DDR=%6.2f GiB | sameSktRem=%6.2f GiB | xSktRem=%6.2f GiB | N16_HBM=%6.2f GiB\n",
               ph, mrss[ph]+0, mn0[ph]+0, ms0[ph]+0, ms1[ph]+0, mhbm[ph]+0);
    }
}' "${NUMA_LOG}" | sort

for ph in CAF BAR REF C2H; do
    echo "========================================================================"
    echo "=== [5] PHASE ${ph} — perf stat ==="
    cat "${OUTROOT}/perf_stat_${ph}_${JOB_TAG}.txt" 2>/dev/null || echo "(no perf stat for ${ph})"
    echo "=== [6] PHASE ${ph} — perf report Top-25 Hotspots (no-children) ==="
    if [ -s "${SHM_WORK}/perf_rec_${ph}.data" ]; then
        perf report --stdio --no-children --percent-limit 0.5 -i "${SHM_WORK}/perf_rec_${ph}.data" \
            > "${OUTROOT}/perf_report_${ph}_${JOB_TAG}.txt" 2>/dev/null || true
        head -n 45 "${OUTROOT}/perf_report_${ph}_${JOB_TAG}.txt" 2>/dev/null || true
    else
        echo "(no perf record data for ${ph})"
    fi
done

# ----------------------------------------------------------------------------
# Step 2: Standalone CHAL Profile (/dev/shm vs /home/share + perf stat/record!)
# ----------------------------------------------------------------------------
CHAL_BIN="${REPO_DIR}/bin/rabbit-halAppendCactusSubtree"
[ ! -x "${CHAL_BIN}" ] && CHAL_BIN="${REPO_DIR}/components/chal/rabbit-halAppendCactusSubtree"
if [ -f "${SHM_WORK}/${REF_EV}.c2h" ] && [ -f "${SHM_WORK}/${REF_EV}.c2h.fa" ] && [ -x "${CHAL_BIN}" ]; then
    echo "========================================================================"
    echo "=== [7] Standalone CHAL Profile (/dev/shm vs /home/share + perf) ==="
    ls -lh "${SHM_WORK}/${REF_EV}.c2h" "${SHM_WORK}/${REF_EV}.c2h.fa"
    NW_FILE="${SHM_WORK}/anc6.nw"
    echo "(geoFor1:0.0551672,taeGut2:0.0446712)${REF_EV};" > "${NW_FILE}"

    echo "--- CHAL Case 1: Output to /dev/shm (tmpfs) + perf stat ---"
    TC0=$(date +%s.%N)
    RC_CHAL_TIMING=1 perf stat -e "${PERF_STAT_EV}" -- \
        numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "${SHM_WORK}/${REF_EV}.c2h" "${SHM_WORK}/${REF_EV}.c2h.fa" \
        "${NW_FILE}" "${SHM_WORK}/out_tmpfs.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 2>&1 || true
    TC1=$(date +%s.%N)
    awk "BEGIN{printf \"CHAL_TMPFS_WALL=%.2fs\n\", ${TC1}-${TC0}}"

    echo "--- CHAL Case 2: Output to /home/share (shared FS) ---"
    TC2=$(date +%s.%N)
    RC_CHAL_TIMING=1 numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "${SHM_WORK}/${REF_EV}.c2h" "${SHM_WORK}/${REF_EV}.c2h.fa" \
        "${NW_FILE}" "${OUTROOT}/out_shared_${JOB_TAG}.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 2>&1 || true
    TC3=$(date +%s.%N)
    awk "BEGIN{printf \"CHAL_SHAREDFS_WALL=%.2fs\n\", ${TC3}-${TC2}}"
    rm -f "${OUTROOT}/out_shared_${JOB_TAG}.chal"

    echo "--- CHAL Perf Record Top-25 Hotspots ---"
    numactl --cpunodebind=1 --membind=1 perf record -F 99 -e "${PERF_REC_EV}" -o "${SHM_WORK}/perf_rec_CHAL.data" -- \
        numactl --cpunodebind=0 --preferred=0 "${CHAL_BIN}" \
        "${SHM_WORK}/${REF_EV}.c2h" "${SHM_WORK}/${REF_EV}.c2h.fa" \
        "${NW_FILE}" "${SHM_WORK}/out_tmpfs2.chal" \
        --outgroups "ficAlb2,aquChr2,melUnd1" --threads 37 >/dev/null 2>&1 || true
    if [ -s "${SHM_WORK}/perf_rec_CHAL.data" ]; then
        perf report --stdio --no-children --percent-limit 0.5 -i "${SHM_WORK}/perf_rec_CHAL.data" \
            > "${OUTROOT}/perf_report_CHAL_${JOB_TAG}.txt" 2>/dev/null || true
        head -n 45 "${OUTROOT}/perf_report_CHAL_${JOB_TAG}.txt" 2>/dev/null || true
    fi
fi

echo "=== [Phase 0 Part B COMPLETE] $(date -Is) ==="
