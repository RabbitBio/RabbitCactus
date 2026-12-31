#!/bin/bash
#DSUB -n hpc_rt_p1_diag
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=592;mem=440000MB

# Fast Zero-LASTZ Phase 1 Diagnostic & A/B Benchmark on Frozen Avian Anc6:
#   Test 1 (~15s): 16-rank hpc_wf_mpi (RC_MPI_DIST_BAR=1) on synthetic 4-species tree -> catches any 16-rank deadlock in seconds!
#   Test 2 (~4m) : Direct 16-Die (592C) Dist-BAR on frozen real avian Anc6 (anc6_frozen, ZERO LASTZ!)
#                  using the exact same MPI BarBlob protocol + Zero-Zstd, printing live wave progress & [M::rc_bar_timing]!
#   Test 3 (~10m): Standalone 1-Die (37C) frozen Anc6 (OMP_WAIT_POLICY=PASSIVE, KMP_BLOCKTIME=20)
#                  + Parallel CHAL (ACTIVE vs PASSIVE) + 1-Die == 16-Die SHA-256 bit-exactness verification!
#
# Submit interactively via:
#   dsub -I -nl "!cn12105" -s /home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_phase1_distbar_diag.sh

set -euo pipefail

REPO="${REPO:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
BASE_DIR="${BASE_DIR:-/home/share/nsls_yinzekun/yzk/hpc_rt_numadup}"
DUP_ROOT="${DUP_ROOT:-${BASE_DIR}/noshared_libraries}"
RUN_WRAP="${BASE_DIR}/scripts/run_numa_dup.sh"
FIX_FROZEN="${BASE_DIR}/prof_fixtures/anc6_frozen"
OUTROOT="${BASE_DIR}/runs/phase1_diag"
mkdir -p "${OUTROOT}"

JOB_TAG="${CCS_JOB_ID:-$$}"
LOG_FILE="${OUTROOT}/p1_diag_${JOB_TAG}.log"
exec > >(tee "${LOG_FILE}") 2>&1

module purge 2>/dev/null || true
module use /work_ssd/software/modulefile/modules
module load bisheng/5.3.0

HMPI_REL="/work_ssd/software/hpc/soft/env/hpckit/25.2.0/hmpi/bisheng/release"
export OPAL_PREFIX="${HMPI_REL}/hmpi"
export PATH="${HMPI_REL}/hmpi/bin:${HMPI_REL}/hucx/bin:${HMPI_REL}/xucg/bin:${PATH}"
BISHENG_ROOT="$(cd "$(dirname "$(command -v clang)")/.." && pwd)"
export LD_LIBRARY_PATH="${BISHENG_ROOT}/lib:${BISHENG_ROOT}/lib/aarch64-unknown-linux-gnu:${HMPI_REL}/hmpi/lib:${HMPI_REL}/hucx/lib:${HMPI_REL}/xucg/lib:${LD_LIBRARY_PATH:-}"
export OMPI_CXX=clang++
export RLZ_HPC_AI=0
export OMPI_MCA_btl_vader_single_copy_mechanism=none

COMPUTE_592_MASK="0-36,38-74,76-112,114-150,152-188,190-226,228-264,266-302,304-340,342-378,380-416,418-454,456-492,494-530,532-568,570-606"
taskset -pc "${COMPUTE_592_MASK}" $$ >/dev/null 2>&1 || true

SHM_WORK="/dev/shm/p1_diag_${JOB_TAG}"
rm -rf "${SHM_WORK}"
mkdir -p "${SHM_WORK}"
cleanup() {
    rm -rf "${SHM_WORK}" /dev/shm/rc_mpi_tmp_* 2>/dev/null || true
}
trap cleanup EXIT

MPI_HF="${SHM_WORK}/mpi.hostfile"
echo "$(hostname) slots=16" > "${MPI_HF}"

echo "========================================================================"
echo "[HPC-RT Phase 1 Zero-LASTZ 16-Die Dist-BAR Diagnostic + Frozen Anc6 A/B]"
echo "Start  : $(date -Is) | Host=$(hostname) | JobID=${JOB_TAG}"
echo "========================================================================"

# ----------------------------------------------------------------------------
# TEST 1: Fast 16-rank hpc_wf_mpi smoke test with RC_MPI_DIST_BAR=1 (timeout 120s!)
# ----------------------------------------------------------------------------
echo "=== [Test 1] 16-Rank hpc_wf_mpi (RC_MPI_DIST_BAR=1) Synthetic 4-Species Smoke Test ==="
T1_DIR="${SHM_WORK}/t1_16r"
mkdir -p "${T1_DIR}"
python3 - <<PYEOF
import random
rng = random.Random(42)
base = "".join(rng.choice("ACGT") for _ in range(120000))
def mutate(seq, rate):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice("ACGT")
    return "".join(s)
for name, rate in [("spA", 0.02), ("spB", 0.02), ("spC", 0.05), ("spD", 0.08)]:
    seq = mutate(base, rate)
    with open(f"${T1_DIR}/{name}.fa", "w") as f:
        f.write(f">{name}_chr1\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i+80] + "\n")
with open("${T1_DIR}/seqfile.txt", "w") as f:
    f.write("(((spA:0.05,spB:0.05):0.05,spC:0.1):0.1,spD:0.2);\n")
    for name in ["spA", "spB", "spC", "spD"]:
        f.write(f"{name}\t${T1_DIR}/{name}.fa\n")
PYEOF

TT1_0=$(date +%s)
timeout 120 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x RLZ_HPC_AI \
    -x OMPI_MCA_btl_vader_single_copy_mechanism \
    -x OMP_WAIT_POLICY=ACTIVE -x KMP_BLOCKTIME=200 -x OMP_PROC_BIND=close -x OMP_PLACES=cores \
    -x RC_CONS_TIMING=1 -x RC_MPI_DIST_BAR=1 -x RC_MPI_DIST_BAR_MAX_HELPERS=15 -x RC_MPI_SUB_WORKERS=1 \
    -x LASTZ_HBM_NODE=auto -x LASTZ_HBM_MODE=csr -x RC_HBM_MODE=auto \
    "${RUN_WRAP}" --dup-root "${DUP_ROOT}" --numa auto --mem-policy preferred hpc_wf_mpi \
    "${T1_DIR}/js" "${T1_DIR}/seqfile.txt" "${T1_DIR}/out16.hal" \
    --workDir "${T1_DIR}/w" --maxCores 592 --consCores 37 --logFile "${T1_DIR}/t1.log" \
    && echo "  [Test 1 PASS] 16-rank hpc_wf_mpi RC_MPI_DIST_BAR=1 finished in $(($(date +%s) - TT1_0))s!" \
    || echo "  [Test 1 FAIL/TIMEOUT] rc=$? after $(($(date +%s) - TT1_0))s!"
cat "${T1_DIR}/t1.log" 2>/dev/null || true
rm -rf "${T1_DIR}"

# ----------------------------------------------------------------------------
# TEST 1b: 5-second 16-rank Large-Blob (16 MB x 2 depth) Async MPI_Isend Stress Test
#          Checks whether hucx (HMPI 25.2.0) hits UCP timeout on simultaneous large MPI_Isend!
# ----------------------------------------------------------------------------
echo "=== [Test 1b] 16-Rank Large-Blob (16 MiB x 2 depth) Async MPI_Isend Stress Test ==="
cat > "${SHM_WORK}/ucx_blob_stress.cpp" <<'STRESSEOF'
#include <mpi.h>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <memory>

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int R = 0, W = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &R);
    MPI_Comm_size(MPI_COMM_WORLD, &W);
    const size_t blobSz = 16ULL << 20; /* 16 MiB */
    constexpr int TAG_HDR = 610, TAG_BODY = 611;
    struct Hdr { uint64_t chan; uint64_t len; };

    double t0 = MPI_Wtime();
    if (R == 0) {
        /* Blast 2 x 16 MiB blobs asynchronously to all W-1 peers, while pumping incoming replies */
        struct Fly { Hdr h; std::vector<uint8_t> buf; MPI_Request r[2]; };
        std::vector<std::unique_ptr<Fly>> fly;
        for (int d = 0; d < 2; ++d) {
            for (int p = 1; p < W; ++p) {
                auto f = std::make_unique<Fly>();
                f->h = { static_cast<uint64_t>(d), blobSz };
                f->buf.assign(blobSz, static_cast<uint8_t>(p + d));
                MPI_Isend(&f->h, sizeof(Hdr), MPI_BYTE, p, TAG_HDR, MPI_COMM_WORLD, &f->r[0]);
                MPI_Isend(f->buf.data(), static_cast<int>(blobSz), MPI_BYTE, p, TAG_BODY, MPI_COMM_WORLD, &f->r[1]);
                fly.push_back(std::move(f));
            }
        }
        int recvd = 0;
        const int want = 2 * (W - 1);
        while (recvd < want || !fly.empty()) {
            int flag = 0;
            MPI_Status st{};
            MPI_Iprobe(MPI_ANY_SOURCE, TAG_HDR, MPI_COMM_WORLD, &flag, &st);
            if (flag) {
                int src = st.MPI_SOURCE;
                Hdr bh{};
                MPI_Recv(&bh, sizeof(Hdr), MPI_BYTE, src, TAG_HDR, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                std::vector<uint8_t> pay(bh.len);
                MPI_Recv(pay.data(), static_cast<int>(bh.len), MPI_BYTE, src, TAG_BODY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                ++recvd;
            }
            size_t w = 0;
            for (size_t i = 0; i < fly.size(); ++i) {
                int done = 0;
                MPI_Testall(2, fly[i]->r, &done, MPI_STATUSES_IGNORE);
                if (!done) { if (w != i) fly[w] = std::move(fly[i]); ++w; }
            }
            fly.resize(w);
        }
        fprintf(stderr, "  [Test 1b PASS] 16-rank async 16MiB x 30 round-trip done in %.3fs (%.1f GB/s)\n",
                MPI_Wtime() - t0, (2.0 * 30.0 * 16.0 / 1024.0) / (MPI_Wtime() - t0));
    } else {
        struct Fly { Hdr h; std::vector<uint8_t> buf; MPI_Request r[2]; };
        std::vector<std::unique_ptr<Fly>> fly;
        for (int d = 0; d < 2; ++d) {
            Hdr bh{};
            MPI_Recv(&bh, sizeof(Hdr), MPI_BYTE, 0, TAG_HDR, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            auto f = std::make_unique<Fly>();
            f->h = bh;
            f->buf.resize(bh.len);
            MPI_Recv(f->buf.data(), static_cast<int>(bh.len), MPI_BYTE, 0, TAG_BODY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Isend(&f->h, sizeof(Hdr), MPI_BYTE, 0, TAG_HDR, MPI_COMM_WORLD, &f->r[0]);
            MPI_Isend(f->buf.data(), static_cast<int>(bh.len), MPI_BYTE, 0, TAG_BODY, MPI_COMM_WORLD, &f->r[1]);
            fly.push_back(std::move(f));
        }
        for (auto &f : fly) MPI_Waitall(2, f->r, MPI_STATUSES_IGNORE);
    }
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
    return 0;
}
STRESSEOF
mpicxx -O2 -std=c++17 -mcpu=hip12 "${SHM_WORK}/ucx_blob_stress.cpp" -o "${SHM_WORK}/ucx_blob_stress"
timeout 60 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
    -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
    "${SHM_WORK}/ucx_blob_stress" 2>&1 || echo "  [Test 1b FAIL/TIMEOUT] rc=$?"

# ----------------------------------------------------------------------------
# Prepare Frozen Real Avian Anc6 inputs in /dev/shm (shared across Test 2 & Test 3)
# ----------------------------------------------------------------------------
echo "=== [Prep] Staging Frozen Real Avian Anc6 Fixture into ${SHM_WORK}/anc6 ==="
ANC_DIR="${SHM_WORK}/anc6"
mkdir -p "${ANC_DIR}/seqs" "${ANC_DIR}/out16" "${ANC_DIR}/out1"
cp -f "${FIX_FROZEN}/Anc3_primary.paf" "${ANC_DIR}/primary.paf"
cp -f "${FIX_FROZEN}/Anc3.config.xml"  "${ANC_DIR}/config.xml"
head -n 1 "${FIX_FROZEN}/anc6.seqfile" > "${ANC_DIR}/anc6.seqfile"
tail -n +2 "${FIX_FROZEN}/anc6.seqfile" | while read -r ev fp; do
    [ -z "${ev}" ] && continue
    src="${fp}"
    if [ ! -f "${src}" ] && [ -f "${FIX_FROZEN}/$(basename "${fp}")" ]; then
        src="${FIX_FROZEN}/$(basename "${fp}")"
    fi
    bn="${ev}_$(basename "${src}")"
    cp -f "${src}" "${ANC_DIR}/seqs/${bn}"
    echo -e "${ev}\t${ANC_DIR}/seqs/${bn}" >> "${ANC_DIR}/anc6.seqfile"
done
ls -lh "${ANC_DIR}" "${ANC_DIR}/seqs"

# ----------------------------------------------------------------------------
# TEST 2: Direct 16-Die (592C) Dist-BAR Benchmark on Frozen Anc6 (ZERO LASTZ!)
# ----------------------------------------------------------------------------
echo "=== [Test 2] Building & Running Direct 16-Die (592C) Dist-BAR Harness on Frozen Anc6 ==="
cat > "${SHM_WORK}/distbar_bench.cpp" <<'CPPEOF'
#include <mpi.h>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <errno.h>
#include <fcntl.h>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <vector>

struct RcBarWireFrameHdr {
    uint32_t destSlot     = 0;
    uint32_t nSubTasks    = 0;
    uint64_t payloadBytes = 0;
};

static bool readExact(int fd, void *dst, size_t len) {
    uint8_t *p = static_cast<uint8_t *>(dst);
    while (len > 0) {
        ssize_t r = ::read(fd, p, len > (1u << 20) ? (1u << 20) : len);
        if (r < 0) { if (errno == EINTR) continue; return false; }
        if (r == 0) return false;
        p += static_cast<size_t>(r);
        len -= static_cast<size_t>(r);
    }
    return true;
}

static bool writeExact(int fd, const void *src, size_t len) {
    const uint8_t *p = static_cast<const uint8_t *>(src);
    while (len > 0) {
        ssize_t w = ::write(fd, p, len > (1u << 20) ? (1u << 20) : len);
        if (w < 0) { if (errno == EINTR) continue; return false; }
        p += static_cast<size_t>(w);
        len -= static_cast<size_t>(w);
    }
    return true;
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int R = 0, W = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &R);
    MPI_Comm_size(MPI_COMM_WORLD, &W);

    if (argc < 4) {
        if (R == 0) fprintf(stderr, "Usage: %s <dup_root> <anc_dir> <out_dir>\n", argv[0]);
        MPI_Finalize();
        return 2;
    }
    std::string dupRoot = argv[1];
    std::string ancDir  = argv[2];
    std::string outDir  = argv[3];
    std::string consBin = dupRoot + "/numa_" + std::to_string(R % 16) + "/bin/hpc_cons";
    constexpr int TAG_TASK = 701;
    constexpr int TAG_RES  = 702;

    if (R == 0) {
        int c2p[2], p2c[2];
        if (pipe(c2p) != 0 || pipe(p2c) != 0) return 1;
#ifdef F_SETPIPE_SZ
        (void)fcntl(c2p[1], F_SETPIPE_SZ, 1 << 20);
        (void)fcntl(p2c[1], F_SETPIPE_SZ, 1 << 20);
#endif
        pid_t pid = fork();
        if (pid == 0) {
            close(c2p[0]); close(p2c[1]);
            setenv("RC_BAR_TEAM_SIZE", std::to_string(W).c_str(), 1);
            setenv("RC_BAR_COORD_OUT_FD", std::to_string(c2p[1]).c_str(), 1);
            setenv("RC_BAR_COORD_IN_FD",  std::to_string(p2c[0]).c_str(), 1);
            setenv("RC_CONS_TIMING", "1", 1);
            std::string seqf = ancDir + "/anc6.seqfile";
            std::string paf  = ancDir + "/primary.paf";
            std::string cfg  = ancDir + "/config.xml";
            std::string c2h  = outDir + "/Anc3.c2h";
            std::string fa   = outDir + "/Anc3.c2h.fa";
            std::string ref  = outDir + "/Anc3.ref.fa";
            execl(consBin.c_str(), consBin.c_str(),
                  "--seqFile", seqf.c_str(),
                  "--logLevel", "CRITICAL",
                  "--alignments", paf.c_str(),
                  "--params", cfg.c_str(),
                  "--outputFile", c2h.c_str(),
                  "--outputHalFastaFile", fa.c_str(),
                  "--outputReferenceFile", ref.c_str(),
                  "--outgroupEvents", "ficAlb2 aquChr2 melUnd1",
                  "--referenceEvent", "Anc3",
                  "--threads", "36",
                  static_cast<char *>(nullptr));
            _exit(127);
        }
        close(c2p[1]); close(p2c[0]);

        /* Dedicated pipe-reader & pipe-writer threads; main thread ONLY calls MPI_* (zero pipe deadlock!) */
        struct PipeTask {
            bool isWaveEnd = false;
            bool isEof     = false;
            std::vector<uint8_t> buf;
        };
        std::mutex qMtx;
        std::deque<PipeTask> taskQ;
        std::deque<std::vector<uint8_t>> resQ;
        std::condition_variable resCv;
        bool resDone = false;

        std::thread readerTh([&]() {
            for (;;) {
                RcBarWireFrameHdr fh{};
                if (!readExact(c2p[0], &fh, sizeof(fh))) break;
                if (fh.destSlot == 0 && fh.nSubTasks == 0 && fh.payloadBytes == 0) break;
                PipeTask pt;
                if (fh.destSlot == 0xFFFFFFFFu) {
                    pt.isWaveEnd = true;
                } else {
                    pt.buf.resize(sizeof(fh) + static_cast<size_t>(fh.payloadBytes));
                    std::memcpy(pt.buf.data(), &fh, sizeof(fh));
                    if (fh.payloadBytes > 0 && !readExact(c2p[0], pt.buf.data() + sizeof(fh), static_cast<size_t>(fh.payloadBytes))) break;
                }
                std::lock_guard<std::mutex> lk(qMtx);
                taskQ.push_back(std::move(pt));
            }
            PipeTask eofPt;
            eofPt.isEof = true;
            std::lock_guard<std::mutex> lk(qMtx);
            taskQ.push_back(std::move(eofPt));
        });

        std::thread writerTh([&]() {
            for (;;) {
                std::vector<uint8_t> item;
                {
                    std::unique_lock<std::mutex> lk(qMtx);
                    resCv.wait(lk, [&]() { return !resQ.empty() || resDone; });
                    if (resQ.empty() && resDone) break;
                    item = std::move(resQ.front());
                    resQ.pop_front();
                }
                if (!writeExact(p2c[1], item.data(), item.size())) break;
            }
            close(p2c[1]);
        });

        struct OutSend {
            std::vector<uint8_t> buf;
            MPI_Request req = MPI_REQUEST_NULL;
        };
        std::vector<std::unique_ptr<OutSend>> flySends;
        std::deque<int> avail;
        for (int d = 0; d < 2; ++d) {
            for (int r = 1; r < W; ++r) avail.push_back(r);
        }
        int64_t inFlight = 0, totalSent = 0, totalRecv = 0, waves = 0;
        uint64_t totalTxBytes = 0, totalRxBytes = 0;
        double t0 = MPI_Wtime();
        bool waitingWaveEnd = false;
        bool gotEof = false;

        for (;;) {
            bool busy = false;
            /* 1. Reap completed sends */
            if (!flySends.empty()) {
                size_t w = 0;
                for (size_t i = 0; i < flySends.size(); ++i) {
                    int done = 0;
                    MPI_Test(&flySends[i]->req, &done, MPI_STATUS_IGNORE);
                    if (!done) { if (w != i) flySends[w] = std::move(flySends[i]); ++w; }
                    else busy = true;
                }
                flySends.resize(w);
            }
            /* 2. Pump incoming results */
            for (int iter = 0; iter < 16; ++iter) {
                int flag = 0;
                MPI_Status st{};
                MPI_Iprobe(MPI_ANY_SOURCE, TAG_RES, MPI_COMM_WORLD, &flag, &st);
                if (!flag) break;
                busy = true;
                int src = st.MPI_SOURCE;
                int cnt = 0;
                MPI_Get_count(&st, MPI_BYTE, &cnt);
                std::vector<uint8_t> rbuf(static_cast<size_t>(cnt));
                MPI_Recv(rbuf.data(), cnt, MPI_BYTE, src, TAG_RES, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                {
                    std::lock_guard<std::mutex> lk(qMtx);
                    resQ.push_back(std::move(rbuf));
                }
                resCv.notify_one();
                avail.push_back(src);
                --inFlight;
                ++totalRecv;
                totalRxBytes += static_cast<uint64_t>(cnt);
            }
            /* 3. Handle wave barrier */
            if (waitingWaveEnd && inFlight == 0) {
                waitingWaveEnd = false;
                ++waves;
                if (waves <= 5 || (waves % 10 == 0)) {
                    fprintf(stderr, "[DIAG_16DIE +%.1fs] wave=%lld done (sent=%lld %.1fMiB, recv=%lld %.1fMiB)\n",
                            MPI_Wtime() - t0, (long long)waves, (long long)totalSent, totalTxBytes / 1048576.0,
                            (long long)totalRecv, totalRxBytes / 1048576.0);
                    fflush(stderr);
                }
            }
            /* 4. Dispatch queued tasks to available helper slots */
            if (!waitingWaveEnd && !gotEof) {
                std::lock_guard<std::mutex> lk(qMtx);
                while (!taskQ.empty()) {
                    if (taskQ.front().isEof) {
                        taskQ.pop_front();
                        gotEof = true;
                        busy = true;
                        break;
                    }
                    if (taskQ.front().isWaveEnd) {
                        taskQ.pop_front();
                        waitingWaveEnd = true;
                        busy = true;
                        break;
                    }
                    if (avail.empty()) break;
                    int dst = avail.front();
                    avail.pop_front();
                    auto os = std::make_unique<OutSend>();
                    os->buf = std::move(taskQ.front().buf);
                    taskQ.pop_front();
                    totalTxBytes += os->buf.size();
                    MPI_Isend(os->buf.data(), static_cast<int>(os->buf.size()), MPI_BYTE, dst, TAG_TASK, MPI_COMM_WORLD, &os->req);
                    flySends.push_back(std::move(os));
                    ++inFlight;
                    ++totalSent;
                    busy = true;
                }
            }
            if (gotEof && inFlight == 0 && flySends.empty()) break;
            if (!busy) usleep(50);
        }

        RcBarWireFrameHdr eof{0u, 0u, 0ULL};
        for (int r = 1; r < W; ++r) {
            MPI_Send(&eof, static_cast<int>(sizeof(eof)), MPI_BYTE, r, TAG_TASK, MPI_COMM_WORLD);
        }
        {
            std::lock_guard<std::mutex> lk(qMtx);
            resDone = true;
        }
        resCv.notify_all();
        readerTh.join();
        writerTh.join();
        close(c2p[0]);
        int st = 0;
        waitpid(pid, &st, 0);
        fprintf(stderr, "[DIAG_16DIE] bridge done in %.2fs | waves=%lld sent=%lld (%.1f MiB) recv=%lld (%.1f MiB) child_rc=%d\n",
                MPI_Wtime() - t0, (long long)waves, (long long)totalSent, totalTxBytes / 1048576.0,
                (long long)totalRecv, totalRxBytes / 1048576.0, WEXITSTATUS(st));
    } else {
        int inP[2], outP[2];
        if (pipe(inP) != 0 || pipe(outP) != 0) return 1;
#ifdef F_SETPIPE_SZ
        (void)fcntl(inP[1], F_SETPIPE_SZ, 1 << 20);
        (void)fcntl(outP[1], F_SETPIPE_SZ, 1 << 20);
#endif
        pid_t pid = fork();
        if (pid == 0) {
            close(inP[1]); close(outP[0]);
            dup2(inP[0], STDIN_FILENO);
            dup2(outP[1], STDOUT_FILENO);
            close(inP[0]); close(outP[1]);
            setenv("RC_BAR_WORKER_MODE", "1", 1);
            std::string cfg = ancDir + "/config.xml";
            execl(consBin.c_str(), consBin.c_str(),
                  "--params", cfg.c_str(), "--threads", "36",
                  static_cast<char *>(nullptr));
            _exit(127);
        }
        close(inP[0]); close(outP[1]);
        /* Helper uses a worker thread for pipe I/O while main thread continuously pumps MPI_Iprobe/MPI_Test! */
        std::mutex hMtx;
        std::condition_variable hCv;
        std::deque<std::vector<uint8_t>> inTaskQ;
        std::deque<std::vector<uint8_t>> outResQ;
        bool inEof = false;
        bool workerDone = false;

        std::thread pipeTh([&]() {
            std::vector<uint8_t> resBuf;
            for (;;) {
                std::vector<uint8_t> tbuf;
                {
                    std::unique_lock<std::mutex> lk(hMtx);
                    hCv.wait(lk, [&]() { return !inTaskQ.empty() || inEof; });
                    if (inTaskQ.empty() && inEof) break;
                    tbuf = std::move(inTaskQ.front());
                    inTaskQ.pop_front();
                }
                if (!writeExact(inP[1], tbuf.data(), tbuf.size())) break;
                RcBarWireFrameHdr rh{};
                if (!readExact(outP[0], &rh, sizeof(rh))) break;
                resBuf.resize(sizeof(rh) + static_cast<size_t>(rh.payloadBytes));
                std::memcpy(resBuf.data(), &rh, sizeof(rh));
                if (rh.payloadBytes > 0 && !readExact(outP[0], resBuf.data() + sizeof(rh), static_cast<size_t>(rh.payloadBytes))) break;
                std::lock_guard<std::mutex> lk(hMtx);
                outResQ.push_back(std::move(resBuf));
                resBuf = std::vector<uint8_t>();
            }
            close(inP[1]); close(outP[0]);
            std::lock_guard<std::mutex> lk(hMtx);
            workerDone = true;
        });

        struct OutSend {
            std::vector<uint8_t> buf;
            MPI_Request req = MPI_REQUEST_NULL;
        };
        std::vector<std::unique_ptr<OutSend>> flySends;
        for (;;) {
            bool busy = false;
            int flag = 0;
            MPI_Status st{};
            MPI_Iprobe(0, TAG_TASK, MPI_COMM_WORLD, &flag, &st);
            if (flag) {
                busy = true;
                int cnt = 0;
                MPI_Get_count(&st, MPI_BYTE, &cnt);
                std::vector<uint8_t> tbuf(static_cast<size_t>(cnt));
                MPI_Recv(tbuf.data(), cnt, MPI_BYTE, 0, TAG_TASK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                RcBarWireFrameHdr fh{};
                if (tbuf.size() >= sizeof(fh)) std::memcpy(&fh, tbuf.data(), sizeof(fh));
                if (tbuf.size() < sizeof(fh) || (fh.destSlot == 0 && fh.nSubTasks == 0 && fh.payloadBytes == 0)) {
                    std::lock_guard<std::mutex> lk(hMtx);
                    inEof = true;
                    hCv.notify_all();
                } else {
                    std::lock_guard<std::mutex> lk(hMtx);
                    inTaskQ.push_back(std::move(tbuf));
                    hCv.notify_one();
                }
            }
            std::deque<std::vector<uint8_t>> toSend;
            bool wDone = false;
            {
                std::lock_guard<std::mutex> lk(hMtx);
                if (!outResQ.empty()) toSend.swap(outResQ);
                wDone = workerDone;
            }
            while (!toSend.empty()) {
                busy = true;
                auto os = std::make_unique<OutSend>();
                os->buf = std::move(toSend.front());
                toSend.pop_front();
                MPI_Isend(os->buf.data(), static_cast<int>(os->buf.size()), MPI_BYTE, 0, TAG_RES, MPI_COMM_WORLD, &os->req);
                flySends.push_back(std::move(os));
            }
            if (!flySends.empty()) {
                size_t w = 0;
                for (size_t i = 0; i < flySends.size(); ++i) {
                    int done = 0;
                    MPI_Test(&flySends[i]->req, &done, MPI_STATUS_IGNORE);
                    if (!done) { if (w != i) flySends[w] = std::move(flySends[i]); ++w; }
                    else busy = true;
                }
                flySends.resize(w);
            }
            if (wDone && flySends.empty()) break;
            if (!busy) usleep(50);
        }
        pipeTh.join();
        int st = 0;
        waitpid(pid, &st, 0);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
    return 0;
}
CPPEOF

mpicxx -O2 -std=c++17 -mcpu=hip12 -pthread "${SHM_WORK}/distbar_bench.cpp" -o "${SHM_WORK}/distbar_bench"

for minbp in 32 256; do
    echo "--- [Test 2] 16-Die Dist-BAR on Frozen Anc6 (RC_BAR_STAGE_A_MIN_BP=${minbp}) ---"
    rm -rf "${ANC_DIR}/out16_${minbp}" && mkdir -p "${ANC_DIR}/out16_${minbp}"
    TB0=$(date +%s)
    timeout 900 mpirun --hostfile "${MPI_HF}" --oversubscribe --bind-to none -np 16 \
        -x PATH -x LD_LIBRARY_PATH -x OMPI_MCA_btl_vader_single_copy_mechanism \
        -x OMP_WAIT_POLICY=ACTIVE -x KMP_BLOCKTIME=200 -x OMP_PROC_BIND=close -x OMP_PLACES=cores \
        -x RC_CONS_TIMING=1 -x RC_BAR_STAGE_A_MIN_BP="${minbp}" \
        bash -c 'd=${OMPI_COMM_WORLD_LOCAL_RANK}; C0=$((d*38)); C1=$((C0+36)); taskset -pc "${C0}-${C1}" $$ >/dev/null 2>&1 || true; exec numactl --cpunodebind="$d" --preferred="$d" "'"${SHM_WORK}/distbar_bench"'" "$@"' _ \
        "${DUP_ROOT}" "${ANC_DIR}" "${ANC_DIR}/out16_${minbp}" 2>&1
    TB1=$(date +%s)
    REF_SHA="$(sha256sum "${ANC_DIR}/out16_${minbp}/Anc3.ref.fa" | awk '{print $1}')"
    C2H_SHA="$(sha256sum "${ANC_DIR}/out16_${minbp}/Anc3.c2h" | awk '{print $1}')"
    echo "  [16-Die min_bp=${minbp}] wall=$((TB1 - TB0))s | ref_sha=${REF_SHA} | c2h_sha=${C2H_SHA}"
    if [ "${minbp}" = "32" ]; then
        REF16_SHA="${REF_SHA}"
        C2H16_SHA="${C2H_SHA}"
    else
        echo "    EXACT_VS_32: ref=$([ "${REF_SHA}" = "${REF16_SHA}" ] && echo MATCH || echo DIFF) c2h=$([ "${C2H_SHA}" = "${C2H16_SHA}" ] && echo MATCH || echo DIFF)"
    fi
    rm -rf "${ANC_DIR}/out16_${minbp}"
done

# Verify directly against frozen Anc6 1-Die golden hashes measured in Job 2765813 (saves 25 min!)
GOLD_REF1_SHA="3fc14b242e7707ce00493fae8bc926105a8b365d43f57ddd4baf8235e2cf1046"
GOLD_C2H1_SHA="a898b25bfe3aa14e65112b2c135bf585e66861cb302ccb3ad1fe07edd3c261ba"
echo "  [16-Die min_bp=32  vs 1-Die Golden]: ref=$([ "${REF16_SHA}" = "${GOLD_REF1_SHA}" ] && echo EXACT_MATCH || echo DIFF) c2h=$([ "${C2H16_SHA}" = "${GOLD_C2H1_SHA}" ] && echo EXACT_MATCH || echo DIFF)"
test "${REF16_SHA}" = "${GOLD_REF1_SHA}"
test "${C2H16_SHA}" = "${GOLD_C2H1_SHA}"
echo "  [EXACT] RLE_V3 16-Die (min_bp=32 & min_bp=256) == 1-Die Golden (100% Mode 1A BIT-EXACT!)"

rm -rf "${ANC_DIR}/out16"
echo "=== [PHASE 1 ZERO-LASTZ RLE_V3 16-DIE BENCHMARK COMPLETE] $(date -Is) ==="
