#include "chal_cli.h"
#include "chal_phylop.h"
#include "../engine/rc_mpi_transport.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <span>
#include <string>
#include <thread>
#include <vector>
#ifdef __linux__
#include <sched.h>
#endif

using namespace chal;
using namespace rc_engine;
namespace fs = std::filesystem;

namespace {

static bool endsWithStr(const std::string &s, const std::string &suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

static std::string toLowerCopy(std::string s) {
    for (char &c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

static std::string sanitizeCladeFile(const std::string &name) {
    std::string out;
    out.reserve(name.size());
    for (unsigned char c : name) {
        if (std::isalnum(c) || c == '.' || c == '_' || c == '-') {
            out.push_back(static_cast<char>(c));
        } else {
            out.push_back('_');
        }
    }
    return out.empty() ? "subtree" : out;
}

} // namespace

int main(int argc, char **argv) {
    MpiTransport mpi(&argc, &argv);

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "-h") == 0 || std::strcmp(argv[i], "--help") == 0) {
            if (mpi.rank() == 0) {
                std::cerr
                    << "Usage: rabbit-cactus-phylop-mpi <halOrChalPath> <refGenome> <modPath> <outWiggle[.gz]> [options]\n"
                    << "Distributed MPI + OpenMP zero-HDF5 single-base PhyloP (CONACC & multi-clade --subtrees) on CHAL0001 / sharded CHAL.\n"
                    << "Options:\n"
                    << "  --refSequence <seq>      Restrict to one reference sequence\n"
                    << "  --refBed <bed>           Restrict to BED3..BED12 intervals on reference genome\n"
                    << "  --start <int>            0-based start offset [0]\n"
                    << "  --length <int>           Interval length (0 = to end) [0]\n"
                    << "  --step <int>             Step size in bp [1]\n"
                    << "  --prec <int>             Decimal precision in output wiggle [3]\n"
                    << "  --dupMask <soft|hard>    Paralog duplication masking mode [soft]\n"
                    << "  --dupType <ambiguous|all> Paralog duplication trigger [ambiguous]\n"
                    << "  --subtree <node>         Single-clade conservation/acceleration LRT\n"
                    << "  --subtrees <c1,c2,...>   Single-pass multi-clade discovery tracks into --outSubtreeDir\n"
                    << "  --outSubtreeDir <dir>    Directory for <clade>.wig[.gz] multi-clade outputs\n"
                    << "  --chunkSize <bp>         Parallel work window size [1000000]\n"
                    << "  --threads <int>          Threads per rank (or --maxCores across world)\n"
                    << "  --logFile <path>         Optional summary log file\n";
            }
            return 0;
        }
    }

    std::vector<std::string> posArgs;
    ChalPhyloPOptions opts;
    std::string dupMaskStr = "soft";
    std::string dupTypeStr = "ambiguous";
    std::string subtreesCsv;
    std::string logFilePath;
    int explicitThreads = 0;
    int maxCores = 0;

    try {
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto nextVal = [&]() -> std::string {
                if (i + 1 >= argc) {
                    throw chal_exception("Missing value for option " + arg);
                }
                return cleanHalOptString(argv[++i]);
            };

            if (arg == "--refSequence") opts.refSequenceName = nextVal();
            else if (arg == "--refBed") opts.refBedPath = nextVal();
            else if (arg == "--start") opts.start = std::stoll(nextVal());
            else if (arg == "--length") opts.length = static_cast<hal_size_t>(std::stoull(nextVal()));
            else if (arg == "--step") opts.step = static_cast<uint32_t>(std::stoul(nextVal()));
            else if (arg == "--prec") opts.prec = std::stoi(nextVal());
            else if (arg == "--dupMask") dupMaskStr = nextVal();
            else if (arg == "--dupType") dupTypeStr = nextVal();
            else if (arg == "--subtree") opts.subtreeName = nextVal();
            else if (arg == "--subtrees") subtreesCsv = nextVal();
            else if (arg == "--outSubtreeDir") opts.outSubtreeDir = nextVal();
            else if (arg == "--chunkSize") opts.chunkSize = std::max<int64_t>(1000, std::stoll(nextVal()));
            else if (arg == "--threads" || arg == "-t") explicitThreads = std::stoi(nextVal());
            else if (arg == "--maxCores") maxCores = std::stoi(nextVal());
            else if (arg == "--logFile") logFilePath = nextVal();
            else if (arg == "--hdf5InMemory" || arg == "--inMemory") {
                // ignored for CLI compatibility
            } else if (!arg.empty() && arg[0] != '-') {
                posArgs.push_back(cleanHalOptString(arg));
            } else {
                throw chal_exception("Unrecognized option: " + arg);
            }
        }

        if (posArgs.size() != 4) {
            if (mpi.rank() == 0) {
                std::cerr << "Error: expected 4 positional arguments: <halPath> <refGenome> <modPath> <outWiggle>\n";
            }
            return 1;
        }

        opts.halPath = posArgs[0];
        opts.refGenomeName = posArgs[1];
        opts.modPath = posArgs[2];
        opts.outWigglePath = posArgs[3];

        if (opts.step < 1) throw chal_exception("--step must be >= 1");
        if (opts.prec < 0 || opts.prec > 15) throw chal_exception("--prec must be between 0 and 15");

        const std::string dm = toLowerCopy(dupMaskStr);
        if (dm == "soft") opts.dupMask = PhyloPDupMask::SOFT;
        else if (dm == "hard") opts.dupMask = PhyloPDupMask::HARD;
        else throw chal_exception("--dupMask must be \"soft\" or \"hard\"");

        const std::string dt = toLowerCopy(dupTypeStr);
        if (dt == "ambiguous") opts.dupType = PhyloPDupType::AMBIGUOUS;
        else if (dt == "all") opts.dupType = PhyloPDupType::ALL;
        else throw chal_exception("--dupType must be \"ambiguous\" or \"all\"");

        if (!subtreesCsv.empty()) {
            for (const std::string &tok : splitChar(subtreesCsv, ',')) {
                if (!tok.empty()) opts.extraSubtrees.push_back(tok);
            }
        }
        if (!opts.extraSubtrees.empty() && opts.outSubtreeDir.empty()) {
            throw chal_exception("--outSubtreeDir is required when --subtrees is specified");
        }

        int affinCores = 0;
#ifdef __linux__
        {
            cpu_set_t cs;
            CPU_ZERO(&cs);
            if (::sched_getaffinity(0, sizeof(cs), &cs) == 0) {
                affinCores = CPU_COUNT(&cs);
            }
        }
#endif
        int threadsPerRank = 1;
        if (explicitThreads > 0) {
            threadsPerRank = explicitThreads;
        } else if (maxCores > 0) {
            threadsPerRank = std::max(1, maxCores / std::max(1, mpi.world_size()));
        } else {
            threadsPerRank = std::max(
                1, static_cast<int>(std::thread::hardware_concurrency()) / std::max(1, mpi.node_local_size()));
        }
        if (affinCores > 0 && explicitThreads <= 0 && threadsPerRank > affinCores) {
            threadsPerRank = affinCores;
        }
        opts.numThreads = threadsPerRank;

        // Phase 2.1 B10K scalable open: Rank 0 reads `manifest.toc.zst` ONCE and MPI_Bcasts compressed bytes!
        int hasManifestToc = 0;
        std::string tocPath, tocBaseDir;
        std::vector<uint8_t> tocBytes;
        if (mpi.rank() == 0) {
            if (ChalAlignment::resolveManifestTocPath(opts.halPath, tocPath, tocBaseDir)) {
                std::ifstream ifs(tocPath, std::ios::binary | std::ios::ate);
                if (ifs) {
                    const std::streamsize sz = ifs.tellg();
                    if (sz > 0) {
                        tocBytes.resize(static_cast<size_t>(sz));
                        ifs.seekg(0, std::ios::beg);
                        if (ifs.read(reinterpret_cast<char *>(tocBytes.data()), sz)) {
                            hasManifestToc = 1;
                        }
                    }
                }
            }
        }
        MPI_Bcast(&hasManifestToc, 1, MPI_INT, 0, MPI_COMM_WORLD);

        ChalAlignment aln;
        if (hasManifestToc) {
            mpi.bcast_string(0, tocBaseDir);
            mpi.bcast_bytes(0, tocBytes);
            aln = ChalAlignment::openFromManifestTocBytes(
                tocBaseDir, tocBytes.data(), tocBytes.size(), /*loadAll=*/false, threadsPerRank);
            std::vector<uint8_t>().swap(tocBytes);
        } else {
            aln = ChalAlignment::open(opts.halPath, /*loadAll=*/false, threadsPerRank);
        }

        ChalPhyloPBatchEngine engine(aln, opts, threadsPerRank);
        std::vector<PhyloPWorkSpan> spans = engine.buildWorkSpans();

        const size_t nSpans = spans.size();
        const int W = mpi.world_size();
        const int R = mpi.rank();

        // Contiguous base-balanced work-span partition across MPI ranks -> ZERO cross-rank shuffle!
        std::vector<int64_t> prefixSites(nSpans + 1, 0);
        for (size_t i = 0; i < nSpans; ++i) {
            const int64_t nSites = static_cast<int64_t>((spans[i].length + spans[i].step - 1) / spans[i].step);
            prefixSites[i + 1] = prefixSites[i] + std::max<int64_t>(1, nSites);
        }
        const int64_t totalSites = prefixSites[nSpans];

        auto rankSplitIdx = [&](int r) -> size_t {
            if (r <= 0) return 0;
            if (r >= W) return nSpans;
            const int64_t target = (totalSites * r) / W;
            auto it = std::lower_bound(prefixSites.begin(), prefixSites.end(), target);
            return static_cast<size_t>(std::distance(prefixSites.begin(), it));
        };
        const size_t sBegin = rankSplitIdx(R);
        const size_t sEnd = rankSplitIdx(R + 1);
        const size_t myCount = (sEnd > sBegin) ? (sEnd - sBegin) : 0;

        const bool isGzip = endsWithStr(opts.outWigglePath, ".gz");
        const size_t nExtra = engine.numExtraSubtrees();

        if (nExtra > 0 && R == 0) {
            fs::create_directories(opts.outSubtreeDir);
        }
        if (nExtra > 0) {
            mpi.barrier();
        }

        std::vector<std::vector<uint8_t>> primaryParts(myCount);
        std::vector<std::vector<std::vector<uint8_t>>> extraParts(
            nExtra, std::vector<std::vector<uint8_t>>(myCount));

        if (myCount > 0) {
            if (engine.isCladeBatchedMode()) {
                std::vector<std::vector<char>> rawPrimary(myCount);
                std::vector<std::vector<uint8_t>> gzPrimary(isGzip ? myCount : 0);
                std::vector<std::vector<std::vector<char>>> rawExtra(
                    nExtra, std::vector<std::vector<char>>(myCount));
                std::vector<std::vector<std::vector<uint8_t>>> gzExtra(
                    nExtra, std::vector<std::vector<uint8_t>>(isGzip ? myCount : 0));
                engine.evaluateSpansWaveCladeBatched(
                    &spans[sBegin],
                    myCount,
                    threadsPerRank,
                    isGzip,
                    rawPrimary,
                    gzPrimary,
                    nExtra > 0 ? &rawExtra : nullptr,
                    (nExtra > 0 && isGzip) ? &gzExtra : nullptr);
                for (size_t loc = 0; loc < myCount; ++loc) {
                    if (isGzip) {
                        primaryParts[loc] = std::move(gzPrimary[loc]);
                        for (size_t k = 0; k < nExtra; ++k) {
                            extraParts[k][loc] = std::move(gzExtra[k][loc]);
                        }
                    } else {
                        primaryParts[loc].assign(
                            reinterpret_cast<const uint8_t *>(rawPrimary[loc].data()),
                            reinterpret_cast<const uint8_t *>(rawPrimary[loc].data() + rawPrimary[loc].size()));
                        std::vector<char>().swap(rawPrimary[loc]);
                        for (size_t k = 0; k < nExtra; ++k) {
                            extraParts[k][loc].assign(
                                reinterpret_cast<const uint8_t *>(rawExtra[k][loc].data()),
                                reinterpret_cast<const uint8_t *>(rawExtra[k][loc].data() + rawExtra[k][loc].size()));
                            std::vector<char>().swap(rawExtra[k][loc]);
                        }
                    }
                }
            } else {
            const size_t waveSize = engine.isStreamingMode()
                                        ? std::max<size_t>(1, static_cast<size_t>(threadsPerRank) * 2)
                                        : myCount;
            bool workerErr = false;
            std::string workerErrMsg;

            for (size_t wBase = 0; wBase < myCount; wBase += waveSize) {
                const size_t wEnd = std::min(myCount, wBase + waveSize);
#pragma omp parallel num_threads(threadsPerRank) if (threadsPerRank > 1)
                {
                    std::vector<char> rawPrimary;
                    std::vector<std::vector<char>> rawExtras(nExtra);

#pragma omp for schedule(dynamic, 1)
                    for (size_t loc = wBase; loc < wEnd; ++loc) {
                        if (workerErr) continue;
                        try {
                            const PhyloPWorkSpan &sp = spans[sBegin + loc];
                            engine.evaluateSpanToWiggle(sp, rawPrimary, nExtra > 0 ? &rawExtras : nullptr);
                            if (isGzip) {
                                ChalPhyloPBatchEngine::compressGzipMember(
                                    rawPrimary.data(), rawPrimary.size(), primaryParts[loc]);
                                for (size_t k = 0; k < nExtra; ++k) {
                                    ChalPhyloPBatchEngine::compressGzipMember(
                                        rawExtras[k].data(), rawExtras[k].size(), extraParts[k][loc]);
                                }
                            } else {
                                primaryParts[loc].assign(
                                    reinterpret_cast<const uint8_t *>(rawPrimary.data()),
                                    reinterpret_cast<const uint8_t *>(rawPrimary.data() + rawPrimary.size()));
                                for (size_t k = 0; k < nExtra; ++k) {
                                    extraParts[k][loc].assign(
                                        reinterpret_cast<const uint8_t *>(rawExtras[k].data()),
                                        reinterpret_cast<const uint8_t *>(rawExtras[k].data() + rawExtras[k].size()));
                                }
                            }
                        } catch (const std::exception &e) {
#pragma omp critical
                            {
                                if (!workerErr) {
                                    workerErr = true;
                                    workerErrMsg = e.what();
                                }
                            }
                        }
                    }
                }
                if (engine.isStreamingMode()) {
                    engine.evictStreamingCachesIfNeeded();
                }
                if (workerErr) {
                    throw chal_exception(workerErrMsg);
                }
            }
            }
        }

        std::vector<uint8_t> eofBlk;
        if (isGzip) {
            ChalPhyloPBatchEngine::appendBgzfEofBlock(eofBlk);
        }

        auto flattenAndWrite = [&](std::vector<std::vector<uint8_t>> &parts, const std::string &dstPath) {
            size_t totalBytes = 0;
            for (const auto &v : parts) totalBytes += v.size();
            std::vector<uint8_t> flat;
            flat.reserve(totalBytes);
            for (auto &v : parts) {
                flat.insert(flat.end(), v.begin(), v.end());
                std::vector<uint8_t>().swap(v);
            }
            mpi.write_ordered_at_all(
                dstPath,
                std::span<const uint8_t>(flat.data(), flat.size()),
                std::span<const uint8_t>{},
                std::span<const uint8_t>(eofBlk.data(), eofBlk.size()));
        };

        if (!opts.outWigglePath.empty()) {
            flattenAndWrite(primaryParts, opts.outWigglePath);
        }
        const std::string subExt = isGzip ? ".wig.gz" : ".wig";
        for (size_t k = 0; k < nExtra; ++k) {
            fs::path subP = fs::path(opts.outSubtreeDir) / (sanitizeCladeFile(engine.extraSubtreeName(k)) + subExt);
            flattenAndWrite(extraParts[k], subP.string());
        }

        if (R == 0 && !logFilePath.empty()) {
            std::ofstream lf(logFilePath, std::ios::out | std::ios::app);
            lf << "[rabbit-cactus-phylop-mpi] Evaluated " << totalSites << " sites (" << nSpans
               << " spans, " << (1 + nExtra) << " tracks) across " << W << " MPI ranks x " << threadsPerRank
               << " threads -> " << opts.outWigglePath
               << " (manifestTocBcast=" << hasManifestToc
               << ", r0_shardFdOpens=" << aln.shardFdTotalOpens()
               << ", r0_shardFdPeak=" << aln.shardFdPeakOpen() << ")\n";
        }

        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[Rank " << mpi.rank() << "] rabbit-cactus-phylop-mpi error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
}
