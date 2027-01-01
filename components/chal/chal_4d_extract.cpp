#include "chal_4d_extract.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <mutex>
#include <omp.h>
#include <sstream>
#include <unordered_map>
#include <utility>
#include <vector>

namespace chal {

namespace {

inline char toUpperAscii(char c) {
    return (c >= 'a' && c <= 'z') ? static_cast<char>(c - ('a' - 'A')) : c;
}

inline char revCompUpper(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 'T';
        case 'C':
        case 'c':
            return 'G';
        case 'G':
        case 'g':
            return 'C';
        case 'T':
        case 't':
            return 'A';
        default:
            return toUpperAscii(c);
    }
}

// Exact match to hal::isFourfoldDegenerate(c1, c2):
// Standard nuclear genetic code 4D codon prefixes: AC, CC, GC, TC, CT, GT, CG, GG
inline bool isFourfoldDegeneratePrefix(char c0, char c1) {
    const char u0 = toUpperAscii(c0);
    const char u1 = toUpperAscii(c1);
    if (u1 == 'C') {
        return u0 == 'A' || u0 == 'C' || u0 == 'G' || u0 == 'T';
    }
    if (u1 == 'T' || u1 == 'G') {
        return u0 == 'C' || u0 == 'G';
    }
    return false;
}

struct BedBlock {
    hal_index_t start = 0; // relative to chromStart
    hal_index_t length = 0;
    bool operator<(const BedBlock &o) const {
        return start < o.start;
    }
};

struct Bed12Record {
    std::string chrName;
    hal_index_t start = 0;
    hal_index_t end = 0;
    std::string name;
    std::string scoreStr;
    char strand = '+';
    hal_index_t thickStart = 0;
    hal_index_t thickEnd = 0;
    int itemR = 0;
    int itemG = 0;
    int itemB = 0;
    std::vector<BedBlock> blocks;
    std::vector<std::string> extraCols;
    size_t lineNumber = 0;
};

static std::vector<int64_t> parseCsvInts(const std::string &s, const char *fieldName, size_t lineNum) {
    std::vector<int64_t> out;
    size_t pos = 0;
    const size_t n = s.size();
    while (pos < n) {
        size_t comma = s.find(',', pos);
        size_t end = (comma == std::string::npos) ? n : comma;
        if (end > pos) {
            std::string tok = s.substr(pos, end - pos);
            char *ep = nullptr;
            long long v = std::strtoll(tok.c_str(), &ep, 10);
            if (ep == tok.c_str() || *ep != '\0') {
                throw chal_exception(std::string("Error parsing BED ") + fieldName + " in line " +
                                     std::to_string(lineNum));
            }
            out.push_back(static_cast<int64_t>(v));
        }
        if (comma == std::string::npos) {
            break;
        }
        pos = comma + 1;
    }
    return out;
}

static bool parseBed12Stream(std::istream &is, std::vector<Bed12Record> &outRecords) {
    std::string line;
    size_t lineNum = 0;
    while (std::getline(is, line)) {
        ++lineNum;
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) {
            line.pop_back();
        }
        size_t firstNonWs = 0;
        while (firstNonWs < line.size() && std::isspace(static_cast<unsigned char>(line[firstNonWs]))) {
            ++firstNonWs;
        }
        if (firstNonWs == line.size() || line[firstNonWs] == '#') {
            continue;
        }
        if (line.compare(firstNonWs, 5, "track") == 0 &&
            (firstNonWs + 5 == line.size() || std::isspace(static_cast<unsigned char>(line[firstNonWs + 5])))) {
            continue;
        }
        if (line.compare(firstNonWs, 7, "browser") == 0 &&
            (firstNonWs + 7 == line.size() || std::isspace(static_cast<unsigned char>(line[firstNonWs + 7])))) {
            continue;
        }

        std::vector<std::string> cols;
        cols.reserve(14);
        std::istringstream iss(line);
        std::string tok;
        while (iss >> tok) {
            cols.push_back(std::move(tok));
        }
        if (cols.empty()) {
            continue;
        }
        if (cols.size() < 12) {
            throw chal_exception(
                "Only compatible with BED12 input. 4d sites are sensitive to frame. Even if your genes are all "
                "single-exon, please convert them to BED12 first. in input bed line " +
                std::to_string(lineNum));
        }

        Bed12Record rec;
        rec.lineNumber = lineNum;
        rec.chrName = cols[0];
        rec.start = static_cast<hal_index_t>(std::stoll(cols[1]));
        rec.end = static_cast<hal_index_t>(std::stoll(cols[2]));
        rec.name = cols[3];
        rec.scoreStr = cols[4];
        rec.strand = cols[5].empty() ? '+' : cols[5][0];
        if (rec.strand != '+' && rec.strand != '-' && rec.strand != '.') {
            throw chal_exception("BED strand must be +, - or . in line " + std::to_string(lineNum));
        }
        rec.thickStart = static_cast<hal_index_t>(std::stoll(cols[6]));
        rec.thickEnd = static_cast<hal_index_t>(std::stoll(cols[7]));

        std::vector<int64_t> rgb = parseCsvInts(cols[8], "itemRgb", lineNum);
        if (rgb.size() == 3) {
            rec.itemR = static_cast<int>(rgb[0]);
            rec.itemG = static_cast<int>(rgb[1]);
            rec.itemB = static_cast<int>(rgb[2]);
        } else if (rgb.size() == 1) {
            rec.itemR = 0;
            rec.itemG = 0;
            rec.itemB = 0;
        } else {
            throw chal_exception("Error parsing BED itemRgb in line " + std::to_string(lineNum));
        }

        int64_t blockCount = std::stoll(cols[9]);
        std::vector<int64_t> bSizes = parseCsvInts(cols[10], "blockSizes", lineNum);
        std::vector<int64_t> bStarts = parseCsvInts(cols[11], "blockStarts", lineNum);
        if (blockCount < 0 || static_cast<size_t>(blockCount) != bSizes.size() ||
            static_cast<size_t>(blockCount) != bStarts.size()) {
            throw chal_exception("Error parsing BED blockSizes/blockStarts count mismatch in line " +
                                 std::to_string(lineNum));
        }
        rec.blocks.resize(static_cast<size_t>(blockCount));
        for (size_t i = 0; i < static_cast<size_t>(blockCount); ++i) {
            rec.blocks[i].start = static_cast<hal_index_t>(bStarts[i]);
            rec.blocks[i].length = static_cast<hal_index_t>(bSizes[i]);
            if (rec.blocks[i].length == 0 || rec.start + rec.blocks[i].start + rec.blocks[i].length > rec.end) {
                throw chal_exception("Error BED block out of range in line " + std::to_string(lineNum));
            }
        }
        for (size_t c = 12; c < cols.size(); ++c) {
            rec.extraCols.push_back(std::move(cols[c]));
        }
        outRecords.push_back(std::move(rec));
    }
    return true;
}

static void formatBed12Line(const Bed12Record &rec, const std::vector<hal_index_t> &blockStarts, std::string &out) {
    if (blockStarts.empty()) {
        return;
    }
    std::ostringstream oss;
    oss << rec.chrName << '\t' << rec.start << '\t' << rec.end << '\t' << rec.name << '\t' << rec.scoreStr << '\t'
        << rec.strand << '\t' << rec.thickStart << '\t' << rec.thickEnd << '\t' << rec.itemR << ',' << rec.itemG << ','
        << rec.itemB << '\t' << blockStarts.size() << '\t';
    for (size_t i = 0; i < blockStarts.size(); ++i) {
        if (i > 0) {
            oss << ',';
        }
        oss << '1';
    }
    oss << '\t';
    for (size_t i = 0; i < blockStarts.size(); ++i) {
        if (i > 0) {
            oss << ',';
        }
        oss << blockStarts[i];
    }
    for (const std::string &ex : rec.extraCols) {
        oss << '\t' << ex;
    }
    oss << '\n';
    out = oss.str();
}

// Thread-safe lazy shard cache + Interval-Run leaf column projector for --conserved and --outSS
struct ColHit4d {
    int32_t genomeIdx = -1;
    hal_index_t seqIdx = 0;
    hal_index_t seqRelPos = 0; // 0-based forward coordinate in target sequence
    uint8_t rev = 0;           // 1 if reversed relative to refGenome '+' strand
};

struct LazyLeafProjector {
    ChalAlignment &aln;
    int32_t refGenomeIdx = -1;
    std::vector<uint8_t> scopeMask;
    std::vector<uint8_t> emitLeafMask;
    std::vector<int32_t> ssSpeciesOrder;         // genomeIdx list for --outSS
    std::vector<int32_t> genomeToSSSlot;         // genomeIdx -> [0..S-1] or -1

    bool streamingShards = false;
    uint64_t dnaCacheBudgetBytes = 16ULL << 30;
    uint64_t segCacheBudgetBytes = 48ULL << 30;
    mutable std::atomic<uint64_t> loadedDnaBytes{0};
    mutable std::atomic<uint64_t> loadedSegBytes{0};
    mutable std::atomic<uint64_t> accessTick{1};
    mutable std::unique_ptr<std::atomic<uint8_t>[]> segState;
    mutable std::unique_ptr<std::atomic<uint8_t>[]> dnaState;
    mutable std::unique_ptr<std::atomic<uint64_t>[]> segLastTick;
    mutable std::unique_ptr<std::atomic<uint64_t>[]> dnaLastTick;
    mutable std::mutex segLocks[64];
    mutable std::mutex dnaLocks[64];

    std::vector<uint8_t> spineMask;
    std::vector<CladeBatch> cladeBatches;
    bool cladeBatchedMode = false;

    explicit LazyLeafProjector(ChalAlignment &a) : aln(a) {}

    static uint64_t detectProcessCacheBudgetBytes() {
        return detectEffectiveCacheBudgetBytes();
    }

    void init(int32_t refIdx,
              bool needTreeTraversal,
              bool needConserved,
              const std::string &targetGenomesCsv,
              bool noAncestors,
              int numThreads) {
        refGenomeIdx = refIdx;
        const size_t nGen = aln.genomes.size();
        segState = std::make_unique<std::atomic<uint8_t>[]>(nGen);
        dnaState = std::make_unique<std::atomic<uint8_t>[]>(nGen);
        segLastTick = std::make_unique<std::atomic<uint64_t>[]>(nGen);
        dnaLastTick = std::make_unique<std::atomic<uint64_t>[]>(nGen);
        for (size_t i = 0; i < nGen; ++i) {
            segState[i].store(0, std::memory_order_relaxed);
            dnaState[i].store(0, std::memory_order_relaxed);
            segLastTick[i].store(0, std::memory_order_relaxed);
            dnaLastTick[i].store(0, std::memory_order_relaxed);
        }

        if (!needTreeTraversal) {
            // Fast non-conserved mode: load ONLY reference genome DNA!
            ensureGenomeDna(refGenomeIdx, numThreads);
            return;
        }

        emitLeafMask.assign(nGen, 0);
        for (size_t i = 0; i < nGen; ++i) {
            if (aln.genomes[i].childGenomeIdxs.empty()) {
                emitLeafMask[i] = 1;
            }
        }

        genomeToSSSlot.assign(nGen, -1);
        if (!targetGenomesCsv.empty()) {
            std::vector<int32_t> spanInputs;
            spanInputs.push_back(refGenomeIdx);
            for (const std::string &tn : splitChar(targetGenomesCsv, ',')) {
                if (tn.empty()) continue;
                int32_t tIdx = aln.getGenomeIdx(tn);
                if (tIdx < 0) {
                    throw chal_exception("Target genome " + tn + " not found in alignment");
                }
                if (genomeToSSSlot[static_cast<size_t>(tIdx)] < 0) {
                    genomeToSSSlot[static_cast<size_t>(tIdx)] = static_cast<int32_t>(ssSpeciesOrder.size());
                    ssSpeciesOrder.push_back(tIdx);
                    spanInputs.push_back(tIdx);
                }
            }
            if (genomeToSSSlot[static_cast<size_t>(refGenomeIdx)] < 0) {
                genomeToSSSlot[static_cast<size_t>(refGenomeIdx)] = static_cast<int32_t>(ssSpeciesOrder.size());
                ssSpeciesOrder.push_back(refGenomeIdx);
            }
            if (needConserved) {
                scopeMask.assign(nGen, 1);
            } else {
                scopeMask = aln.getSpanningTreeMask(spanInputs);
            }
        } else {
            scopeMask.assign(nGen, 1);
            // Preorder traversal matching halStats --genomes
            std::vector<int32_t> preorder;
            collectPreorder(aln.rootGenomeIdx, preorder);
            for (int32_t gIdx : preorder) {
                bool isLeaf = aln.genomes[static_cast<size_t>(gIdx)].childGenomeIdxs.empty();
                if (!noAncestors || isLeaf) {
                    genomeToSSSlot[static_cast<size_t>(gIdx)] = static_cast<int32_t>(ssSpeciesOrder.size());
                    ssSpeciesOrder.push_back(gIdx);
                }
            }
        }

        std::vector<uint8_t> targetMask(nGen, 0);
        std::vector<uint8_t> needDnaMask(nGen, 0);
        uint64_t estDna = 0;
        uint64_t estSeg = 0;
        for (size_t i = 0; i < nGen; ++i) {
            if ((needConserved && emitLeafMask[i]) || genomeToSSSlot[i] >= 0) {
                targetMask[i] = 1;
                needDnaMask[i] = 1;
                estDna += (aln.genomes[i].totalSequenceLength + 1ULL) / 2ULL;
            }
            if (scopeMask[i]) {
                estSeg += aln.genomes[i].topBlob.rawSize + aln.genomes[i].botBlob.rawSize;
            }
        }
        needDnaMask[static_cast<size_t>(refGenomeIdx)] = 1;

        const uint64_t totalBudget = detectProcessCacheBudgetBytes();
        dnaCacheBudgetBytes = totalBudget / 4ULL;
        segCacheBudgetBytes = totalBudget - dnaCacheBudgetBytes;

        const char *forceBatchEnv = std::getenv("RC_CHAL_CLADE_BATCH_MAX_TARGETS");
        const bool forceBatch = (forceBatchEnv != nullptr && std::atol(forceBatchEnv) > 0);
        const char *forceStreamEnv = std::getenv("RC_CHAL_STREAM_SHARDS");
        const bool forceStream = (forceStreamEnv != nullptr && forceStreamEnv[0] == '1');
        streamingShards = forceStream || forceBatch ||
                          (aln.isSharded && (estDna > dnaCacheBudgetBytes || estSeg > segCacheBudgetBytes)) ||
                          (estDna + estSeg > totalBudget);

        std::vector<int32_t> spineSeeds = {refGenomeIdx};
        if (aln.rootGenomeIdx >= 0 && aln.rootGenomeIdx != refGenomeIdx) {
            spineSeeds.push_back(aln.rootGenomeIdx);
        }
        spineMask = aln.getSpanningTreeMask(spineSeeds);

        if (forceBatch || (estDna + estSeg > totalBudget)) {
            cladeBatches = buildCladeBatches(aln, refGenomeIdx, scopeMask, targetMask, needDnaMask, totalBudget);
            if (cladeBatches.size() > 1) {
                cladeBatchedMode = true;
            }
        }

        ensureGenomeDna(refGenomeIdx, numThreads);
        ensureGenomeSegs(refGenomeIdx, numThreads);

        if (cladeBatchedMode) {
            // Pin ref-to-root spine segments once; clade batches load/evict cleanly under totalBudget!
            for (size_t i = 0; i < nGen; ++i) {
                if (spineMask[i]) {
                    ensureGenomeSegs(static_cast<int32_t>(i), numThreads);
                }
            }
            std::cerr << "[rabbit-hal4dExtract] Bounded-RAM clade-batched mode: " << cladeBatches.size()
                      << " clade batches (full est " << ((estSeg + estDna) >> 30) << " GiB > budget "
                      << (totalBudget >> 30) << " GiB)\n";
        } else if (!streamingShards) {
            // Each loadGenomeTop/Bot/Dna call already parallelizes 4 MiB ZSTD blocks & updateGenomeParseInfo across all `numThreads`!
            for (size_t i = 0; i < nGen; ++i) {
                if (scopeMask[i]) {
                    ensureGenomeSegs(static_cast<int32_t>(i), numThreads);
                }
                if (needDnaMask[i]) {
                    ensureGenomeDna(static_cast<int32_t>(i), numThreads);
                }
            }
        }
    }

    void preloadCladeBatch(const CladeBatch &batch, int numThreads) {
        const size_t nGen = aln.genomes.size();
        for (size_t i = 0; i < nGen; ++i) {
            if (batch.scopeMask[i]) {
                ensureGenomeSegs(static_cast<int32_t>(i), numThreads);
            }
            if (batch.targetMask[i]) {
                ensureGenomeDna(static_cast<int32_t>(i), numThreads);
            }
        }
    }

    void evictNonSpineGenomes() {
        const size_t nGen = aln.genomes.size();
        bool evictedAny = false;
        for (size_t i = 0; i < nGen; ++i) {
            const bool dropDna = (static_cast<int32_t>(i) != refGenomeIdx) &&
                                 (dnaState[i].load(std::memory_order_relaxed) == 2);
            const bool dropSeg = (!spineMask[i]) &&
                                 (segState[i].load(std::memory_order_relaxed) == 2);
            if (dropDna || dropSeg) {
                ChalGenome &g = aln.genomes[i];
                const uint64_t dsz = dropDna ? g.dnaPacked.size() : 0ULL;
                const uint64_t ssz = dropSeg ? (g.topBlob.rawSize + g.botBlob.rawSize) : 0ULL;
                evictGenomeData(g, dropSeg, dropDna);
                if (dropDna) {
                    dnaState[i].store(0, std::memory_order_relaxed);
                    uint64_t cur = loadedDnaBytes.load(std::memory_order_relaxed);
                    loadedDnaBytes.store((cur >= dsz) ? (cur - dsz) : 0ULL, std::memory_order_relaxed);
                }
                if (dropSeg) {
                    segState[i].store(0, std::memory_order_relaxed);
                    uint64_t cur = loadedSegBytes.load(std::memory_order_relaxed);
                    loadedSegBytes.store((cur >= ssz) ? (cur - ssz) : 0ULL, std::memory_order_relaxed);
                }
                evictedAny = true;
            }
        }
#if defined(__GLIBC__)
        if (evictedAny) {
            (void)::malloc_trim(0);
        }
#else
        (void)evictedAny;
#endif
    }

    void collectPreorder(int32_t u, std::vector<int32_t> &out) const {
        if (u < 0) return;
        out.push_back(u);
        for (int32_t c : aln.genomes[static_cast<size_t>(u)].childGenomeIdxs) {
            collectPreorder(c, out);
        }
    }

    inline void ensureGenomeSegs(int32_t gIdx, int numThreads = 1) const {
        const size_t idx = static_cast<size_t>(gIdx);
        if (__builtin_expect(segState[idx].load(std::memory_order_acquire) == 2, 1)) {
            if (streamingShards) {
                segLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            }
            return;
        }
        std::lock_guard<std::mutex> lk(segLocks[idx & 63u]);
        if (segState[idx].load(std::memory_order_relaxed) != 2) {
            aln.loadGenomeTop(gIdx, numThreads);
            aln.loadGenomeBot(gIdx, numThreads);
            const ChalGenome &g = aln.genomes[idx];
            loadedSegBytes.fetch_add(g.topBlob.rawSize + g.botBlob.rawSize, std::memory_order_relaxed);
            segLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            segState[idx].store(2, std::memory_order_release);
        }
    }

    inline void ensureGenomeDna(int32_t gIdx, int numThreads = 1) const {
        const size_t idx = static_cast<size_t>(gIdx);
        if (__builtin_expect(dnaState[idx].load(std::memory_order_acquire) == 2, 1)) {
            if (streamingShards) {
                dnaLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            }
            return;
        }
        std::lock_guard<std::mutex> lk(dnaLocks[idx & 63u]);
        if (dnaState[idx].load(std::memory_order_relaxed) != 2) {
            aln.loadGenomeDna(gIdx, numThreads);
            const ChalGenome &g = aln.genomes[idx];
            loadedDnaBytes.fetch_add(g.dnaPacked.size(), std::memory_order_relaxed);
            dnaLastTick[idx].store(accessTick.fetch_add(1, std::memory_order_relaxed), std::memory_order_relaxed);
            dnaState[idx].store(2, std::memory_order_release);
        }
    }

    inline char getBaseAt(int32_t gIdx, hal_index_t genomePos) const {
        ensureGenomeDna(gIdx);
        const ChalGenome &g = aln.genomes[static_cast<size_t>(gIdx)];
        return dnaUnpackBase(g.dnaPacked.data(), genomePos);
    }

    // Called ONLY at synchronized wave boundaries when no worker threads are reading `aln`
    void evictStreamingCachesIfNeeded() {
        if (!streamingShards) {
            return;
        }
        const size_t nGen = aln.genomes.size();
        bool evictedAny = false;

        if (loadedDnaBytes.load(std::memory_order_relaxed) > dnaCacheBudgetBytes) {
            const uint64_t target = (dnaCacheBudgetBytes * 3ULL) / 4ULL;
            std::vector<std::pair<uint64_t, size_t>> loaded;
            for (size_t i = 0; i < nGen; ++i) {
                if (static_cast<int32_t>(i) == refGenomeIdx) continue;
                if (dnaState[i].load(std::memory_order_relaxed) == 2) {
                    loaded.emplace_back(dnaLastTick[i].load(std::memory_order_relaxed), i);
                }
            }
            std::sort(loaded.begin(), loaded.end());
            uint64_t cur = loadedDnaBytes.load(std::memory_order_relaxed);
            for (const auto &pr : loaded) {
                if (cur <= target && cur <= dnaCacheBudgetBytes) break;
                ChalGenome &g = aln.genomes[pr.second];
                const uint64_t sz = g.dnaPacked.size();
                std::vector<uint8_t>().swap(g.dnaPacked);
                std::vector<char>().swap(g.dnaAscii);
                g.dnaLoaded = false;
                dnaState[pr.second].store(0, std::memory_order_relaxed);
                cur = (cur >= sz) ? (cur - sz) : 0ULL;
                evictedAny = true;
            }
            loadedDnaBytes.store(cur, std::memory_order_relaxed);
        }

        if (loadedSegBytes.load(std::memory_order_relaxed) > segCacheBudgetBytes) {
            const uint64_t target = (segCacheBudgetBytes * 3ULL) / 4ULL;
            std::vector<std::pair<uint64_t, size_t>> loaded;
            for (size_t i = 0; i < nGen; ++i) {
                if (static_cast<int32_t>(i) == refGenomeIdx) continue;
                if (segState[i].load(std::memory_order_relaxed) == 2) {
                    loaded.emplace_back(segLastTick[i].load(std::memory_order_relaxed), i);
                }
            }
            std::sort(loaded.begin(), loaded.end());
            uint64_t cur = loadedSegBytes.load(std::memory_order_relaxed);
            for (const auto &pr : loaded) {
                if (cur <= target && cur <= segCacheBudgetBytes) break;
                ChalGenome &g = aln.genomes[pr.second];
                const uint64_t sz = g.topBlob.rawSize + g.botBlob.rawSize;
                std::vector<hal_index_t>().swap(g.topStart);
                std::vector<hal_index_t>().swap(g.topBottomParse);
                std::vector<hal_index_t>().swap(g.topNextParalogy);
                std::vector<hal_index_t>().swap(g.topParent);
                std::vector<uint8_t>().swap(g.topParentRev);
                std::vector<hal_index_t>().swap(g.botStart);
                std::vector<hal_index_t>().swap(g.botTopParse);
                std::vector<hal_index_t>().swap(g.botChildIdx);
                std::vector<uint8_t>().swap(g.botChildRev);
                g.topLoaded = false;
                g.botLoaded = false;
                g.needsParseCrossLink = (g.numTopSegs > 0 && g.numBotSegs > 0);
                segState[pr.second].store(0, std::memory_order_relaxed);
                cur = (cur >= sz) ? (cur - sz) : 0ULL;
                evictedAny = true;
            }
            loadedSegBytes.store(cur, std::memory_order_relaxed);
        }

#if defined(__GLIBC__)
        if (evictedAny) {
            (void)::malloc_trim(0);
        }
#else
        (void)evictedAny;
#endif
    }
};

class RunWalker4d {
  public:
    const LazyLeafProjector &proj;
    const std::vector<uint8_t> &activeScopeMask;
    bool noDupes = false;
    bool includeSSNodes = false;
    std::vector<ColHit4d> hits;

    explicit RunWalker4d(const LazyLeafProjector &p,
                         bool nd,
                         bool incSS,
                         const std::vector<uint8_t> *scopeOverride = nullptr)
        : proj(p),
          activeScopeMask(scopeOverride != nullptr ? *scopeOverride : p.scopeMask),
          noDupes(nd),
          includeSSNodes(incSS) {
        hits.reserve(proj.aln.genomes.size() * 2);
    }

    uint32_t extractRun(int32_t startGIdx, hal_index_t startGPos, hal_index_t maxLen) {
        hits.clear();
        _runLen = maxLen;
        proj.ensureGenomeSegs(startGIdx);
        const ChalGenome &rg = proj.aln.genomes[static_cast<size_t>(startGIdx)];

        if (rg.numTopSegs > 0) {
            hal_index_t tIdx = rg.findTopSegAtSite(startGPos);
            boundByTop(rg, tIdx, startGPos, false);
            recordHit(startGIdx, startGPos, false);
            updateParent(startGIdx, tIdx, startGPos, false);
            if (!noDupes) {
                updateNextTopDup(startGIdx, tIdx, startGPos, false);
            }
            updateParseDown(startGIdx, tIdx, startGPos, false);
        } else {
            hal_index_t bIdx = rg.findBotSegAtSite(startGPos);
            boundByBot(rg, bIdx, startGPos, false);
            recordHit(startGIdx, startGPos, false);
            for (uint32_t c = 0; c < rg.botNumChildren; ++c) {
                updateChild(startGIdx, bIdx, startGPos, false, c);
            }
        }
        return static_cast<uint32_t>(_runLen);
    }

  private:
    hal_index_t _runLen = 1;

    inline bool isCanonicalParalog(int32_t gIdx, hal_index_t tIdx) const {
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) return false;
        proj.ensureGenomeSegs(g.parentGenomeIdx);
        const ChalGenome &pg = proj.aln.genomes[static_cast<size_t>(g.parentGenomeIdx)];
        int32_t slot = pg.getChildSlot(gIdx);
        return slot >= 0 && pg.botChildIndex(pBotIdx, static_cast<uint32_t>(slot)) == tIdx;
    }

    inline void boundByTop(const ChalGenome &g, hal_index_t tIdx, hal_index_t pos, bool rev) {
        hal_index_t s = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t e = g.topStart[static_cast<size_t>(tIdx) + 1];
        hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
        if (rem < _runLen) _runLen = rem;
    }

    inline void boundByBot(const ChalGenome &g, hal_index_t bIdx, hal_index_t pos, bool rev) {
        hal_index_t s = g.botStart[static_cast<size_t>(bIdx)];
        hal_index_t e = g.botStart[static_cast<size_t>(bIdx) + 1];
        hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
        if (rem < _runLen) _runLen = rem;
    }

    inline void recordHit(int32_t gIdx, hal_index_t gPos, bool rev) {
        const size_t idx = static_cast<size_t>(gIdx);
        bool keep = proj.emitLeafMask[idx] != 0 || (includeSSNodes && proj.genomeToSSSlot[idx] >= 0);
        if (!keep) return;
        const ChalGenome &g = proj.aln.genomes[idx];
        const ChalSequence *seq = g.getSequenceBySite(gPos);
        if (seq == nullptr) return;
        hits.push_back({gIdx, seq->seqIdxInGenome, gPos - seq->startPos, static_cast<uint8_t>(rev ? 1 : 0)});
    }

    void updateParent(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
        if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) return;
        int32_t pGIdx = g.parentGenomeIdx;
        if (!activeScopeMask[static_cast<size_t>(pGIdx)]) return;
        if (noDupes && !isCanonicalParalog(gIdx, tIdx)) return;

        proj.ensureGenomeSegs(pGIdx);
        const ChalGenome &pg = proj.aln.genomes[static_cast<size_t>(pGIdx)];
        hal_index_t tStart = g.topStart[static_cast<size_t>(tIdx)];
        hal_index_t tEnd = g.topStart[static_cast<size_t>(tIdx) + 1];
        hal_index_t startOff = tRev ? (tEnd - 1 - tPos) : (tPos - tStart);

        bool edgeRev = g.topParentRev[static_cast<size_t>(tIdx)] != 0;
        bool pRev = tRev ^ edgeRev;
        hal_index_t pStart = pg.botStart[static_cast<size_t>(pBotIdx)];
        hal_index_t pEnd = pg.botStart[static_cast<size_t>(pBotIdx) + 1];
        hal_index_t pPos = pRev ? (pEnd - 1 - startOff) : (pStart + startOff);

        boundByBot(pg, pBotIdx, pPos, pRev);
        recordHit(pGIdx, pPos, pRev);
        updateParseUp(pGIdx, pBotIdx, pPos, pRev);

        for (uint32_t c = 0; c < pg.botNumChildren; ++c) {
            if (pg.childGenomeIdxs[c] != gIdx) {
                updateChild(pGIdx, pBotIdx, pPos, pRev, c);
            }
        }
    }

    void updateChild(int32_t gIdx, hal_index_t bIdx, hal_index_t bPos, bool bRev, uint32_t childSlot) {
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        int32_t cGIdx = g.childGenomeIdxs[childSlot];
        if (!activeScopeMask[static_cast<size_t>(cGIdx)]) return;
        hal_index_t cTopIdx = g.botChildIndex(bIdx, childSlot);
        if (cTopIdx == NULL_INDEX) return;

        proj.ensureGenomeSegs(cGIdx);
        const ChalGenome &cg = proj.aln.genomes[static_cast<size_t>(cGIdx)];
        hal_index_t bStart = g.botStart[static_cast<size_t>(bIdx)];
        hal_index_t bEnd = g.botStart[static_cast<size_t>(bIdx) + 1];
        hal_index_t startOff = bRev ? (bEnd - 1 - bPos) : (bPos - bStart);

        bool edgeRev = g.botChildReversed(bIdx, childSlot);
        bool cRev = bRev ^ edgeRev;
        hal_index_t cStart = cg.topStart[static_cast<size_t>(cTopIdx)];
        hal_index_t cEnd = cg.topStart[static_cast<size_t>(cTopIdx) + 1];
        hal_index_t cPos = cRev ? (cEnd - 1 - startOff) : (cStart + startOff);

        boundByTop(cg, cTopIdx, cPos, cRev);
        recordHit(cGIdx, cPos, cRev);
        if (!noDupes) {
            updateNextTopDup(cGIdx, cTopIdx, cPos, cRev);
        }
        updateParseDown(cGIdx, cTopIdx, cPos, cRev);
    }

    void updateNextTopDup(int32_t gIdx, hal_index_t firstTopIdx, hal_index_t firstPos, bool firstRev) {
        if (noDupes) return;
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        if (g.parentGenomeIdx < 0 || !activeScopeMask[static_cast<size_t>(g.parentGenomeIdx)]) return;
        if (g.topNextParalogy[static_cast<size_t>(firstTopIdx)] == NULL_INDEX) return;

        hal_index_t curIdx = firstTopIdx;
        hal_index_t curPos = firstPos;
        bool curRev = firstRev;
        do {
            hal_index_t dupIdx = g.topNextParalogy[static_cast<size_t>(curIdx)];
            hal_index_t curStart = g.topStart[static_cast<size_t>(curIdx)];
            hal_index_t curEnd = g.topStart[static_cast<size_t>(curIdx) + 1];
            hal_index_t startOff = curRev ? (curEnd - 1 - curPos) : (curPos - curStart);

            bool curParRev = g.topParentRev[static_cast<size_t>(curIdx)] != 0;
            bool dupParRev = g.topParentRev[static_cast<size_t>(dupIdx)] != 0;
            bool dupRev = curRev ^ (curParRev != dupParRev);

            hal_index_t dupStart = g.topStart[static_cast<size_t>(dupIdx)];
            hal_index_t dupEnd = g.topStart[static_cast<size_t>(dupIdx) + 1];
            hal_index_t dupPos = dupRev ? (dupEnd - 1 - startOff) : (dupStart + startOff);

            boundByTop(g, dupIdx, dupPos, dupRev);
            recordHit(gIdx, dupPos, dupRev);
            updateParseDown(gIdx, dupIdx, dupPos, dupRev);

            curIdx = dupIdx;
            curPos = dupPos;
            curRev = dupRev;
        } while (g.topNextParalogy[static_cast<size_t>(curIdx)] != NULL_INDEX &&
                 g.topNextParalogy[static_cast<size_t>(curIdx)] != firstTopIdx);
    }

    void updateParseUp(int32_t gIdx, hal_index_t bIdx, hal_index_t pos, bool rev) {
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t tIdx = g.botTopParse[static_cast<size_t>(bIdx)];
        if (tIdx == NULL_INDEX) return;
        while (pos >= g.topStart[static_cast<size_t>(tIdx) + 1]) ++tIdx;
        boundByTop(g, tIdx, pos, rev);
        updateParent(gIdx, tIdx, pos, rev);
        if (!noDupes) {
            updateNextTopDup(gIdx, tIdx, pos, rev);
        }
    }

    void updateParseDown(int32_t gIdx, hal_index_t tIdx, hal_index_t pos, bool rev) {
        const ChalGenome &g = proj.aln.genomes[static_cast<size_t>(gIdx)];
        hal_index_t bIdx = g.topBottomParse[static_cast<size_t>(tIdx)];
        if (bIdx == NULL_INDEX) return;
        while (pos >= g.botStart[static_cast<size_t>(bIdx) + 1]) ++bIdx;
        boundByBot(g, bIdx, pos, rev);
        for (uint32_t c = 0; c < g.botNumChildren; ++c) {
            updateChild(gIdx, bIdx, pos, rev, c);
        }
    }
};

} // namespace

void runChal4dExtract(ChalAlignment &aln, const Chal4dOptions &opts) {
    int32_t refIdx = aln.getGenomeIdx(opts.refGenomeName);
    if (refIdx < 0) {
        throw chal_exception("Genome " + opts.refGenomeName + " not found in alignment");
    }

    std::vector<Bed12Record> records;
    if (opts.inBedPath == "stdin" || opts.inBedPath == "-") {
        parseBed12Stream(std::cin, records);
    } else {
        std::ifstream ifs(opts.inBedPath);
        if (!ifs) {
            throw chal_exception("Error opening input BED file: " + opts.inBedPath);
        }
        parseBed12Stream(ifs, records);
    }

    const ChalGenome &refG = aln.genomes[static_cast<size_t>(refIdx)];
    // Validate sequence names & coordinate bounds sequentially in input order for deterministic exceptions
    std::vector<const ChalSequence *> recSeqs(records.size(), nullptr);
    for (size_t r = 0; r < records.size(); ++r) {
        const ChalSequence *seq = refG.getSequence(records[r].chrName);
        if (seq == nullptr) {
            throw chal_exception("Sequence " + records[r].chrName + " not found in genome " + opts.refGenomeName);
        }
        if (records[r].start < 0 || records[r].end < records[r].start ||
            static_cast<hal_size_t>(records[r].end) > seq->length) {
            throw chal_exception("BED coordinates out of range on sequence " + records[r].chrName + " in line " +
                                 std::to_string(records[r].lineNumber));
        }
        recSeqs[r] = seq;
    }

    const bool buildSS = !opts.outSSPath.empty();
    const bool needTraversal = opts.conserved || buildSS;

    LazyLeafProjector proj(aln);
    proj.init(refIdx, needTraversal, opts.conserved, opts.targetGenomes, opts.noAncestors, opts.numThreads);

    std::vector<std::string> outBedLines(records.size());
    std::vector<std::vector<hal_index_t>> rec4dGPos(buildSS ? records.size() : 0);
    const int useT = std::max(1, std::min(opts.numThreads, static_cast<int>(std::max<size_t>(1, records.size()))));

    bool workerErr = false;
    std::string workerErrMsg;

    const size_t nRecs = records.size();
    if (opts.conserved && proj.cladeBatchedMode) {
        // Bounded-RAM clade-batched --conserved filter:
        // Pass A: extract all candidate 4D sites on reference genome ONLY (zero other genomes needed!)
        struct Cand4dExonSite {
            hal_index_t seqPos = 0;
            hal_index_t bStart = 0;
            hal_index_t bEnd = 0;
            uint8_t alive = 1;
        };
        std::vector<std::vector<Cand4dExonSite>> recCands(nRecs);
#pragma omp parallel for num_threads(useT) schedule(dynamic, 16) if (useT > 1)
        for (size_t r = 0; r < nRecs; ++r) {
            const Bed12Record &rec = records[r];
            const ChalSequence *seq = recSeqs[r];
            const bool revStrand = (rec.strand == '-');
            const uint8_t *refPacked = refG.dnaPacked.data();
            auto &cands = recCands[r];
            int frame = 0;
            char prefix[2] = {'N', 'N'};
            const size_t nBlk = rec.blocks.size();
            for (size_t step = 0; step < nBlk; ++step) {
                const size_t bi = revStrand ? (nBlk - 1 - step) : step;
                hal_index_t bStart = rec.start + rec.blocks[bi].start;
                hal_index_t bEnd = bStart + rec.blocks[bi].length;
                if (bEnd <= rec.thickStart) continue;
                if (bStart < rec.thickStart) bStart = rec.thickStart;
                if (bEnd > rec.thickEnd) bEnd = rec.thickEnd;
                const hal_index_t cdsLen = bEnd - bStart;
                if (cdsLen <= 0) continue;
                for (hal_index_t i = 0; i < cdsLen; ++i) {
                    const hal_index_t seqPos = revStrand ? (bEnd - 1 - i) : (bStart + i);
                    const hal_index_t gPos = seq->startPos + seqPos;
                    if (frame < 2) {
                        char base = dnaUnpackBase(refPacked, gPos);
                        prefix[frame] = revStrand ? revCompUpper(base) : toUpperAscii(base);
                        ++frame;
                        continue;
                    }
                    frame = 0;
                    if (!isFourfoldDegeneratePrefix(prefix[0], prefix[1]) || i <= 1) {
                        continue;
                    }
                    cands.push_back(Cand4dExonSite{seqPos, bStart, bEnd, 1u});
                }
            }
        }

        // Pass B: filter surviving candidates across disjoint clade batches (AND across all clades == exact full-tree!)
        for (size_t kb = 0; kb < proj.cladeBatches.size(); ++kb) {
            const CladeBatch &batch = proj.cladeBatches[kb];
            proj.preloadCladeBatch(batch, opts.numThreads);
#pragma omp parallel num_threads(useT) if (useT > 1)
            {
                RunWalker4d consWalker(proj, /*noDupes=*/false, /*includeSSNodes=*/false, &batch.scopeMask);
#pragma omp for schedule(dynamic, 16)
                for (size_t r = 0; r < nRecs; ++r) {
                    if (workerErr) continue;
                    auto &cands = recCands[r];
                    if (cands.empty()) continue;
                    try {
                        const Bed12Record &rec = records[r];
                        const ChalSequence *seq = recSeqs[r];
                        const bool revStrand = (rec.strand == '-');
                        hal_index_t consRunStart = -1;
                        hal_index_t consRunEnd = -1;
                        hal_index_t prevBStart = -1;
                        hal_index_t prevBEnd = -1;

                        for (Cand4dExonSite &cs : cands) {
                            if (!cs.alive) continue;
                            if (cs.bStart != prevBStart || cs.bEnd != prevBEnd) {
                                consRunStart = -1;
                                consRunEnd = -1;
                                prevBStart = cs.bStart;
                                prevBEnd = cs.bEnd;
                            }
                            const hal_index_t seqPos = cs.seqPos;
                            if (seqPos < consRunStart || seqPos >= consRunEnd) {
                                hal_index_t probeStart = revStrand ? std::max(cs.bStart, seqPos - 255) : seqPos;
                                while (true) {
                                    uint32_t rl = consWalker.extractRun(
                                        refIdx, seq->startPos + probeStart, cs.bEnd - probeStart);
                                    consRunStart = probeStart;
                                    consRunEnd = probeStart + static_cast<hal_index_t>(rl);
                                    if (consRunEnd > seqPos) break;
                                    probeStart = consRunEnd;
                                }
                            }
                            const hal_index_t off = seqPos - consRunStart;
                            for (const ColHit4d &h : consWalker.hits) {
                                const size_t gi = static_cast<size_t>(h.genomeIdx);
                                if (!batch.targetMask[gi] || !proj.emitLeafMask[gi]) continue;
                                const ChalGenome &hg = aln.genomes[gi];
                                const ChalSequence &hseq = hg.sequences[static_cast<size_t>(h.seqIdx)];
                                const hal_index_t hPos = (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                                const bool effRev = (h.rev != 0) ^ revStrand;
                                char b0 = 'N';
                                char b1 = 'N';
                                if (!effRev) {
                                    if (hPos < 2) {
                                        cs.alive = 0;
                                        break;
                                    }
                                    b1 = toUpperAscii(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos - 1));
                                    b0 = toUpperAscii(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos - 2));
                                } else {
                                    if (hPos + 2 >= static_cast<hal_index_t>(hseq.length)) {
                                        cs.alive = 0;
                                        break;
                                    }
                                    b1 = revCompUpper(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos + 1));
                                    b0 = revCompUpper(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos + 2));
                                }
                                if (!isFourfoldDegeneratePrefix(b0, b1)) {
                                    cs.alive = 0;
                                    break;
                                }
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
            proj.evictNonSpineGenomes();
            if (workerErr) break;
        }
        if (workerErr) {
            throw chal_exception(workerErrMsg);
        }

        // Emit surviving conserved 4D sites per record in exact BED12 order
#pragma omp parallel for num_threads(useT) schedule(dynamic, 16) if (useT > 1)
        for (size_t r = 0; r < nRecs; ++r) {
            const Bed12Record &rec = records[r];
            const ChalSequence *seq = recSeqs[r];
            const bool revStrand = (rec.strand == '-');
            std::vector<hal_index_t> rel4dSites;
            rel4dSites.reserve(recCands[r].size());
            for (const Cand4dExonSite &cs : recCands[r]) {
                if (!cs.alive) continue;
                rel4dSites.push_back(cs.seqPos - rec.start);
                if (buildSS) {
                    rec4dGPos[r].push_back(seq->startPos + cs.seqPos);
                }
            }
            if (revStrand && rel4dSites.size() > 1) {
                std::reverse(rel4dSites.begin(), rel4dSites.end());
            }
            formatBed12Line(rec, rel4dSites, outBedLines[r]);
        }
    } else {
    const size_t waveSize = (opts.conserved && proj.streamingShards)
                                ? std::max<size_t>(64, static_cast<size_t>(useT) * 16)
                                : std::max<size_t>(1, nRecs);

    for (size_t wBase = 0; wBase < nRecs; wBase += waveSize) {
        const size_t wEnd = std::min(nRecs, wBase + waveSize);
#pragma omp parallel num_threads(useT) if (useT > 1)
        {
            std::unique_ptr<RunWalker4d> consWalker;
            if (opts.conserved) {
                consWalker = std::make_unique<RunWalker4d>(proj, /*noDupes=*/false, /*includeSSNodes=*/false);
            }

#pragma omp for schedule(dynamic, 16)
            for (size_t r = wBase; r < wEnd; ++r) {
                if (workerErr) continue;
                try {
                    const Bed12Record &rec = records[r];
                    const ChalSequence *seq = recSeqs[r];
                    const bool revStrand = (rec.strand == '-');
                    const uint8_t *refPacked = refG.dnaPacked.data();

                    std::vector<hal_index_t> rel4dSites;
                    int frame = 0;
                    char prefix[2] = {'N', 'N'};

                    const size_t nBlk = rec.blocks.size();
                    for (size_t step = 0; step < nBlk; ++step) {
                        const size_t bi = revStrand ? (nBlk - 1 - step) : step;
                        hal_index_t bStart = rec.start + rec.blocks[bi].start;
                        hal_index_t bEnd = bStart + rec.blocks[bi].length;
                        if (bEnd <= rec.thickStart) continue;
                        if (bStart < rec.thickStart) bStart = rec.thickStart;
                        if (bEnd > rec.thickEnd) bEnd = rec.thickEnd;
                        const hal_index_t cdsLen = bEnd - bStart;
                        if (cdsLen <= 0) continue;

                        hal_index_t consRunStart = -1;
                        hal_index_t consRunEnd = -1;

                        for (hal_index_t i = 0; i < cdsLen; ++i) {
                            const hal_index_t seqPos = revStrand ? (bEnd - 1 - i) : (bStart + i);
                            const hal_index_t gPos = seq->startPos + seqPos;
                            if (frame < 2) {
                                char base = dnaUnpackBase(refPacked, gPos);
                                prefix[frame] = revStrand ? revCompUpper(base) : toUpperAscii(base);
                                ++frame;
                                continue;
                            }

                            // frame == 2: 3rd codon position
                            frame = 0;
                            if (!isFourfoldDegeneratePrefix(prefix[0], prefix[1])) {
                                continue;
                            }

                            if (opts.conserved) {
                                // Exact match to hal::Extract4d::extractBlocks4d: split codons at exon start (i <= 1) are skipped
                                if (i <= 1) {
                                    continue;
                                }
                                if (seqPos < consRunStart || seqPos >= consRunEnd) {
                                    hal_index_t probeStart = revStrand ? std::max(bStart, seqPos - 255) : seqPos;
                                    while (true) {
                                        uint32_t rl = consWalker->extractRun(
                                            refIdx, seq->startPos + probeStart, bEnd - probeStart);
                                        consRunStart = probeStart;
                                        consRunEnd = probeStart + static_cast<hal_index_t>(rl);
                                        if (consRunEnd > seqPos) break;
                                        probeStart = consRunEnd;
                                    }
                                }
                                const hal_index_t off = seqPos - consRunStart;
                                bool allConserved = true;
                                for (const ColHit4d &h : consWalker->hits) {
                                    if (!proj.emitLeafMask[static_cast<size_t>(h.genomeIdx)]) continue;
                                    const ChalGenome &hg = aln.genomes[static_cast<size_t>(h.genomeIdx)];
                                    const ChalSequence &hseq = hg.sequences[static_cast<size_t>(h.seqIdx)];
                                    const hal_index_t hPos = (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                                    const bool effRev = (h.rev != 0) ^ revStrand;
                                    char b0 = 'N';
                                    char b1 = 'N';
                                    if (!effRev) {
                                        if (hPos < 2) {
                                            allConserved = false;
                                            break;
                                        }
                                        b1 = toUpperAscii(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos - 1));
                                        b0 = toUpperAscii(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos - 2));
                                    } else {
                                        if (hPos + 2 >= static_cast<hal_index_t>(hseq.length)) {
                                            allConserved = false;
                                            break;
                                        }
                                        b1 = revCompUpper(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos + 1));
                                        b0 = revCompUpper(proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos + 2));
                                    }
                                    if (!isFourfoldDegeneratePrefix(b0, b1)) {
                                        allConserved = false;
                                        break;
                                    }
                                }
                                if (!allConserved) {
                                    continue;
                                }
                            }

                            rel4dSites.push_back(seqPos - rec.start);
                            if (buildSS) {
                                rec4dGPos[r].push_back(gPos);
                            }
                        }
                    }

                    if (revStrand && rel4dSites.size() > 1) {
                        std::reverse(rel4dSites.begin(), rel4dSites.end());
                    }
                    formatBed12Line(rec, rel4dSites, outBedLines[r]);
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
        if (opts.conserved && proj.streamingShards) {
            proj.evictStreamingCachesIfNeeded();
        }
        if (workerErr) {
            break;
        }
    }
    }

    if (workerErr) {
        throw chal_exception(workerErrMsg);
    }

    // Deduplicate overlapping transcript 4D sites on reference coordinates (matching PHAST msa_read_maf projection)
    // and project into PHAST Sufficient Statistics (.ss) in sorted IntervalRun waves
    std::vector<std::unordered_map<std::string, uint64_t>> threadTupleCounts;
    if (buildSS) {
        size_t totalRawSites = 0;
        for (const auto &v : rec4dGPos) totalRawSites += v.size();
        std::vector<hal_index_t> uniqGPos;
        uniqGPos.reserve(totalRawSites);
        for (auto &v : rec4dGPos) {
            uniqGPos.insert(uniqGPos.end(), v.begin(), v.end());
            std::vector<hal_index_t>().swap(v);
        }
        std::sort(uniqGPos.begin(), uniqGPos.end());
        uniqGPos.erase(std::unique(uniqGPos.begin(), uniqGPos.end()), uniqGPos.end());

        const size_t nSites = uniqGPos.size();
        constexpr size_t kSiteBlock = 4096;
        const size_t nBlocks = (nSites + kSiteBlock - 1) / kSiteBlock;
        const int ssT = std::max(1, std::min(opts.numThreads, static_cast<int>(std::max<size_t>(1, nBlocks))));
        threadTupleCounts.resize(static_cast<size_t>(ssT));

        if (proj.cladeBatchedMode && nSites > 0) {
            const size_t S = proj.ssSpeciesOrder.size();
            const size_t maxWinBytes = 2ULL << 30; // 2 GiB dense column matrix ceiling
            const size_t maxWinSites = std::max<size_t>(kSiteBlock, maxWinBytes / std::max<size_t>(1, S));
            for (size_t winBeg = 0; winBeg < nSites; winBeg += maxWinSites) {
                const size_t winEnd = std::min(nSites, winBeg + maxWinSites);
                const size_t winLen = winEnd - winBeg;
                const size_t winBlocks = (winLen + kSiteBlock - 1) / kSiteBlock;
                std::vector<char> colMat(winLen * S, '-');

                for (size_t kb = 0; kb < proj.cladeBatches.size(); ++kb) {
                    const CladeBatch &batch = proj.cladeBatches[kb];
                    proj.preloadCladeBatch(batch, opts.numThreads);
#pragma omp parallel num_threads(ssT) if (ssT > 1)
                    {
                        RunWalker4d ssWalker(proj, /*noDupes=*/true, /*includeSSNodes=*/true, &batch.scopeMask);
#pragma omp for schedule(dynamic, 1)
                        for (size_t bi = 0; bi < winBlocks; ++bi) {
                            if (workerErr) continue;
                            try {
                                const size_t locBeg = bi * kSiteBlock;
                                const size_t locEnd = std::min(winLen, locBeg + kSiteBlock);
                                hal_index_t runStartG = -1;
                                hal_index_t runEndG = -1;
                                for (size_t lsi = locBeg; lsi < locEnd; ++lsi) {
                                    const hal_index_t gp = uniqGPos[winBeg + lsi];
                                    if (gp < runStartG || gp >= runEndG) {
                                        const ChalSequence *sq = refG.getSequenceBySite(gp);
                                        const hal_index_t sqEnd =
                                            (sq != nullptr) ? (sq->startPos + static_cast<hal_index_t>(sq->length))
                                                            : (gp + 1);
                                        const hal_index_t maxL =
                                            std::min<hal_index_t>(sqEnd - gp, uniqGPos[winBeg + locEnd - 1] - gp + 1);
                                        const uint32_t rl = ssWalker.extractRun(refIdx, gp, std::max<hal_index_t>(1, maxL));
                                        runStartG = gp;
                                        runEndG = gp + static_cast<hal_index_t>(rl);
                                    }
                                    const hal_index_t off = gp - runStartG;
                                    char *row = colMat.data() + lsi * S;
                                    for (const ColHit4d &h : ssWalker.hits) {
                                        const size_t gi = static_cast<size_t>(h.genomeIdx);
                                        if (!batch.targetMask[gi]) continue;
                                        const int32_t slot = proj.genomeToSSSlot[gi];
                                        if (slot < 0) continue;
                                        if (row[static_cast<size_t>(slot)] != '-') continue;
                                        const ChalGenome &hg = aln.genomes[gi];
                                        const ChalSequence &hseq = hg.sequences[static_cast<size_t>(h.seqIdx)];
                                        const hal_index_t hPos = (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                                        const char rawBase = proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos);
                                        char base = (h.rev != 0) ? revCompUpper(rawBase) : toUpperAscii(rawBase);
                                        if (base != 'A' && base != 'C' && base != 'G' && base != 'T') {
                                            base = 'N';
                                        }
                                        row[static_cast<size_t>(slot)] = base;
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
                    proj.evictNonSpineGenomes();
                    if (workerErr) {
                        throw chal_exception(workerErrMsg);
                    }
                }

                // Aggregate completed window rows into per-thread sufficient-statistics maps (zero shards resident!)
#pragma omp parallel num_threads(ssT) if (ssT > 1)
                {
                    const int tid = omp_get_thread_num();
                    auto &localMap = threadTupleCounts[static_cast<size_t>(tid)];
                    std::string pat(S, '-');
#pragma omp for schedule(static)
                    for (size_t lsi = 0; lsi < winLen; ++lsi) {
                        std::memcpy(pat.data(), colMat.data() + lsi * S, S);
                        localMap[pat] += 1ULL;
                    }
                }
            }
        } else {
        const size_t blkWave = proj.streamingShards ? std::max<size_t>(1, static_cast<size_t>(ssT) * 2)
                                                    : std::max<size_t>(1, nBlocks);
        for (size_t wb = 0; wb < nBlocks; wb += blkWave) {
            const size_t we = std::min(nBlocks, wb + blkWave);
#pragma omp parallel num_threads(ssT) if (ssT > 1)
            {
                const int tid = omp_get_thread_num();
                RunWalker4d ssWalker(proj, /*noDupes=*/true, /*includeSSNodes=*/true);
                std::string ssPattern(proj.ssSpeciesOrder.size(), '-');

#pragma omp for schedule(dynamic, 1)
                for (size_t bi = wb; bi < we; ++bi) {
                    if (workerErr) continue;
                    try {
                        const size_t sBeg = bi * kSiteBlock;
                        const size_t sEnd = std::min(nSites, sBeg + kSiteBlock);
                        hal_index_t runStartG = -1;
                        hal_index_t runEndG = -1;
                        for (size_t si = sBeg; si < sEnd; ++si) {
                            const hal_index_t gp = uniqGPos[si];
                            if (gp < runStartG || gp >= runEndG) {
                                const ChalSequence *sq = refG.getSequenceBySite(gp);
                                const hal_index_t sqEnd = (sq != nullptr)
                                                              ? (sq->startPos + static_cast<hal_index_t>(sq->length))
                                                              : (gp + 1);
                                const hal_index_t maxL = std::min<hal_index_t>(sqEnd - gp, uniqGPos[sEnd - 1] - gp + 1);
                                const uint32_t rl = ssWalker.extractRun(refIdx, gp, std::max<hal_index_t>(1, maxL));
                                runStartG = gp;
                                runEndG = gp + static_cast<hal_index_t>(rl);
                            }
                            const hal_index_t off = gp - runStartG;
                            std::fill(ssPattern.begin(), ssPattern.end(), '-');
                            for (const ColHit4d &h : ssWalker.hits) {
                                const int32_t slot = proj.genomeToSSSlot[static_cast<size_t>(h.genomeIdx)];
                                if (slot < 0) continue;
                                if (ssPattern[static_cast<size_t>(slot)] != '-') continue;
                                const ChalGenome &hg = aln.genomes[static_cast<size_t>(h.genomeIdx)];
                                const ChalSequence &hseq = hg.sequences[static_cast<size_t>(h.seqIdx)];
                                const hal_index_t hPos = (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                                const char rawBase = proj.getBaseAt(h.genomeIdx, hseq.startPos + hPos);
                                char base = (h.rev != 0) ? revCompUpper(rawBase) : toUpperAscii(rawBase);
                                if (base != 'A' && base != 'C' && base != 'G' && base != 'T') {
                                    base = 'N';
                                }
                                ssPattern[static_cast<size_t>(slot)] = base;
                            }
                            threadTupleCounts[static_cast<size_t>(tid)][ssPattern] += 1ULL;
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
            if (proj.streamingShards) {
                proj.evictStreamingCachesIfNeeded();
            }
            if (workerErr) {
                throw chal_exception(workerErrMsg);
            }
        }
        }
    }

    // Write BED12 output in exact input record order
    if (opts.outBedPath == "stdout" || opts.outBedPath == "-") {
        for (const std::string &ln : outBedLines) {
            if (!ln.empty()) {
                std::cout << ln;
            }
        }
        std::cout.flush();
    } else if (!opts.outBedPath.empty()) {
        std::ios_base::openmode mode = std::ios::out | std::ios::binary | (opts.append ? std::ios::app : std::ios::trunc);
        std::ofstream ofs(opts.outBedPath, mode);
        if (!ofs) {
            throw chal_exception("Error opening output BED file: " + opts.outBedPath);
        }
        for (const std::string &ln : outBedLines) {
            if (!ln.empty()) {
                ofs << ln;
            }
        }
        ofs.flush();
        if (!ofs) {
            throw chal_exception("Short write on output BED file: " + opts.outBedPath);
        }
    }

    // Write PHAST Sufficient Statistics (.ss) if requested
    if (buildSS) {
        std::unordered_map<std::string, uint64_t> merged;
        for (auto &m : threadTupleCounts) {
            for (const auto &kv : m) {
                merged[kv.first] += kv.second;
            }
        }
        std::vector<std::pair<std::string, uint64_t>> sortedTuples(merged.begin(), merged.end());
        std::sort(sortedTuples.begin(), sortedTuples.end(), [](const auto &a, const auto &b) {
            return a.first < b.first;
        });
        uint64_t totalCols = 0;
        for (const auto &kv : sortedTuples) {
            totalCols += kv.second;
        }

        std::ofstream ssOut(opts.outSSPath, std::ios::out | std::ios::binary | std::ios::trunc);
        if (!ssOut) {
            throw chal_exception("Error opening output SS file: " + opts.outSSPath);
        }
        ssOut << "NSEQS = " << proj.ssSpeciesOrder.size() << "\n";
        ssOut << "LENGTH = " << totalCols << "\n";
        ssOut << "TUPLE_SIZE = 1\n";
        ssOut << "NTUPLES = " << sortedTuples.size() << "\n";
        ssOut << "NAMES = ";
        for (size_t i = 0; i < proj.ssSpeciesOrder.size(); ++i) {
            if (i > 0) ssOut << ',';
            ssOut << aln.genomes[static_cast<size_t>(proj.ssSpeciesOrder[i])].name;
        }
        ssOut << "\n";
        ssOut << "ALPHABET = ACGT\n";
        ssOut << "NCATS = -1\n\n";
        for (size_t i = 0; i < sortedTuples.size(); ++i) {
            ssOut << i << '\t' << sortedTuples[i].first << '\t' << sortedTuples[i].second << '\n';
        }
        ssOut.flush();
        if (!ssOut) {
            throw chal_exception("Short write on output SS file: " + opts.outSSPath);
        }
    }

    if (!opts.outTreePath.empty()) {
        std::ofstream trOut(opts.outTreePath, std::ios::out | std::ios::binary | std::ios::trunc);
        if (!trOut) {
            throw chal_exception("Error opening output tree file: " + opts.outTreePath);
        }
        trOut << aln.getNewickTree() << "\n";
    }
}

} // namespace chal
