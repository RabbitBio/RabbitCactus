#pragma once

#include "chal_format.h"

#include <cstdint>
#include <string>
#include <vector>

namespace chal {

enum class PhyloPDupMask : uint8_t {
    SOFT = 0, // mask only species where duplications occur (default)
    HARD = 1  // mask entire alignment column (score = 0) if any duplication occurs
};

enum class PhyloPDupType : uint8_t {
    AMBIGUOUS = 0, // only duplications where copies in same species have different bases (default)
    ALL = 1        // any duplication (>= 2 copies in same species)
};

struct PhyloPWorkSpan {
    std::string refSeqName;
    hal_index_t start = 0;       // 0-based start in refSeq
    hal_size_t length = 0;       // span length in refSeq (>= 1)
    uint32_t step = 1;           // step size (>= 1)
    bool emitFixedStepHeader = true;
};

struct ChalPhyloPOptions {
    std::string halPath;
    std::string refGenomeName;
    std::string modPath;
    std::string outWigglePath;

    std::string refSequenceName;
    std::string refBedPath;
    hal_index_t start = 0;
    hal_size_t length = 0;
    uint32_t step = 1;
    int prec = 3;

    PhyloPDupMask dupMask = PhyloPDupMask::SOFT;
    PhyloPDupType dupType = PhyloPDupType::AMBIGUOUS;

    // Single-clade drop-in compatibility (--subtree <nodeName>)
    std::string subtreeName;

    // Multi-clade single-pass B10K discovery mode (--subtrees <c1,c2,...> --outSubtreeDir <dir>)
    // When subtrees is non-empty, outWigglePath receives the whole-tree CONACC track (if non-empty)
    // and each clade in `subtrees` writes `<outSubtreeDir>/<clade>.wig` (or `.wig.gz` if gzipped).
    std::vector<std::string> extraSubtrees;
    std::string outSubtreeDir;

    int64_t chunkSize = 1000000; // 1 Mbp parallel reference window
    int numThreads = 1;
};

// Reusable batch evaluator (shared between single-node OpenMP `rabbit-halPhyloP` and multi-node `rabbit-cactus-phylop-mpi`)
class ChalPhyloPBatchEngine {
  public:
    ChalPhyloPBatchEngine(ChalAlignment &aln, const ChalPhyloPOptions &opts, int initThreads);
    ~ChalPhyloPBatchEngine();

    // Builds ordered list of reference work spans (handling whole-genome, --refSequence/--start/--length, or --refBed,
    // split into <= chunkSize parallel tasks with exact step alignment and single fixedStep header per contiguous interval).
    std::vector<PhyloPWorkSpan> buildWorkSpans() const;

    // Evaluates one work span into ASCII wiggle text for:
    //   outPrimaryWig: main output (`CONACC` if opts.subtreeName is empty, else `--subtree` track)
    //   outExtraSubtreeWigs[0..K-1]: optional extra clade tracks when `opts.extraSubtrees` is non-empty
    void evaluateSpanToWiggle(const PhyloPWorkSpan &span,
                              std::vector<char> &outPrimaryWig,
                              std::vector<std::vector<char>> *outExtraSubtreeWigs = nullptr) const;

    // Compresses raw ASCII wiggle chunk into an independent RFC1952 / BGZF gzip member via libdeflate
    static void compressGzipMember(const char *src, size_t len, std::vector<uint8_t> &outGz);
    static void appendBgzfEofBlock(std::vector<uint8_t> &outGz);

    bool isStreamingMode() const;
    bool isCladeBatchedMode() const;
    void evictStreamingCachesIfNeeded() const;
    size_t numExtraSubtrees() const;
    const std::string &extraSubtreeName(size_t i) const;

    // Evaluates a batch of work spans in bounded-RAM clade-partitioned passes (100% IEEE-754 bit-identical
    // to evaluateSpanToWiggle, capping RAM under cgroup/RC_CHAL_CACHE_GIB even at B10K scale).
    void evaluateSpansWaveCladeBatched(const PhyloPWorkSpan *spans,
                                       size_t count,
                                       int numThreads,
                                       bool compressGzip,
                                       std::vector<std::vector<char>> &outRawPrimary,
                                       std::vector<std::vector<uint8_t>> &outGzPrimary,
                                       std::vector<std::vector<std::vector<char>>> *outRawExtra,
                                       std::vector<std::vector<std::vector<uint8_t>>> *outGzExtra) const;

  private:
    struct Impl;
    Impl *impl_ = nullptr;
};

void runChalPhyloP(ChalAlignment &aln, const ChalPhyloPOptions &opts);

} // namespace chal
