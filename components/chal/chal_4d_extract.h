#pragma once

#include "chal_format.h"

#include <string>

namespace chal {

struct Chal4dOptions {
    std::string halPath;
    std::string refGenomeName;
    std::string inBedPath;
    std::string outBedPath;
    bool conserved = false;
    bool append = false;

    // High-throughput B10K extensions: single-pass Sufficient Statistics (.ss) & Newick export for phyloFit
    std::string outSSPath;
    std::string outTreePath;
    std::string targetGenomes;
    bool noAncestors = true;
    int numThreads = 1;
};

void runChal4dExtract(ChalAlignment &aln, const Chal4dOptions &opts);

} // namespace chal
