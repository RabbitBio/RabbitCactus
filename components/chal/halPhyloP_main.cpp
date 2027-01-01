#include "chal_cli.h"
#include "chal_phylop.h"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <iostream>

using namespace chal;

namespace {

static std::string toLowerStr(std::string s) {
    for (char &c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

} // namespace

int main(int argc, char **argv) {
    ChalCliParser parser(
        "Compute single-base PhyloP conservation/acceleration scores directly on .chal / sharded .chal / .hal "
        "(drop-in for halPhyloP, with OpenMP parallelism, .wig.gz BGZF output, and single-pass multi-clade --subtrees)");
    parser.addArgument("halPath");
    parser.addArgument("refGenome");
    parser.addArgument("modPath");
    parser.addArgument("outWiggle");

    parser.addOption("refSequence", "");
    parser.addOption("refBed", "");
    parser.addOption("start", "0");
    parser.addOption("length", "0");
    parser.addOption("step", "1");
    parser.addOption("prec", "3");
    parser.addOption("subtree", "");
    parser.addOption("dupMask", "soft");
    parser.addOption("dupType", "ambiguous");

    // High-throughput B10K extensions
    parser.addOption("subtrees", "");
    parser.addOption("outSubtreeDir", "");
    parser.addOption("chunkSize", "1000000");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &halPath = parser.getArg(0);
    if (detectAlignmentFormat(halPath) == AlignmentFileFormat::HDF5_HAL &&
        parser.getStr("subtrees").empty() && parser.getStr("outSubtreeDir").empty()) {
        execStockHalTool("halPhyloP", argc, argv);
    }

    try {
        ChalPhyloPOptions opts;
        opts.halPath = halPath;
        opts.refGenomeName = cleanHalOptString(parser.getArg(1));
        opts.modPath = cleanHalOptString(parser.getArg(2));
        opts.outWigglePath = cleanHalOptString(parser.getArg(3));

        opts.refSequenceName = parser.getStr("refSequence");
        opts.refBedPath = parser.getStr("refBed");
        opts.start = parser.getInt64("start");
        opts.length = parser.getUInt64("length");
        int64_t stepVal = parser.getInt64("step");
        if (stepVal < 1) {
            throw chal_exception("--step must be >= 1");
        }
        opts.step = static_cast<uint32_t>(stepVal);
        opts.prec = static_cast<int>(parser.getInt64("prec"));
        if (opts.prec < 0 || opts.prec > 15) {
            throw chal_exception("--prec must be between 0 and 15");
        }

        opts.subtreeName = parser.getStr("subtree");

        const std::string dm = toLowerStr(parser.getStr("dupMask"));
        if (dm == "soft") {
            opts.dupMask = PhyloPDupMask::SOFT;
        } else if (dm == "hard") {
            opts.dupMask = PhyloPDupMask::HARD;
        } else {
            throw chal_exception("--dupMask must be \"soft\" or \"hard\"");
        }

        const std::string dt = toLowerStr(parser.getStr("dupType"));
        if (dt == "ambiguous") {
            opts.dupType = PhyloPDupType::AMBIGUOUS;
        } else if (dt == "all") {
            opts.dupType = PhyloPDupType::ALL;
        } else {
            throw chal_exception("--dupType must be \"ambiguous\" or \"all\"");
        }

        const std::string subCsv = parser.getStr("subtrees");
        if (!subCsv.empty()) {
            for (const std::string &tok : splitChar(subCsv, ',')) {
                if (!tok.empty()) {
                    opts.extraSubtrees.push_back(tok);
                }
            }
        }
        opts.outSubtreeDir = parser.getStr("outSubtreeDir");
        if (!opts.extraSubtrees.empty() && opts.outSubtreeDir.empty()) {
            throw chal_exception("--outSubtreeDir is required when --subtrees is specified");
        }

        opts.chunkSize = std::max<int64_t>(1000, parser.getInt64("chunkSize"));
        opts.numThreads = resolveThreadCount(static_cast<int>(parser.getInt64("threads")));

        ChalAlignment aln = ChalAlignment::open(opts.halPath, /*loadAll=*/false, opts.numThreads);
        runChalPhyloP(aln, opts);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
