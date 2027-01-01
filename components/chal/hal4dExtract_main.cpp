#include "chal_4d_extract.h"
#include "chal_cli.h"

#include <cstdlib>
#include <iostream>

using namespace chal;

int main(int argc, char **argv) {
    ChalCliParser parser(
        "Extract Fourfold-Degenerate codon positions from a BED12 file on .chal / sharded .chal / .hal "
        "(drop-in for hal4dExtract, with optional single-pass PHAST .ss sufficient statistics export)");
    parser.addArgument("halPath");
    parser.addArgument("refGenome");
    parser.addArgument("inBed");
    parser.addArgument("outBed");
    parser.addFlag("conserved");
    parser.addFlag("append");
    parser.addOption("outSS", "");
    parser.addOption("outTree", "");
    parser.addOption("targetGenomes", "");
    parser.addFlag("noAncestors");

    try {
        parser.parse(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        parser.printUsage(std::cerr);
        return 1;
    }

    const std::string &halPath = parser.getArg(0);
    if (detectAlignmentFormat(halPath) == AlignmentFileFormat::HDF5_HAL &&
        parser.getStr("outSS").empty() && parser.getStr("outTree").empty()) {
        execStockHalTool("hal4dExtract", argc, argv);
    }

    try {
        Chal4dOptions opts;
        opts.halPath = halPath;
        opts.refGenomeName = cleanHalOptString(parser.getArg(1));
        opts.inBedPath = cleanHalOptString(parser.getArg(2));
        opts.outBedPath = cleanHalOptString(parser.getArg(3));
        opts.conserved = parser.getFlag("conserved");
        opts.append = parser.getFlag("append");
        opts.outSSPath = parser.getStr("outSS");
        opts.outTreePath = parser.getStr("outTree");
        opts.targetGenomes = parser.getStr("targetGenomes");
        opts.noAncestors = parser.isSpecified("noAncestors") ? parser.getFlag("noAncestors") : true;

        int reqThreads = static_cast<int>(parser.getInt64("threads"));
        opts.numThreads = resolveThreadCount(reqThreads);

        ChalAlignment aln = ChalAlignment::open(opts.halPath, false, opts.numThreads);
        runChal4dExtract(aln, opts);
    } catch (const chal_exception &e) {
        std::cerr << "hal exception caught: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception &e) {
        std::cerr << "Exception caught: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
