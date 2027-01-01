#include "chal_phylop.h"
#include "chal_taffy_bridge.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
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

namespace fs = std::filesystem;

static constexpr double kLn10 = 2.3025850929940459;
static constexpr double kMinPval = 1e-20;
static constexpr double kScaleMax = 999999999.0;
static constexpr double kSubtreeBgMin = 1e-6;
static constexpr double kRescaleThreshold = 0x1p-128; // 2^-128
static constexpr double kRescaleFactor = 0x1p+128;    // 2^+128
static constexpr double kRescaleLogOffset = -128.0 * 0.69314718055994530942; // -128 * ln(2)

inline uint8_t asciiToBaseCode(char c, bool rev) {
    if (!rev) {
        switch (c) {
            case 'A':
            case 'a':
                return 0;
            case 'C':
            case 'c':
                return 1;
            case 'G':
            case 'g':
                return 2;
            case 'T':
            case 't':
                return 3;
            default:
                return 4; // 'N' / ambiguous
        }
    } else {
        switch (c) {
            case 'A':
            case 'a':
                return 3; // T
            case 'C':
            case 'c':
                return 2; // G
            case 'G':
            case 'g':
                return 1; // C
            case 'T':
            case 't':
                return 0; // A
            default:
                return 4;
        }
    }
}

inline int canonicalBaseIdx(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 0;
        case 'C':
        case 'c':
            return 1;
        case 'G':
        case 'g':
            return 2;
        case 'T':
        case 't':
            return 3;
        default:
            return -1;
    }
}

using Mat4 = std::array<std::array<double, 4>, 4>;

inline Mat4 mat4Mul(const Mat4 &A, const Mat4 &B) {
    Mat4 C{};
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 4; ++k) {
            const double aik = A[i][k];
            for (int j = 0; j < 4; ++j) {
                C[i][j] += aik * B[k][j];
            }
        }
    }
    return C;
}

// ============================================================================
// PHAST .mod Substitution Model + Real Symmetric Jacobi Spectral Engine
// ============================================================================
struct TreeNode {
    std::string name;
    int32_t parent = -1;
    std::vector<int32_t> children;
    double branchLen = 0.0;
    int32_t leafSlot = -1; // [0..numLeaves-1] if leaf, else -1
    Mat4 P1{};             // precomputed exp(1.0 * branchLen * Q)
};

struct CladePartition {
    std::string name;
    int32_t subtreeRootNode = -1;
    std::vector<uint8_t> nodeInSubtree; // size = nodes.size()
    std::vector<uint8_t> leafInSubtree; // size = numLeaves
};

struct PhyloPModel {
    std::array<double, 4> pi{{0.25, 0.25, 0.25, 0.25}};
    std::array<double, 4> logPi{};
    Mat4 Q{};
    Mat4 Q2{};

    bool isReversible = false;
    // Spectral decomposition for reversible Q:
    // P(t)_{ab} = pi[b] + sum_{k=1..3} C[k][a][b] * exp(lam[k] * t)
    std::array<double, 4> lam{{0.0, 0.0, 0.0, 0.0}};
    std::array<Mat4, 4> C{};
    std::array<Mat4, 4> C_d1{}; // lam[k] * C[k]
    std::array<Mat4, 4> C_d2{}; // lam[k]^2 * C[k]

    // Flattened tree in post-order (children always precede parent; rootIdx == nodes.size() - 1)
    std::vector<TreeNode> nodes;
    int32_t rootNodeIdx = -1;
    std::vector<std::string> leafNames;

    void loadFromFile(const std::string &modPath) {
        std::ifstream ifs(modPath);
        if (!ifs) {
            throw chal_exception("Cannot open PHAST .mod file: " + modPath);
        }

        std::vector<std::string> tokens;
        std::string line;
        std::string treeStr;
        bool readingTree = false;

        while (std::getline(ifs, line)) {
            size_t hashPos = line.find('#');
            if (hashPos != std::string::npos) {
                line.resize(hashPos);
            }
            if (readingTree) {
                treeStr.append(line);
                if (treeStr.find(';') != std::string::npos) {
                    readingTree = false;
                }
                continue;
            }
            size_t p = 0;
            while (p < line.size() && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
            if (p == line.size()) continue;

            if (line.compare(p, 5, "TREE:") == 0) {
                std::string rest = line.substr(p + 5);
                treeStr = rest;
                if (treeStr.find(';') == std::string::npos) {
                    readingTree = true;
                }
                continue;
            }

            std::istringstream iss(line.substr(p));
            std::string tok;
            while (iss >> tok) {
                tokens.push_back(std::move(tok));
            }
        }

        int alphabetPerm[4] = {0, 1, 2, 3}; // file state index -> canonical {A=0,C=1,G=2,T=3}
        bool hasAlphabet = false;
        bool hasBg = false;
        bool hasRateMat = false;
        int order = 0;

        for (size_t i = 0; i < tokens.size(); ++i) {
            const std::string &tk = tokens[i];
            if (tk == "ALPHABET:") {
                std::vector<char> letters;
                while (i + 1 < tokens.size() && tokens[i + 1].back() != ':') {
                    const std::string &a = tokens[++i];
                    if (a.size() == 1) {
                        letters.push_back(a[0]);
                    } else {
                        for (char c : a) letters.push_back(c);
                    }
                    if (letters.size() >= 4) break;
                }
                if (letters.size() != 4) {
                    throw chal_exception("Expected 4 nucleotide states in ALPHABET of " + modPath);
                }
                bool seen[4] = {false, false, false, false};
                for (int s = 0; s < 4; ++s) {
                    int cid = canonicalBaseIdx(letters[static_cast<size_t>(s)]);
                    if (cid < 0 || seen[cid]) {
                        throw chal_exception("Invalid ALPHABET in " + modPath + " (expected A C G T)");
                    }
                    seen[cid] = true;
                    alphabetPerm[s] = cid;
                }
                hasAlphabet = true;
            } else if (tk == "ORDER:") {
                if (i + 1 >= tokens.size()) throw chal_exception("Truncated ORDER in " + modPath);
                order = std::stoi(tokens[++i]);
                if (order != 0) {
                    throw chal_exception("Only single-nucleotide (ORDER: 0) PHAST .mod models are supported");
                }
            } else if (tk == "NRATES:") {
                if (i + 1 >= tokens.size()) throw chal_exception("Truncated NRATES in " + modPath);
                int nrates = std::stoi(tokens[++i]);
                if (nrates != 1) {
                    throw chal_exception("Multi-category discrete-gamma .mod (NRATES > 1) is not supported in single-base halPhyloP");
                }
            } else if (tk == "BACKGROUND:") {
                if (i + 4 >= tokens.size()) throw chal_exception("Truncated BACKGROUND in " + modPath);
                for (int s = 0; s < 4; ++s) {
                    pi[static_cast<size_t>(alphabetPerm[s])] = std::stod(tokens[++i]);
                }
                hasBg = true;
            } else if (tk == "RATE_MAT:") {
                if (i + 16 >= tokens.size()) throw chal_exception("Truncated RATE_MAT in " + modPath);
                for (int r = 0; r < 4; ++r) {
                    for (int c = 0; c < 4; ++c) {
                        Q[static_cast<size_t>(alphabetPerm[r])][static_cast<size_t>(alphabetPerm[c])] =
                            std::stod(tokens[++i]);
                    }
                }
                hasRateMat = true;
            }
        }

        if (!hasAlphabet || !hasBg || !hasRateMat || treeStr.empty()) {
            throw chal_exception("Incomplete PHAST .mod file (missing ALPHABET, BACKGROUND, RATE_MAT, or TREE): " + modPath);
        }

        // Normalize stationary distribution & enforce exact zero row-sums on Q
        double sumPi = pi[0] + pi[1] + pi[2] + pi[3];
        if (sumPi <= 0.0) {
            throw chal_exception("Invalid BACKGROUND frequencies in " + modPath);
        }
        for (int a = 0; a < 4; ++a) {
            pi[a] /= sumPi;
            if (pi[a] <= 0.0) {
                throw chal_exception("Non-positive BACKGROUND frequency in " + modPath);
            }
            logPi[a] = std::log(pi[a]);
        }

        for (int a = 0; a < 4; ++a) {
            double offDiag = 0.0;
            for (int b = 0; b < 4; ++b) {
                if (b != a) {
                    if (Q[a][b] < 0.0 && Q[a][b] > -1e-12) Q[a][b] = 0.0;
                    offDiag += Q[a][b];
                }
            }
            Q[a][a] = -offDiag;
        }
        Q2 = mat4Mul(Q, Q);

        initSpectralDecomposition();

        // Parse Newick TREE into post-order node list
        size_t semi = treeStr.find(';');
        if (semi == std::string::npos) {
            throw chal_exception("Missing ';' in TREE of " + modPath);
        }
        std::unique_ptr<NewickNode> ast = parseNewick(treeStr.substr(0, semi + 1));
        nodes.clear();
        leafNames.clear();
        rootNodeIdx = buildPostOrder(*ast);
        nodes[static_cast<size_t>(rootNodeIdx)].branchLen = 0.0;
        if (leafNames.size() < 2) {
            throw chal_exception("TREE in " + modPath + " has fewer than 2 leaves");
        }

        for (size_t i = 0; i < nodes.size(); ++i) {
            if (!std::isfinite(nodes[i].branchLen) || nodes[i].branchLen < 0.0) {
                nodes[i].branchLen = 0.0;
            }
            computeProbMatrix(nodes[i].branchLen, nodes[i].P1);
        }
    }

    int32_t buildPostOrder(const NewickNode &ast) {
        std::vector<int32_t> childIds;
        childIds.reserve(ast.children.size());
        for (const auto &ch : ast.children) {
            childIds.push_back(buildPostOrder(*ch));
        }
        int32_t myId = static_cast<int32_t>(nodes.size());
        TreeNode nd;
        nd.name = ast.label;
        nd.branchLen = std::isfinite(ast.branchLength) ? std::max(0.0, ast.branchLength) : 0.0;
        nd.children = std::move(childIds);
        if (nd.children.empty()) {
            if (nd.name.empty()) {
                throw chal_exception("Unnamed leaf node in .mod TREE");
            }
            nd.leafSlot = static_cast<int32_t>(leafNames.size());
            leafNames.push_back(nd.name);
        }
        nodes.push_back(std::move(nd));
        for (int32_t cid : nodes[static_cast<size_t>(myId)].children) {
            nodes[static_cast<size_t>(cid)].parent = myId;
        }
        return myId;
    }

    void initSpectralDecomposition() {
        double maxAsym = 0.0;
        for (int a = 0; a < 4; ++a) {
            for (int b = a + 1; b < 4; ++b) {
                double diff = std::abs(pi[a] * Q[a][b] - pi[b] * Q[b][a]);
                if (diff > maxAsym) maxAsym = diff;
            }
        }
        if (maxAsym > 5e-4) {
            isReversible = false;
            return;
        }

        // Symmetrize S = D^{1/2} Q D^{-1/2}
        std::array<double, 4> sqrtPi{};
        std::array<double, 4> invSqrtPi{};
        for (int a = 0; a < 4; ++a) {
            sqrtPi[a] = std::sqrt(pi[a]);
            invSqrtPi[a] = 1.0 / sqrtPi[a];
        }

        Mat4 S{};
        for (int a = 0; a < 4; ++a) {
            S[a][a] = Q[a][a];
            for (int b = a + 1; b < 4; ++b) {
                double sab = 0.5 * (sqrtPi[a] * Q[a][b] * invSqrtPi[b] + sqrtPi[b] * Q[b][a] * invSqrtPi[a]);
                S[a][b] = sab;
                S[b][a] = sab;
            }
        }

        // Cyclic 4x4 Jacobi eigendecomposition: S = V * diag(d) * V^T
        Mat4 V{};
        for (int a = 0; a < 4; ++a) V[a][a] = 1.0;

        for (int sweep = 0; sweep < 40; ++sweep) {
            double offNorm = 0.0;
            for (int p = 0; p < 4; ++p) {
                for (int q = p + 1; q < 4; ++q) {
                    offNorm += S[p][q] * S[p][q];
                }
            }
            if (offNorm < 1e-30) break;

            for (int p = 0; p < 4; ++p) {
                for (int q = p + 1; q < 4; ++q) {
                    const double apq = S[p][q];
                    if (std::abs(apq) < 1e-17) continue;
                    const double app = S[p][p];
                    const double aqq = S[q][q];
                    const double tau = (aqq - app) / (2.0 * apq);
                    const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                                  : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                    const double c = 1.0 / std::sqrt(1.0 + t * t);
                    const double s = t * c;

                    S[p][p] = app - t * apq;
                    S[q][q] = aqq + t * apq;
                    S[p][q] = 0.0;
                    S[q][p] = 0.0;

                    for (int r = 0; r < 4; ++r) {
                        if (r != p && r != q) {
                            const double srp = S[r][p];
                            const double srq = S[r][q];
                            S[r][p] = c * srp - s * srq;
                            S[p][r] = S[r][p];
                            S[r][q] = s * srp + c * srq;
                            S[q][r] = S[r][q];
                        }
                    }
                    for (int r = 0; r < 4; ++r) {
                        const double vrp = V[r][p];
                        const double vrq = V[r][q];
                        V[r][p] = c * vrp - s * vrq;
                        V[r][q] = s * vrp + c * vrq;
                    }
                }
            }
        }

        // Put the stationary eigenvalue (~0) at index 0
        int zeroIdx = 0;
        for (int k = 1; k < 4; ++k) {
            if (std::abs(S[k][k]) < std::abs(S[zeroIdx][zeroIdx])) {
                zeroIdx = k;
            }
        }
        if (zeroIdx != 0) {
            std::swap(S[0][0], S[zeroIdx][zeroIdx]);
            for (int r = 0; r < 4; ++r) {
                std::swap(V[r][0], V[r][zeroIdx]);
            }
        }

        lam[0] = 0.0;
        for (int k = 1; k < 4; ++k) {
            lam[k] = std::min(0.0, S[k][k]);
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    const double cab = invSqrtPi[a] * V[a][k] * V[b][k] * sqrtPi[b];
                    C[k][a][b] = cab;
                    C_d1[k][a][b] = lam[k] * cab;
                    C_d2[k][a][b] = lam[k] * lam[k] * cab;
                }
            }
        }
        isReversible = true;
    }

    inline void computeProbMatrix(double t, Mat4 &P) const {
        if (t <= 0.0) {
            P = Mat4{};
            for (int a = 0; a < 4; ++a) P[a][a] = 1.0;
            return;
        }
        if (__builtin_expect(isReversible, 1)) {
            const double e1 = std::exp(lam[1] * t);
            const double e2 = std::exp(lam[2] * t);
            const double e3 = std::exp(lam[3] * t);
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    double v = pi[b] + C[1][a][b] * e1 + C[2][a][b] * e2 + C[3][a][b] * e3;
                    P[a][b] = (v > 0.0) ? v : 0.0;
                }
            }
            return;
        }
        computeNonRevExp(t, P);
    }

    // Computes P = exp(rho * branchLen * Q), dP/d(rho) = branchLen * Q * P, d2P/d(rho)^2 = branchLen^2 * Q^2 * P
    inline void computeProbAndDerivs1D(double rho, double branchLen, Mat4 &P, Mat4 &dP, Mat4 &d2P) const {
        const double t = rho * branchLen;
        if (__builtin_expect(isReversible, 1)) {
            const double e1 = (t > 0.0) ? std::exp(lam[1] * t) : 1.0;
            const double e2 = (t > 0.0) ? std::exp(lam[2] * t) : 1.0;
            const double e3 = (t > 0.0) ? std::exp(lam[3] * t) : 1.0;
            const double b1 = branchLen;
            const double b2 = branchLen * branchLen;
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    double pv = (t > 0.0)
                                    ? (pi[b] + C[1][a][b] * e1 + C[2][a][b] * e2 + C[3][a][b] * e3)
                                    : ((a == b) ? 1.0 : 0.0);
                    P[a][b] = (pv > 0.0) ? pv : 0.0;
                    dP[a][b] = b1 * (C_d1[1][a][b] * e1 + C_d1[2][a][b] * e2 + C_d1[3][a][b] * e3);
                    d2P[a][b] = b2 * (C_d2[1][a][b] * e1 + C_d2[2][a][b] * e2 + C_d2[3][a][b] * e3);
                }
            }
            return;
        }
        computeNonRevExp(t, P);
        Mat4 QP = mat4Mul(Q, P);
        Mat4 Q2P = mat4Mul(Q2, P);
        const double b1 = branchLen;
        const double b2 = branchLen * branchLen;
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                dP[a][b] = b1 * QP[a][b];
                d2P[a][b] = b2 * Q2P[a][b];
            }
        }
    }

    inline void computeProbAndDeriv1(double rho, double branchLen, Mat4 &P, Mat4 &dP) const {
        const double t = rho * branchLen;
        if (__builtin_expect(isReversible, 1)) {
            const double e1 = (t > 0.0) ? std::exp(lam[1] * t) : 1.0;
            const double e2 = (t > 0.0) ? std::exp(lam[2] * t) : 1.0;
            const double e3 = (t > 0.0) ? std::exp(lam[3] * t) : 1.0;
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    double pv = (t > 0.0)
                                    ? (pi[b] + C[1][a][b] * e1 + C[2][a][b] * e2 + C[3][a][b] * e3)
                                    : ((a == b) ? 1.0 : 0.0);
                    P[a][b] = (pv > 0.0) ? pv : 0.0;
                    dP[a][b] = branchLen * (C_d1[1][a][b] * e1 + C_d1[2][a][b] * e2 + C_d1[3][a][b] * e3);
                }
            }
            return;
        }
        computeNonRevExp(t, P);
        Mat4 QP = mat4Mul(Q, P);
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                dP[a][b] = branchLen * QP[a][b];
            }
        }
    }

    void computeNonRevExp(double t, Mat4 &P) const {
        if (t <= 0.0) {
            P = Mat4{};
            for (int a = 0; a < 4; ++a) P[a][a] = 1.0;
            return;
        }
        double norm = 0.0;
        for (int a = 0; a < 4; ++a) {
            double rsum = 0.0;
            for (int b = 0; b < 4; ++b) rsum += std::abs(Q[a][b]) * t;
            if (rsum > norm) norm = rsum;
        }
        int s = 0;
        while (norm > 0.25 && s < 40) {
            norm *= 0.5;
            ++s;
        }
        const double dt = t * std::ldexp(1.0, -s);
        Mat4 A{};
        Mat4 term{};
        Mat4 sum{};
        for (int a = 0; a < 4; ++a) {
            term[a][a] = 1.0;
            sum[a][a] = 1.0;
            for (int b = 0; b < 4; ++b) A[a][b] = Q[a][b] * dt;
        }
        for (int k = 1; k <= 14; ++k) {
            term = mat4Mul(term, A);
            const double invK = 1.0 / static_cast<double>(k);
            double maxEntry = 0.0;
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    term[a][b] *= invK;
                    sum[a][b] += term[a][b];
                    maxEntry = std::max(maxEntry, std::abs(term[a][b]));
                }
            }
            if (maxEntry < 1e-17) break;
        }
        for (int i = 0; i < s; ++i) {
            sum = mat4Mul(sum, sum);
        }
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                P[a][b] = (sum[a][b] > 0.0) ? sum[a][b] : 0.0;
            }
        }
    }

    CladePartition resolveClade(const ChalAlignment &aln, const std::string &cladeName) const {
        CladePartition cp;
        cp.name = cladeName;
        int32_t targetNode = -1;
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (nodes[i].name == cladeName) {
                targetNode = static_cast<int32_t>(i);
                break;
            }
        }

        if (targetNode < 0) {
            // Fallback: resolve ancestor/leaf name in ChalAlignment to its descendant leaf set LCA in .mod tree
            int32_t gIdx = aln.getGenomeIdx(cladeName);
            if (gIdx >= 0) {
                std::vector<int32_t> halLeaves = aln.getLeafGenomesBelow(gIdx);
                std::vector<uint8_t> wantModLeaf(leafNames.size(), 0);
                size_t wantCount = 0;
                for (int32_t hl : halLeaves) {
                    const std::string &nm = aln.genomes[static_cast<size_t>(hl)].name;
                    for (size_t s = 0; s < leafNames.size(); ++s) {
                        if (leafNames[s] == nm) {
                            wantModLeaf[s] = 1;
                            ++wantCount;
                        }
                    }
                }
                if (wantCount > 0) {
                    for (size_t u = 0; u < nodes.size(); ++u) {
                        std::vector<uint8_t> subMask(leafNames.size(), 0);
                        collectSubtreeLeaves(static_cast<int32_t>(u), subMask);
                        if (subMask == wantModLeaf) {
                            targetNode = static_cast<int32_t>(u);
                            break;
                        }
                    }
                }
            }
        }

        if (targetNode < 0) {
            throw chal_exception("Subtree node '" + cladeName + "' not found in .mod tree");
        }
        if (targetNode == rootNodeIdx) {
            throw chal_exception("Subtree '" + cladeName + "' cannot be the root of the entire tree");
        }

        cp.subtreeRootNode = targetNode;
        cp.nodeInSubtree.assign(nodes.size(), 0);
        cp.leafInSubtree.assign(leafNames.size(), 0);
        markSubtreeRec(targetNode, cp);
        return cp;
    }

    void collectSubtreeLeaves(int32_t u, std::vector<uint8_t> &mask) const {
        const TreeNode &nd = nodes[static_cast<size_t>(u)];
        if (nd.leafSlot >= 0) {
            mask[static_cast<size_t>(nd.leafSlot)] = 1;
            return;
        }
        for (int32_t c : nd.children) collectSubtreeLeaves(c, mask);
    }

    void markSubtreeRec(int32_t u, CladePartition &cp) const {
        cp.nodeInSubtree[static_cast<size_t>(u)] = 1;
        const TreeNode &nd = nodes[static_cast<size_t>(u)];
        if (nd.leafSlot >= 0) {
            cp.leafInSubtree[static_cast<size_t>(nd.leafSlot)] = 1;
        }
        for (int32_t c : nd.children) markSubtreeRec(c, cp);
    }
};

// ============================================================================
// Induced Contracted Virtual Tree (built once per IntervalRun, exact to 1e-16)
// ============================================================================
struct VNode {
    int32_t firstChild = -1; // index into VTree::childIdx
    int32_t numChildren = 0;
    int32_t leafSlot = -1; // >= 0 if leaf, -1 if internal
    double branchLen = 0.0;
    uint64_t cladeMask = 0; // bit j == 1 iff this branch belongs to clade j's subtree
    Mat4 P1{};
};

struct VTree {
    std::vector<VNode> nodes; // post-order; root is nodes.back()
    std::vector<int32_t> childIdx;

    void build(const PhyloPModel &model,
               const std::vector<uint8_t> &activeLeafMask,
               const std::vector<uint64_t> &fullNodeCladeMasks) {
        nodes.clear();
        childIdx.clear();
        const size_t nFull = model.nodes.size();

        // Count active leaves below each full tree node
        std::vector<int32_t> subCount(nFull, 0);
        for (size_t i = 0; i < nFull; ++i) {
            const TreeNode &nd = model.nodes[i];
            if (nd.leafSlot >= 0) {
                subCount[i] = activeLeafMask[static_cast<size_t>(nd.leafSlot)] ? 1 : 0;
            } else {
                int32_t s = 0;
                for (int32_t c : nd.children) s += subCount[static_cast<size_t>(c)];
                subCount[i] = s;
            }
        }
        if (subCount[static_cast<size_t>(model.rootNodeIdx)] < 2) {
            return;
        }

        // Exact stationary root-shift invariance (pi * P(t) == pi for ALL t >= 0 and ALL clade partitions):
        // while the current root has only 1 active child branch, shift virtual root down to that child!
        int32_t effRoot = model.rootNodeIdx;
        while (model.nodes[static_cast<size_t>(effRoot)].leafSlot < 0) {
            int32_t onlyActiveChild = -1;
            int activeChildren = 0;
            for (int32_t c : model.nodes[static_cast<size_t>(effRoot)].children) {
                if (subCount[static_cast<size_t>(c)] > 0) {
                    onlyActiveChild = c;
                    ++activeChildren;
                }
            }
            if (activeChildren == 1) {
                effRoot = onlyActiveChild;
            } else {
                break;
            }
        }

        buildRec(model, subCount, fullNodeCladeMasks, effRoot, /*isRoot=*/true);
    }

  private:
    int32_t buildRec(const PhyloPModel &model,
                     const std::vector<int32_t> &subCount,
                     const std::vector<uint64_t> &fullNodeCladeMasks,
                     int32_t u,
                     bool isRoot) {
        const TreeNode &nd = model.nodes[static_cast<size_t>(u)];
        const uint64_t myMask = isRoot ? 0ULL : fullNodeCladeMasks[static_cast<size_t>(u)];
        const double myLen = isRoot ? 0.0 : nd.branchLen;

        if (nd.leafSlot >= 0) {
            VNode vn;
            vn.leafSlot = nd.leafSlot;
            vn.branchLen = myLen;
            vn.cladeMask = myMask;
            vn.P1 = isRoot ? Mat4{} : nd.P1;
            int32_t id = static_cast<int32_t>(nodes.size());
            nodes.push_back(vn);
            return id;
        }

        std::vector<int32_t> activeVChildren;
        activeVChildren.reserve(nd.children.size());
        for (int32_t c : nd.children) {
            if (subCount[static_cast<size_t>(c)] > 0) {
                activeVChildren.push_back(buildRec(model, subCount, fullNodeCladeMasks, c, /*isRoot=*/false));
            }
        }

        // Exact semigroup contraction: P(rho * t_u) * P(rho * t_c) == P(rho * (t_u + t_c))
        // whenever u and its single active child c belong to the EXACT SAME clade partition across all tracks!
        if (!isRoot && activeVChildren.size() == 1) {
            int32_t vcIdx = activeVChildren[0];
            if (nodes[static_cast<size_t>(vcIdx)].cladeMask == myMask) {
                nodes[static_cast<size_t>(vcIdx)].branchLen += myLen;
                model.computeProbMatrix(nodes[static_cast<size_t>(vcIdx)].branchLen,
                                        nodes[static_cast<size_t>(vcIdx)].P1);
                return vcIdx;
            }
        }

        VNode vn;
        vn.leafSlot = -1;
        vn.firstChild = static_cast<int32_t>(childIdx.size());
        vn.numChildren = static_cast<int32_t>(activeVChildren.size());
        for (int32_t vc : activeVChildren) childIdx.push_back(vc);
        vn.branchLen = myLen;
        vn.cladeMask = myMask;
        if (!isRoot) {
            vn.P1 = nd.P1;
        }
        int32_t id = static_cast<int32_t>(nodes.size());
        nodes.push_back(vn);
        return id;
    }
};

// ============================================================================
// Exact PHAST Significant-Figures & LRT Score Helpers
// ============================================================================
// Exact replica of PHAST `opt_sigfig` (`phast_optim.c`)
inline int optSigfig(double v1, double v2) {
    if (v1 == v2) return 1000000000;
    if ((v1 < 0.0 && v2 >= 0.0) || (v2 < 0.0 && v1 >= 0.0)) return 0;
    double a = std::abs(v1);
    double b = std::abs(v2);
    const double e = (a > 0.0) ? std::floor(std::log10(a)) : -300.0;
    const double scale = std::pow(10.0, e);
    a /= scale;
    b /= scale;
    int sf = 0;
    while (sf < 30) {
        const int da = static_cast<int>(std::floor(a));
        const int db = static_cast<int>(std::floor(b));
        if (da != db) break;
        if (a < 1e-30 && b < 1e-30) break;
        ++sf;
        a = (a - static_cast<double>(da)) * 10.0;
        b = (b - static_cast<double>(db)) * 10.0;
    }
    return sf;
}

inline double lrtToPhyloPScore(double altLnl, double nullLnl, bool isAccelerated) {
    double diff = altLnl - nullLnl;
    if (diff <= 0.0) {
        return 0.0;
    }
    const double stat = 2.0 * diff;
    double pval = std::erfc(std::sqrt(0.5 * stat));
    if (pval < kMinPval) {
        pval = kMinPval;
    }
    if (pval >= 1.0) {
        return 0.0;
    }
    const double mag = -std::log(pval) / kLn10;
    return isAccelerated ? -mag : mag;
}

// ============================================================================
// Per-Thread Felsenstein Pruning + Analytical 1D Newton & 2D Subtree Optimizers
// ============================================================================
struct PruningWorkspace {
    std::vector<std::array<double, 4>> L;
    std::vector<std::array<double, 4>> d1L;
    std::vector<std::array<double, 4>> d2L;
    std::vector<double> nodeLogScale;

    void ensureSize(size_t nNodes) {
        if (L.size() < nNodes) {
            L.resize(nNodes);
            d1L.resize(nNodes);
            d2L.resize(nNodes);
            nodeLogScale.resize(nNodes);
        }
    }

    // Fast null evaluation at rho = 1.0 using precomputed VNode::P1 (ZERO exp() calls!)
    double evalNullScale1(const PhyloPModel &model, const VTree &vt, const uint8_t *col) {
        const size_t n = vt.nodes.size();
        ensureSize(n);
        for (size_t i = 0; i < n; ++i) {
            const VNode &vn = vt.nodes[i];
            auto &lu = L[i];
            if (vn.leafSlot >= 0) {
                const uint8_t b = col[vn.leafSlot];
                if (b < 4) {
                    lu = {0.0, 0.0, 0.0, 0.0};
                    lu[b] = 1.0;
                } else {
                    lu = {1.0, 1.0, 1.0, 1.0};
                }
                nodeLogScale[i] = 0.0;
                continue;
            }

            double logSc = 0.0;
            lu = {1.0, 1.0, 1.0, 1.0};
            for (int32_t k = 0; k < vn.numChildren; ++k) {
                const int32_t cid = vt.childIdx[static_cast<size_t>(vn.firstChild + k)];
                const VNode &vc = vt.nodes[static_cast<size_t>(cid)];
                const auto &lc = L[static_cast<size_t>(cid)];
                logSc += nodeLogScale[static_cast<size_t>(cid)];

                for (int a = 0; a < 4; ++a) {
                    const auto &pa = vc.P1[a];
                    lu[a] *= (pa[0] * lc[0] + pa[1] * lc[1] + pa[2] * lc[2] + pa[3] * lc[3]);
                }
                const double mx = std::max(std::max(lu[0], lu[1]), std::max(lu[2], lu[3]));
                if (__builtin_expect(mx < kRescaleThreshold && mx > 0.0, 0)) {
                    for (int a = 0; a < 4; ++a) lu[a] *= kRescaleFactor;
                    logSc += kRescaleLogOffset;
                }
            }
            nodeLogScale[i] = logSc;
        }

        const auto &lr = L[n - 1];
        const double z = model.pi[0] * lr[0] + model.pi[1] * lr[1] + model.pi[2] * lr[2] + model.pi[3] * lr[3];
        return std::log(std::max(z, std::numeric_limits<double>::min())) + nodeLogScale[n - 1];
    }

    // 1D log-likelihood only (for Armijo line search trial steps)
    double eval1DLnlOnly(const PhyloPModel &model, const VTree &vt, const uint8_t *col, double rho) {
        const size_t n = vt.nodes.size();
        ensureSize(n);
        Mat4 P{};
        for (size_t i = 0; i < n; ++i) {
            const VNode &vn = vt.nodes[i];
            auto &lu = L[i];
            if (vn.leafSlot >= 0) {
                const uint8_t b = col[vn.leafSlot];
                if (b < 4) {
                    lu = {0.0, 0.0, 0.0, 0.0};
                    lu[b] = 1.0;
                } else {
                    lu = {1.0, 1.0, 1.0, 1.0};
                }
                nodeLogScale[i] = 0.0;
                continue;
            }

            double logSc = 0.0;
            lu = {1.0, 1.0, 1.0, 1.0};
            for (int32_t k = 0; k < vn.numChildren; ++k) {
                const int32_t cid = vt.childIdx[static_cast<size_t>(vn.firstChild + k)];
                const VNode &vc = vt.nodes[static_cast<size_t>(cid)];
                const auto &lc = L[static_cast<size_t>(cid)];
                logSc += nodeLogScale[static_cast<size_t>(cid)];
                model.computeProbMatrix(rho * vc.branchLen, P);
                for (int a = 0; a < 4; ++a) {
                    lu[a] *= (P[a][0] * lc[0] + P[a][1] * lc[1] + P[a][2] * lc[2] + P[a][3] * lc[3]);
                }
                const double mx = std::max(std::max(lu[0], lu[1]), std::max(lu[2], lu[3]));
                if (__builtin_expect(mx < kRescaleThreshold && mx > 0.0, 0)) {
                    for (int a = 0; a < 4; ++a) lu[a] *= kRescaleFactor;
                    logSc += kRescaleLogOffset;
                }
            }
            nodeLogScale[i] = logSc;
        }
        const auto &lr = L[n - 1];
        const double z = model.pi[0] * lr[0] + model.pi[1] * lr[1] + model.pi[2] * lr[2] + model.pi[3] * lr[3];
        return std::log(std::max(z, std::numeric_limits<double>::min())) + nodeLogScale[n - 1];
    }

    // Exact single-pass analytical 1D log-likelihood + 1st & 2nd derivatives wrt rho
    void eval1DLnlAndDerivs(const PhyloPModel &model,
                            const VTree &vt,
                            const uint8_t *col,
                            double rho,
                            double &outLnl,
                            double &outGrad,
                            double &outHess) {
        const size_t n = vt.nodes.size();
        ensureSize(n);
        Mat4 P{}, dP{}, d2P{};

        for (size_t i = 0; i < n; ++i) {
            const VNode &vn = vt.nodes[i];
            auto &lu = L[i];
            auto &du = d1L[i];
            auto &hu = d2L[i];

            if (vn.leafSlot >= 0) {
                const uint8_t b = col[vn.leafSlot];
                if (b < 4) {
                    lu = {0.0, 0.0, 0.0, 0.0};
                    lu[b] = 1.0;
                } else {
                    lu = {1.0, 1.0, 1.0, 1.0};
                }
                du = {0.0, 0.0, 0.0, 0.0};
                hu = {0.0, 0.0, 0.0, 0.0};
                nodeLogScale[i] = 0.0;
                continue;
            }

            double logSc = 0.0;
            lu = {1.0, 1.0, 1.0, 1.0};
            du = {0.0, 0.0, 0.0, 0.0};
            hu = {0.0, 0.0, 0.0, 0.0};

            for (int32_t k = 0; k < vn.numChildren; ++k) {
                const int32_t cid = vt.childIdx[static_cast<size_t>(vn.firstChild + k)];
                const VNode &vc = vt.nodes[static_cast<size_t>(cid)];
                const auto &lc = L[static_cast<size_t>(cid)];
                const auto &dc = d1L[static_cast<size_t>(cid)];
                const auto &hc = d2L[static_cast<size_t>(cid)];
                logSc += nodeLogScale[static_cast<size_t>(cid)];

                model.computeProbAndDerivs1D(rho, vc.branchLen, P, dP, d2P);

                for (int a = 0; a < 4; ++a) {
                    const double m0 = P[a][0] * lc[0] + P[a][1] * lc[1] + P[a][2] * lc[2] + P[a][3] * lc[3];
                    const double m1 = (dP[a][0] * lc[0] + dP[a][1] * lc[1] + dP[a][2] * lc[2] + dP[a][3] * lc[3]) +
                                      (P[a][0] * dc[0] + P[a][1] * dc[1] + P[a][2] * dc[2] + P[a][3] * dc[3]);
                    const double m2 = (d2P[a][0] * lc[0] + d2P[a][1] * lc[1] + d2P[a][2] * lc[2] + d2P[a][3] * lc[3]) +
                                      2.0 * (dP[a][0] * dc[0] + dP[a][1] * dc[1] + dP[a][2] * dc[2] + dP[a][3] * dc[3]) +
                                      (P[a][0] * hc[0] + P[a][1] * hc[1] + P[a][2] * hc[2] + P[a][3] * hc[3]);

                    if (k == 0) {
                        lu[a] = m0;
                        du[a] = m1;
                        hu[a] = m2;
                    } else {
                        const double a0 = lu[a];
                        const double a1 = du[a];
                        const double a2 = hu[a];
                        lu[a] = a0 * m0;
                        du[a] = a1 * m0 + a0 * m1;
                        hu[a] = a2 * m0 + 2.0 * a1 * m1 + a0 * m2;
                    }
                }

                const double mx = std::max(std::max(lu[0], lu[1]), std::max(lu[2], lu[3]));
                if (__builtin_expect(mx < kRescaleThreshold && mx > 0.0, 0)) {
                    for (int a = 0; a < 4; ++a) {
                        lu[a] *= kRescaleFactor;
                        du[a] *= kRescaleFactor;
                        hu[a] *= kRescaleFactor;
                    }
                    logSc += kRescaleLogOffset;
                }
            }
            nodeLogScale[i] = logSc;
        }

        const auto &lr = L[n - 1];
        const auto &dr = d1L[n - 1];
        const auto &hr = d2L[n - 1];
        const double z = std::max(
            model.pi[0] * lr[0] + model.pi[1] * lr[1] + model.pi[2] * lr[2] + model.pi[3] * lr[3],
            std::numeric_limits<double>::min());
        const double zp = model.pi[0] * dr[0] + model.pi[1] * dr[1] + model.pi[2] * dr[2] + model.pi[3] * dr[3];
        const double zpp = model.pi[0] * hr[0] + model.pi[1] * hr[1] + model.pi[2] * hr[2] + model.pi[3] * hr[3];

        outLnl = std::log(z) + nodeLogScale[n - 1];
        outGrad = zp / z;
        outHess = (zpp / z) - (outGrad * outGrad);
    }

    // Exact replica of PHAST `opt_newton_1d` (`OPT_LOW_PREC = 4`, lb = 0, ub = 999999999)
    void fitUniform1D(const PhyloPModel &model,
                      const VTree &vt,
                      const uint8_t *col,
                      double nullLnlAt1,
                      double &outRhoHat,
                      double &outAltLnl) {
        constexpr double lb = 0.0;
        constexpr double ub = kScaleMax;
        constexpr double epsBound = 1e-6;
        constexpr int reqSigfig = 4;

        double x = 1.0;
        double f = -nullLnlAt1; // minimize f = -lnL

        for (int iter = 0; iter < 200; ++iter) {
            double lnl = 0.0, g = 0.0, h = 0.0;
            eval1DLnlAndDerivs(model, vt, col, x, lnl, g, h);
            f = -lnl;
            const double df = -g;
            double d2f = -h;
            if (d2f < 1e-4) {
                d2f = 1.0; // exact PHAST 0x5b6bc0 non-convex curvature fallback
            }
            double dx = -df / d2f;
            if (x + dx < lb + epsBound) {
                // If gradient pushes strongly onto lb = 0.0, check exact boundary lb = 0.0 too
                if (x <= lb + epsBound * 1.01 && df > 0.0) {
                    const double lnl0 = eval1DLnlOnly(model, vt, col, 0.0);
                    if (-lnl0 <= f) {
                        x = 0.0;
                        f = -lnl0;
                    }
                    break;
                }
                dx = (lb + epsBound) - x;
            } else if (x + dx > ub - epsBound) {
                dx = (ub - epsBound) - x;
            }

            const double slope = df * dx;
            if (slope >= 0.0) {
                break;
            }

            const double denom = std::abs(dx) / std::max(1.0, std::abs(x));
            const double minLambda = (denom > 0.0) ? (1e-11 / denom) : 1.0;
            double lambda = 1.0;
            double xNew = x;
            double fNew = f;
            bool accepted = false;

            while (lambda >= minLambda) {
                const double xTry = x + lambda * dx;
                const double fTry = -eval1DLnlOnly(model, vt, col, xTry);
                if (fTry <= f + 1e-4 * lambda * slope) {
                    xNew = xTry;
                    fNew = fTry;
                    accepted = true;
                    break;
                }
                lambda *= 0.5;
            }

            if (!accepted) {
                break;
            }

            const bool xConv = (optSigfig(xNew, x) >= reqSigfig);
            const bool fConv = (optSigfig(fNew, f) >= reqSigfig);
            x = xNew;
            f = fNew;
            if (xConv && fConv) {
                break;
            }
        }

        // Final boundary polish at rho = 0.0 if converged at interior clamp 1e-6 with negative slope
        if (x <= 1.5e-6) {
            const double lnl0 = eval1DLnlOnly(model, vt, col, 0.0);
            if (lnl0 > -f) {
                x = 0.0;
                f = -lnl0;
            }
        }

        outRhoHat = x;
        outAltLnl = -f;
    }

    // 2D subtree log-likelihood + analytical gradient wrt (r_bg, r_sub)
    // cladeBit is `(1ULL << cladeIdx)` identifying edges in the target subtree
    double eval2DLnlOnly(const PhyloPModel &model,
                         const VTree &vt,
                         const uint8_t *col,
                         uint64_t cladeBit,
                         double rBg,
                         double rSub) {
        const size_t n = vt.nodes.size();
        ensureSize(n);
        Mat4 P{};
        for (size_t i = 0; i < n; ++i) {
            const VNode &vn = vt.nodes[i];
            auto &lu = L[i];
            if (vn.leafSlot >= 0) {
                const uint8_t b = col[vn.leafSlot];
                if (b < 4) {
                    lu = {0.0, 0.0, 0.0, 0.0};
                    lu[b] = 1.0;
                } else {
                    lu = {1.0, 1.0, 1.0, 1.0};
                }
                nodeLogScale[i] = 0.0;
                continue;
            }

            double logSc = 0.0;
            lu = {1.0, 1.0, 1.0, 1.0};
            for (int32_t k = 0; k < vn.numChildren; ++k) {
                const int32_t cid = vt.childIdx[static_cast<size_t>(vn.firstChild + k)];
                const VNode &vc = vt.nodes[static_cast<size_t>(cid)];
                const auto &lc = L[static_cast<size_t>(cid)];
                logSc += nodeLogScale[static_cast<size_t>(cid)];
                const double rate = ((vc.cladeMask & cladeBit) != 0ULL) ? rSub : rBg;
                model.computeProbMatrix(rate * vc.branchLen, P);
                for (int a = 0; a < 4; ++a) {
                    lu[a] *= (P[a][0] * lc[0] + P[a][1] * lc[1] + P[a][2] * lc[2] + P[a][3] * lc[3]);
                }
                const double mx = std::max(std::max(lu[0], lu[1]), std::max(lu[2], lu[3]));
                if (__builtin_expect(mx < kRescaleThreshold && mx > 0.0, 0)) {
                    for (int a = 0; a < 4; ++a) lu[a] *= kRescaleFactor;
                    logSc += kRescaleLogOffset;
                }
            }
            nodeLogScale[i] = logSc;
        }
        const auto &lr = L[n - 1];
        const double z = model.pi[0] * lr[0] + model.pi[1] * lr[1] + model.pi[2] * lr[2] + model.pi[3] * lr[3];
        return std::log(std::max(z, std::numeric_limits<double>::min())) + nodeLogScale[n - 1];
    }

    // Reuses d1L for dL/d(r_bg) and d2L for dL/d(r_sub)
    void eval2DLnlAndGrad(const PhyloPModel &model,
                          const VTree &vt,
                          const uint8_t *col,
                          uint64_t cladeBit,
                          double rBg,
                          double rSub,
                          double &outLnl,
                          double &outGradBg,
                          double &outGradSub) {
        const size_t n = vt.nodes.size();
        ensureSize(n);
        Mat4 P{}, dP{};

        for (size_t i = 0; i < n; ++i) {
            const VNode &vn = vt.nodes[i];
            auto &lu = L[i];
            auto &gBg = d1L[i];
            auto &gSub = d2L[i];

            if (vn.leafSlot >= 0) {
                const uint8_t b = col[vn.leafSlot];
                if (b < 4) {
                    lu = {0.0, 0.0, 0.0, 0.0};
                    lu[b] = 1.0;
                } else {
                    lu = {1.0, 1.0, 1.0, 1.0};
                }
                gBg = {0.0, 0.0, 0.0, 0.0};
                gSub = {0.0, 0.0, 0.0, 0.0};
                nodeLogScale[i] = 0.0;
                continue;
            }

            double logSc = 0.0;
            lu = {1.0, 1.0, 1.0, 1.0};
            gBg = {0.0, 0.0, 0.0, 0.0};
            gSub = {0.0, 0.0, 0.0, 0.0};

            for (int32_t k = 0; k < vn.numChildren; ++k) {
                const int32_t cid = vt.childIdx[static_cast<size_t>(vn.firstChild + k)];
                const VNode &vc = vt.nodes[static_cast<size_t>(cid)];
                const auto &lc = L[static_cast<size_t>(cid)];
                const auto &cBg = d1L[static_cast<size_t>(cid)];
                const auto &cSub = d2L[static_cast<size_t>(cid)];
                logSc += nodeLogScale[static_cast<size_t>(cid)];

                const bool inSub = ((vc.cladeMask & cladeBit) != 0ULL);
                const double rate = inSub ? rSub : rBg;
                model.computeProbAndDeriv1(rate, vc.branchLen, P, dP);

                for (int a = 0; a < 4; ++a) {
                    const double m0 = P[a][0] * lc[0] + P[a][1] * lc[1] + P[a][2] * lc[2] + P[a][3] * lc[3];
                    const double dEdge = dP[a][0] * lc[0] + dP[a][1] * lc[1] + dP[a][2] * lc[2] + dP[a][3] * lc[3];
                    const double pBg = P[a][0] * cBg[0] + P[a][1] * cBg[1] + P[a][2] * cBg[2] + P[a][3] * cBg[3];
                    const double pSub = P[a][0] * cSub[0] + P[a][1] * cSub[1] + P[a][2] * cSub[2] + P[a][3] * cSub[3];
                    const double mBg = inSub ? pBg : (dEdge + pBg);
                    const double mSub = inSub ? (dEdge + pSub) : pSub;

                    if (k == 0) {
                        lu[a] = m0;
                        gBg[a] = mBg;
                        gSub[a] = mSub;
                    } else {
                        const double a0 = lu[a];
                        lu[a] = a0 * m0;
                        gBg[a] = gBg[a] * m0 + a0 * mBg;
                        gSub[a] = gSub[a] * m0 + a0 * mSub;
                    }
                }

                const double mx = std::max(std::max(lu[0], lu[1]), std::max(lu[2], lu[3]));
                if (__builtin_expect(mx < kRescaleThreshold && mx > 0.0, 0)) {
                    for (int a = 0; a < 4; ++a) {
                        lu[a] *= kRescaleFactor;
                        gBg[a] *= kRescaleFactor;
                        gSub[a] *= kRescaleFactor;
                    }
                    logSc += kRescaleLogOffset;
                }
            }
            nodeLogScale[i] = logSc;
        }

        const auto &lr = L[n - 1];
        const auto &drBg = d1L[n - 1];
        const auto &drSub = d2L[n - 1];
        const double z = std::max(
            model.pi[0] * lr[0] + model.pi[1] * lr[1] + model.pi[2] * lr[2] + model.pi[3] * lr[3],
            std::numeric_limits<double>::min());
        const double zBg = model.pi[0] * drBg[0] + model.pi[1] * drBg[1] + model.pi[2] * drBg[2] + model.pi[3] * drBg[3];
        const double zSub = model.pi[0] * drSub[0] + model.pi[1] * drSub[1] + model.pi[2] * drSub[2] + model.pi[3] * drSub[3];

        outLnl = std::log(z) + nodeLogScale[n - 1];
        outGradBg = zBg / z;
        outGradSub = zSub / z;
    }

    // Box-constrained 2D Projected BFGS matching PHAST `col_init_fit_data` + `opt_bfgs`:
    //   x0 = scale_bg in [1e-6, 999999999.0]
    //   x1 = scale_sub in [0.0, 999999999.0], where r_bg = x0, r_sub = x0 * x1
    // Optimized in orthogonalized (r_bg, r_sub) coordinates (eliminating the curved x0*x1 = const valley!)
    // subject to r_bg in [1e-6, 999999999] and r_sub in [0, 999999999 * r_bg].
    double fitSubtree2DScore(const PhyloPModel &model,
                             const VTree &vt,
                             const uint8_t *col,
                             uint64_t cladeBit,
                             double rhoNull,
                             double nullSubLnl) {
        const double rInit = std::clamp(std::max(rhoNull, 0.05), kSubtreeBgMin, kScaleMax);
        double r0 = rInit;
        double r1 = rInit;
        // Also test the conserved-subtree boundary (rInit, 0.0) so conserved clades escape high-rhoNull flat plateaus
        const double lnlNeutral = eval2DLnlOnly(model, vt, col, cladeBit, rInit, rInit);
        const double lnlZeroSub = eval2DLnlOnly(model, vt, col, cladeBit, rInit, 0.0);
        if (lnlZeroSub > lnlNeutral + 1e-9) {
            r1 = 0.0;
        }

        double lnl = 0.0, g0 = 0.0, g1 = 0.0;
        eval2DLnlAndGrad(model, vt, col, cladeBit, r0, r1, lnl, g0, g1);
        double f = -lnl;
        double df0 = -g0;
        double df1 = -g1;

        // Scale-aware 2x2 positive-definite inverse Hessian approximation
        double H00 = std::max(0.25, r0 * r0);
        double H01 = 0.0;
        double H11 = std::max(0.25, r1 * r1);

        for (int iter = 0; iter < 120; ++iter) {
            const double lb0 = kSubtreeBgMin;
            const double ub0 = kScaleMax;
            const double lb1 = 0.0;
            const double ub1 = kScaleMax * r0;

            const bool bind0 = (r0 <= lb0 + 1e-12 && df0 > 0.0) || (r0 >= ub0 - 1e-6 && df0 < 0.0);
            const bool bind1 = (r1 <= lb1 + 1e-12 && df1 > 0.0) || (r1 >= ub1 - 1e-6 && df1 < 0.0);

            const double pg0 = bind0 ? 0.0 : df0;
            const double pg1 = bind1 ? 0.0 : df1;
            const double scaledGradNorm =
                std::max(std::abs(pg0) * std::max(1.0, r0), std::abs(pg1) * std::max(1.0, r1));
            if (scaledGradNorm < 1e-7) {
                break;
            }

            double d0 = 0.0, d1 = 0.0;
            if (bind0 && !bind1) {
                d0 = 0.0;
                d1 = -std::max(1e-6, H11) * pg1;
            } else if (!bind0 && bind1) {
                d0 = -std::max(1e-6, H00) * pg0;
                d1 = 0.0;
            } else {
                d0 = -(H00 * pg0 + H01 * pg1);
                d1 = -(H01 * pg0 + H11 * pg1);
            }

            double slope = pg0 * d0 + pg1 * d1;
            if (slope >= -1e-15) {
                H00 = std::max(0.25, r0 * r0);
                H01 = 0.0;
                H11 = std::max(0.25, r1 * r1);
                d0 = -H00 * pg0;
                d1 = -H11 * pg1;
                slope = pg0 * d0 + pg1 * d1;
                if (slope >= -1e-15) break;
            }

            double stepScale = 1.0;
            const double maxMove =
                std::max(std::abs(d0) / std::max(0.25, r0), std::abs(d1) / std::max(0.25, r1));
            if (maxMove > 8.0) {
                stepScale = 8.0 / maxMove;
            }

            double lambda = stepScale;
            double nr0 = r0, nr1 = r1, nf = f;
            bool accepted = false;
            for (int ls = 0; ls < 40; ++ls) {
                const double tr0 = std::clamp(r0 + lambda * d0, lb0, ub0);
                const double tr1 = std::clamp(r1 + lambda * d1, lb1, kScaleMax * tr0);
                if (tr0 == r0 && tr1 == r1) {
                    break;
                }
                const double tf = -eval2DLnlOnly(model, vt, col, cladeBit, tr0, tr1);
                const double effSlope = df0 * (tr0 - r0) + df1 * (tr1 - r1);
                if (tf <= f + 1e-4 * std::min(0.0, effSlope) && tf <= f) {
                    nr0 = tr0;
                    nr1 = tr1;
                    nf = tf;
                    accepted = true;
                    break;
                }
                lambda *= 0.5;
            }

            if (!accepted) {
                const double defH0 = std::max(0.25, r0 * r0);
                const double defH1 = std::max(0.25, r1 * r1);
                if (std::abs(H01) > 0.0 || std::abs(H00 - defH0) > 1e-9 || std::abs(H11 - defH1) > 1e-9) {
                    H00 = defH0;
                    H01 = 0.0;
                    H11 = defH1;
                    continue;
                }
                break;
            }

            const double s0 = nr0 - r0;
            const double s1 = nr1 - r1;
            const double prevF = f;

            double nLnl = 0.0, ng0 = 0.0, ng1 = 0.0;
            eval2DLnlAndGrad(model, vt, col, cladeBit, nr0, nr1, nLnl, ng0, ng1);
            nf = -nLnl;
            const double ndf0 = -ng0;
            const double ndf1 = -ng1;

            const double y0 = ndf0 - df0;
            const double y1 = ndf1 - df1;
            const double sy = s0 * y0 + s1 * y1;
            if (sy > 1e-14) {
                const double rhoB = 1.0 / sy;
                const double Hy0 = H00 * y0 + H01 * y1;
                const double Hy1 = H01 * y0 + H11 * y1;
                const double yHy = y0 * Hy0 + y1 * Hy1;
                const double coef = (1.0 + rhoB * yHy) * rhoB;
                H00 = H00 - rhoB * (s0 * Hy0 + Hy0 * s0) + coef * s0 * s0;
                H01 = H01 - rhoB * (s0 * Hy1 + Hy0 * s1) + coef * s0 * s1;
                H11 = H11 - rhoB * (s1 * Hy1 + Hy1 * s1) + coef * s1 * s1;
            }

            r0 = nr0;
            r1 = nr1;
            f = nf;
            df0 = ndf0;
            df1 = ndf1;

            const bool nBind0 = (r0 <= lb0 + 1e-12 && df0 > 0.0) || (r0 >= ub0 - 1e-6 && df0 < 0.0);
            const bool nBind1 = (r1 <= lb1 + 1e-12 && df1 > 0.0) || (r1 >= kScaleMax * r0 - 1e-6 && df1 < 0.0);
            const double npg = std::max(nBind0 ? 0.0 : std::abs(df0) * std::max(1.0, r0),
                                        nBind1 ? 0.0 : std::abs(df1) * std::max(1.0, r1));
            if (iter >= 2 && npg < 1e-4 && (prevF - f) < 1e-6) {
                break;
            }
        }

        // Exact boundary check at r1 = 0.0 (complete conservation in subtree)
        if (r1 > 0.0 && r1 < 0.05 * r0) {
            const double lnlZero = eval2DLnlOnly(model, vt, col, cladeBit, r0, 0.0);
            if (lnlZero > -f) {
                r1 = 0.0;
                f = -lnlZero;
            }
        }

        double altSubLnl = -f;
        if (altSubLnl < nullSubLnl) {
            // 1D uniform null (r0 = rhoNull, r1 = rhoNull) is inside the 2D feasible region (modulo r0 >= 1e-6)
            const double clampedNullR = std::max(rhoNull, kSubtreeBgMin);
            const double lnlAtNull = eval2DLnlOnly(model, vt, col, cladeBit, clampedNullR, rhoNull);
            if (lnlAtNull > altSubLnl) {
                altSubLnl = lnlAtNull;
                r0 = clampedNullR;
                r1 = rhoNull;
            }
        }
        const double scaleSub = r1 / std::max(r0, kSubtreeBgMin);
        return lrtToPhyloPScore(altSubLnl, nullSubLnl, /*isAccelerated=*/(scaleSub > 1.0));
    }
};

// ============================================================================
// Thread-Local Site-Pattern Hash Cache (collision-free at ANY species count)
// ============================================================================
class SitePatternCache {
  public:
    SitePatternCache(size_t numSpecies, size_t numTracks)
        : numSpecies_(numSpecies), numTracks_(numTracks), packedKeyMode_(numSpecies <= 21) {
        slots_.resize(kNumSlots);
        valArena_.resize(kNumSlots * numTracks_, 0.0);
        if (!packedKeyMode_) {
            keyArena_.resize(kNumSlots * numSpecies_, 0);
        }
    }

    void clear() {
        ++epoch_;
        if (epoch_ == 0) {
            for (auto &s : slots_) s.epoch = 0;
            epoch_ = 1;
        }
    }

    // Looks up `col[0..numSpecies-1]`. If found, copies `numTracks_` cached scores into `outScores` and returns true.
    // Otherwise returns false and sets `outSlotIdx` + `outHash` for `store(...)`.
    bool lookup(const uint8_t *col, double *outScores, size_t &outSlotIdx, uint64_t &outKey) const {
        if (packedKeyMode_) {
            uint64_t k = 1ULL;
            for (size_t i = 0; i < numSpecies_; ++i) {
                k = (k << 3) | static_cast<uint64_t>(col[i] & 7u);
            }
            outKey = k;
            const size_t idx = static_cast<size_t>((k * 0x9E3779B97F4A7C15ULL) >> (64 - kSlotBits));
            outSlotIdx = idx;
            const Slot &sl = slots_[idx];
            if (sl.epoch == epoch_ && sl.key == k) {
                std::memcpy(outScores, &valArena_[idx * numTracks_], numTracks_ * sizeof(double));
                return true;
            }
            return false;
        }

        uint64_t h = 14695981039346656037ULL;
        for (size_t i = 0; i < numSpecies_; ++i) {
            h ^= static_cast<uint64_t>(col[i]);
            h *= 1099511628211ULL;
        }
        outKey = h;
        const size_t idx = static_cast<size_t>((h ^ (h >> 32)) & (kNumSlots - 1));
        outSlotIdx = idx;
        const Slot &sl = slots_[idx];
        if (sl.epoch == epoch_ && sl.key == h &&
            std::memcmp(&keyArena_[idx * numSpecies_], col, numSpecies_) == 0) {
            std::memcpy(outScores, &valArena_[idx * numTracks_], numTracks_ * sizeof(double));
            return true;
        }
        return false;
    }

    void store(size_t slotIdx, uint64_t key, const uint8_t *col, const double *scores) {
        Slot &sl = slots_[slotIdx];
        sl.epoch = epoch_;
        sl.key = key;
        if (!packedKeyMode_) {
            std::memcpy(&keyArena_[slotIdx * numSpecies_], col, numSpecies_);
        }
        std::memcpy(&valArena_[slotIdx * numTracks_], scores, numTracks_ * sizeof(double));
    }

  private:
    static constexpr unsigned kSlotBits = 14;
    static constexpr size_t kNumSlots = (1ULL << kSlotBits); // 16,384 slots per thread

    struct Slot {
        uint64_t key = 0;
        uint32_t epoch = 0;
    };

    size_t numSpecies_ = 0;
    size_t numTracks_ = 1;
    bool packedKeyMode_ = true;
    uint32_t epoch_ = 1;
    std::vector<Slot> slots_;
    std::vector<uint8_t> keyArena_;
    std::vector<double> valArena_;
};

// ============================================================================
// Lock-Free Fixed-Precision Wiggle Score & Header Formatter
// ============================================================================
static constexpr int64_t kPow10Table[10] = {
    1LL, 10LL, 100LL, 1000LL, 10000LL, 100000LL, 1000000LL, 10000000LL, 100000000LL, 1000000000LL};

inline char *writeU64Backwards(char *endPtr, uint64_t v) {
    do {
        *--endPtr = static_cast<char>('0' + (v % 10ULL));
        v /= 10ULL;
    } while (v != 0ULL);
    return endPtr;
}

inline void appendFixedStepHeader(std::vector<char> &out,
                                  const std::string &chrom,
                                  hal_index_t start0Based,
                                  uint32_t step) {
    static constexpr char kP1[] = "fixedStep chrom=";
    static constexpr char kP2[] = " start=";
    static constexpr char kP3[] = " step=";
    out.insert(out.end(), kP1, kP1 + sizeof(kP1) - 1);
    out.insert(out.end(), chrom.begin(), chrom.end());
    out.insert(out.end(), kP2, kP2 + sizeof(kP2) - 1);
    char numBuf[32];
    char *p = writeU64Backwards(numBuf + 32, static_cast<uint64_t>(start0Based + 1));
    out.insert(out.end(), p, numBuf + 32);
    out.insert(out.end(), kP3, kP3 + sizeof(kP3) - 1);
    p = writeU64Backwards(numBuf + 32, static_cast<uint64_t>(step));
    out.insert(out.end(), p, numBuf + 32);
    out.push_back('\n');
}

inline void appendFormattedScore(std::vector<char> &out, double val, int prec) {
    if (!std::isfinite(val)) {
        val = 0.0;
    }
    if (__builtin_expect(prec >= 0 && prec <= 9, 1)) {
        const int64_t scale = kPow10Table[prec];
        int64_t scaled = std::llround(val * static_cast<double>(scale));
        char buf[32];
        char *dst = buf;
        if (scaled < 0) {
            *dst++ = '-';
            scaled = -scaled;
        }
        const uint64_t uScaled = static_cast<uint64_t>(scaled);
        const uint64_t uScale = static_cast<uint64_t>(scale);
        const uint64_t intPart = uScaled / uScale;
        uint64_t fracPart = uScaled % uScale;

        char intTmp[24];
        char *ip = writeU64Backwards(intTmp + 24, intPart);
        const size_t intLen = static_cast<size_t>((intTmp + 24) - ip);
        std::memcpy(dst, ip, intLen);
        dst += intLen;

        if (prec > 0) {
            *dst++ = '.';
            for (int d = prec - 1; d >= 0; --d) {
                dst[d] = static_cast<char>('0' + (fracPart % 10ULL));
                fracPart /= 10ULL;
            }
            dst += prec;
        }
        *dst++ = '\n';
        out.insert(out.end(), buf, dst);
        return;
    }

    char fallback[64];
    double cleanVal = (std::abs(val) < 0.5 * std::pow(10.0, -prec)) ? 0.0 : val;
    int n = std::snprintf(fallback, sizeof(fallback), "%.*f\n", prec, cleanVal);
    if (n > 0) {
        out.insert(out.end(), fallback, fallback + n);
    }
}

// ============================================================================
// Column Hit & IntervalRun Projector (with full paralog chain traversal)
// ============================================================================
struct PhyloPColHit {
    int32_t genomeIdx = -1;
    int32_t leafSlot = -1; // slot in PhyloPModel::leafNames [0..S-1]
    hal_index_t seqStartPos = 0;
    hal_index_t seqRelPos = 0;
    uint8_t rev = 0;
};

} // namespace

// ============================================================================
// ChalPhyloPBatchEngine::Impl
// ============================================================================
struct ChalPhyloPBatchEngine::Impl {
    ChalAlignment &aln;
    ChalPhyloPOptions opts;
    int32_t refGenomeIdx = -1;

    PhyloPModel model;
    bool primaryIsSubtree = false;
    std::vector<CladePartition> clades;       // [0] = opts.subtreeName if primaryIsSubtree, followed by extraSubtrees
    std::vector<uint64_t> fullNodeCladeMasks; // size = model.nodes.size()
    std::vector<uint64_t> zeroNodeCladeMasks; // size = model.nodes.size(), all 0 for fully-contracted 1D VTree

    std::vector<int32_t> genomeToLeafSlot; // size = aln.genomes.size(), -1 if not a .mod leaf
    std::vector<uint8_t> scopeMask;

    // Host-RAM-aware bounded LRU shard cache state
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

    static uint64_t detectProcessCacheBudgetBytes() {
        return detectEffectiveCacheBudgetBytes();
    }

    Impl(ChalAlignment &a, const ChalPhyloPOptions &o, int initThreads) : aln(a), opts(o) {
        refGenomeIdx = aln.getGenomeIdx(opts.refGenomeName);
        if (refGenomeIdx < 0) {
            throw chal_exception("Reference genome '" + opts.refGenomeName + "' not found in alignment");
        }

        model.loadFromFile(opts.modPath);

        if (!opts.subtreeName.empty() && !opts.extraSubtrees.empty()) {
            throw chal_exception("Specify either --subtree (single track) or --subtrees (multi-clade discovery), not both");
        }

        primaryIsSubtree = !opts.subtreeName.empty();
        if (primaryIsSubtree) {
            clades.push_back(model.resolveClade(aln, opts.subtreeName));
        }
        for (const std::string &cn : opts.extraSubtrees) {
            if (clades.size() >= 63) {
                throw chal_exception("At most 63 clades supported per single-pass --subtrees invocation");
            }
            clades.push_back(model.resolveClade(aln, cn));
        }

        fullNodeCladeMasks.assign(model.nodes.size(), 0ULL);
        zeroNodeCladeMasks.assign(model.nodes.size(), 0ULL);
        for (size_t c = 0; c < clades.size(); ++c) {
            for (size_t u = 0; u < model.nodes.size(); ++u) {
                if (clades[c].nodeInSubtree[u]) {
                    fullNodeCladeMasks[u] |= (1ULL << c);
                }
            }
        }

        const size_t nGen = aln.genomes.size();
        genomeToLeafSlot.assign(nGen, -1);
        std::vector<int32_t> spanInputs;
        spanInputs.push_back(refGenomeIdx);
        for (size_t s = 0; s < model.leafNames.size(); ++s) {
            int32_t gIdx = aln.getGenomeIdx(model.leafNames[s]);
            if (gIdx >= 0) {
                genomeToLeafSlot[static_cast<size_t>(gIdx)] = static_cast<int32_t>(s);
                spanInputs.push_back(gIdx);
            }
        }
        scopeMask = aln.getSpanningTreeMask(spanInputs);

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

        std::vector<uint8_t> targetMask(nGen, 0);
        std::vector<uint8_t> needDnaMask(nGen, 0);
        uint64_t estDna = 0;
        uint64_t estSeg = 0;
        for (size_t i = 0; i < nGen; ++i) {
            if (genomeToLeafSlot[i] >= 0) {
                targetMask[i] = 1;
                needDnaMask[i] = 1;
                estDna += (aln.genomes[i].totalSequenceLength + 1ULL) / 2ULL;
            } else if (static_cast<int32_t>(i) == refGenomeIdx) {
                needDnaMask[i] = 1;
                estDna += (aln.genomes[i].totalSequenceLength + 1ULL) / 2ULL;
            }
            if (scopeMask[i]) {
                estSeg += aln.genomes[i].topBlob.rawSize + aln.genomes[i].botBlob.rawSize;
            }
        }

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

        ensureGenomeSegs(refGenomeIdx, initThreads);
        if (genomeToLeafSlot[static_cast<size_t>(refGenomeIdx)] >= 0) {
            ensureGenomeDna(refGenomeIdx, initThreads);
        }

        if (cladeBatchedMode) {
            for (size_t i = 0; i < nGen; ++i) {
                if (spineMask[i]) {
                    ensureGenomeSegs(static_cast<int32_t>(i), initThreads);
                }
            }
            std::cerr << "[rabbit-halPhyloP] Bounded-RAM clade-batched mode: " << cladeBatches.size()
                      << " clade batches (full est " << ((estSeg + estDna) >> 30) << " GiB > budget "
                      << (totalBudget >> 30) << " GiB)\n";
        } else if (!streamingShards) {
            // Each loadGenomeTop/Bot/Dna call already parallelizes 4 MiB ZSTD blocks & updateGenomeParseInfo across all `initThreads`!
            for (size_t i = 0; i < nGen; ++i) {
                if (scopeMask[i]) {
                    ensureGenomeSegs(static_cast<int32_t>(i), initThreads);
                }
                if (genomeToLeafSlot[i] >= 0) {
                    ensureGenomeDna(static_cast<int32_t>(i), initThreads);
                }
            }
        }
    }

    void preloadCladeBatch(const CladeBatch &batch, int numThreads) const {
        const size_t nGen = aln.genomes.size();
        for (size_t i = 0; i < nGen; ++i) {
            if (batch.scopeMask[i]) {
                ensureGenomeSegs(static_cast<int32_t>(i), numThreads);
            }
            if (batch.targetMask[i] && genomeToLeafSlot[i] >= 0) {
                ensureGenomeDna(static_cast<int32_t>(i), numThreads);
            }
        }
    }

    void evictNonSpineGenomes() const {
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

    void evictStreamingCachesIfNeeded() const {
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

    // Splits one contiguous reference sequence interval `[seqStart, seqStart + seqLen)` into step-aligned
    // parallel work spans so chunk concatenation yields 100% byte-identical wiggle text with a single fixedStep header!
    void appendStepAlignedSpans(const std::string &seqName,
                                hal_index_t seqStart,
                                hal_size_t seqLen,
                                std::vector<PhyloPWorkSpan> &outSpans) const {
        if (seqLen == 0) return;
        const uint32_t st = std::max<uint32_t>(1u, opts.step);
        const hal_size_t rawChunk = static_cast<hal_size_t>(std::max<int64_t>(static_cast<int64_t>(st), opts.chunkSize));
        const hal_size_t stepAlignedChunk = ((rawChunk + st - 1ULL) / st) * st;

        hal_index_t cur = seqStart;
        hal_size_t rem = seqLen;
        bool first = true;
        while (rem > 0) {
            const hal_size_t take = std::min(rem, stepAlignedChunk);
            outSpans.push_back(PhyloPWorkSpan{seqName, cur, take, st, first});
            cur += static_cast<hal_index_t>(take);
            rem -= take;
            first = false;
        }
    }

    std::vector<PhyloPWorkSpan> buildWorkSpans() const {
        const ChalGenome &refG = aln.genomes[static_cast<size_t>(refGenomeIdx)];
        const ChalSequence *filterSeq = nullptr;
        if (!opts.refSequenceName.empty()) {
            filterSeq = refG.getSequence(opts.refSequenceName);
            if (filterSeq == nullptr) {
                throw chal_exception("Reference sequence '" + opts.refSequenceName + "' not found in genome '" +
                                     opts.refGenomeName + "'");
            }
        }

        std::vector<PhyloPWorkSpan> spans;

        // Case 1: --refBed (exact match to hal::PhyloPBed::visitLine, including BED12 exon block iteration!)
        if (!opts.refBedPath.empty()) {
            auto parseBed = [&](std::istream &is) {
                std::string line;
                size_t lineNum = 0;
                while (std::getline(is, line)) {
                    ++lineNum;
                    while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
                    size_t p = 0;
                    while (p < line.size() && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
                    if (p == line.size() || line[p] == '#') continue;
                    if (line.compare(p, 5, "track") == 0 &&
                        (p + 5 == line.size() || std::isspace(static_cast<unsigned char>(line[p + 5]))))
                        continue;
                    if (line.compare(p, 7, "browser") == 0 &&
                        (p + 7 == line.size() || std::isspace(static_cast<unsigned char>(line[p + 7]))))
                        continue;

                    std::vector<std::string> cols;
                    std::istringstream iss(line.substr(p));
                    std::string tok;
                    while (iss >> tok) cols.push_back(std::move(tok));
                    if (cols.empty()) continue;
                    if (cols.size() < 3) {
                        throw chal_exception("BED line " + std::to_string(lineNum) + " has fewer than 3 columns");
                    }

                    const ChalSequence *seq = refG.getSequence(cols[0]);
                    if (seq == nullptr) {
                        if (filterSeq == nullptr) {
                            std::cerr << "Line " << lineNum << ": sequence " << cols[0]
                                      << " not found in genome " << refG.name << "\n";
                        }
                        continue;
                    }
                    if (filterSeq != nullptr && seq != filterSeq) {
                        continue;
                    }

                    hal_index_t clipStart = (filterSeq != nullptr) ? opts.start : (opts.start - seq->startPos);
                    hal_size_t effLen = opts.length;
                    if (effLen == 0) {
                        const hal_size_t totalLim = (filterSeq != nullptr) ? filterSeq->length : refG.totalSequenceLength;
                        effLen = (static_cast<hal_size_t>(opts.start) < totalLim)
                                     ? (totalLim - static_cast<hal_size_t>(opts.start))
                                     : 0ULL;
                    }
                    hal_index_t clipEnd = clipStart + static_cast<hal_index_t>(effLen);
                    if (clipEnd > static_cast<hal_index_t>(seq->length)) {
                        clipEnd = static_cast<hal_index_t>(seq->length);
                    }
                    if (clipStart < 0) clipStart = 0;
                    if (clipStart >= clipEnd) continue;

                    const hal_index_t bedStart = static_cast<hal_index_t>(std::stoll(cols[1]));
                    const hal_index_t bedEnd = static_cast<hal_index_t>(std::stoll(cols[2]));

                    if (cols.size() <= 9) {
                        if (bedEnd <= bedStart || bedEnd > static_cast<hal_index_t>(seq->length)) {
                            std::cerr << "Line " << lineNum << ": BED coordinates invalid\n";
                            continue;
                        }
                        const hal_index_t s = std::max(bedStart, clipStart);
                        const hal_index_t e = std::min(bedEnd, clipEnd);
                        if (e > s) {
                            appendStepAlignedSpans(seq->name, s, static_cast<hal_size_t>(e - s), spans);
                        }
                    } else {
                        if (cols.size() < 12) {
                            throw chal_exception("BED line " + std::to_string(lineNum) + " has 10-11 columns (expected <=9 or BED12)");
                        }
                        const int64_t bCount = std::stoll(cols[9]);
                        std::vector<std::string> szStrs = splitChar(cols[10], ',');
                        std::vector<std::string> stStrs = splitChar(cols[11], ',');
                        std::vector<hal_index_t> bSizes, bStarts;
                        for (const auto &x : szStrs) {
                            if (!x.empty()) bSizes.push_back(static_cast<hal_index_t>(std::stoll(x)));
                        }
                        for (const auto &x : stStrs) {
                            if (!x.empty()) bStarts.push_back(static_cast<hal_index_t>(std::stoll(x)));
                        }
                        if (bCount < 0 || static_cast<size_t>(bCount) != bSizes.size() ||
                            static_cast<size_t>(bCount) != bStarts.size()) {
                            throw chal_exception("BED12 block count mismatch on line " + std::to_string(lineNum));
                        }
                        for (size_t b = 0; b < static_cast<size_t>(bCount); ++b) {
                            const hal_index_t absS = bedStart + bStarts[b];
                            const hal_index_t absE = absS + bSizes[b];
                            if (bSizes[b] <= 0 || absE > static_cast<hal_index_t>(seq->length)) {
                                std::cerr << "Line " << lineNum << ", block " << b << ": BED coordinates invalid\n";
                                continue;
                            }
                            const hal_index_t s = std::max(absS, clipStart);
                            const hal_index_t e = std::min(absE, clipEnd);
                            if (e > s) {
                                appendStepAlignedSpans(seq->name, s, static_cast<hal_size_t>(e - s), spans);
                            }
                        }
                    }
                }
            };

            if (opts.refBedPath == "stdin" || opts.refBedPath == "-") {
                parseBed(std::cin);
            } else {
                std::ifstream ifs(opts.refBedPath);
                if (!ifs) {
                    throw chal_exception("Cannot open --refBed file: " + opts.refBedPath);
                }
                parseBed(ifs);
            }
            return spans;
        }

        // Case 2: --refSequence without --refBed
        if (filterSeq != nullptr) {
            if (opts.start < 0) {
                throw chal_exception("--start must be >= 0");
            }
            hal_size_t effLen = opts.length;
            if (effLen == 0) {
                effLen = (static_cast<hal_size_t>(opts.start) < filterSeq->length)
                             ? (filterSeq->length - static_cast<hal_size_t>(opts.start))
                             : 0ULL;
            }
            if (static_cast<hal_size_t>(opts.start) + effLen > filterSeq->length) {
                throw chal_exception("Specified range [" + std::to_string(opts.start) + ", " +
                                     std::to_string(static_cast<hal_size_t>(opts.start) + effLen) +
                                     ") is out of range on sequence " + filterSeq->name + " of length " +
                                     std::to_string(filterSeq->length));
            }
            appendStepAlignedSpans(filterSeq->name, opts.start, effLen, spans);
            return spans;
        }

        // Case 3: Genome-wide (or genome-coordinate [start, start + length))
        if (opts.start < 0) {
            throw chal_exception("--start must be >= 0");
        }
        hal_size_t gLen = opts.length;
        if (gLen == 0) {
            gLen = (static_cast<hal_size_t>(opts.start) < refG.totalSequenceLength)
                       ? (refG.totalSequenceLength - static_cast<hal_size_t>(opts.start))
                       : 0ULL;
        }
        if (static_cast<hal_size_t>(opts.start) + gLen > refG.totalSequenceLength) {
            throw chal_exception("Specified genome range out of bounds on genome " + refG.name);
        }

        const hal_index_t gStart = opts.start;
        const hal_index_t gEnd = opts.start + static_cast<hal_index_t>(gLen);
        for (const ChalSequence &sq : refG.sequences) {
            if (sq.length == 0) continue;
            const hal_index_t sqStart = sq.startPos;
            const hal_index_t sqEnd = sq.startPos + static_cast<hal_index_t>(sq.length);
            const hal_index_t s = std::max(gStart, sqStart);
            const hal_index_t e = std::min(gEnd, sqEnd);
            if (e > s) {
                appendStepAlignedSpans(sq.name, s - sqStart, static_cast<hal_size_t>(e - s), spans);
            }
        }
        return spans;
    }

    // Per-thread IntervalRun walker across scopeMask WITH paralog traversal (noDupes = false)
    class PhyloPRunWalker {
      public:
        const Impl &ctx;
        const std::vector<uint8_t> &activeScopeMask;
        std::vector<PhyloPColHit> hits;

        explicit PhyloPRunWalker(const Impl &c, const std::vector<uint8_t> *scopeOverride = nullptr)
            : ctx(c), activeScopeMask(scopeOverride != nullptr ? *scopeOverride : c.scopeMask) {
            hits.reserve(ctx.model.leafNames.size() * 2 + 4);
        }

        uint32_t extractRun(int32_t startGIdx, hal_index_t startGPos, hal_index_t maxLen) {
            hits.clear();
            runLen_ = maxLen;
            ctx.ensureGenomeSegs(startGIdx);
            const ChalGenome &rg = ctx.aln.genomes[static_cast<size_t>(startGIdx)];

            if (rg.numTopSegs > 0) {
                const hal_index_t tIdx = rg.findTopSegAtSite(startGPos);
                boundByTop(rg, tIdx, startGPos, false);
                recordHit(startGIdx, startGPos, false);
                updateParent(startGIdx, tIdx, startGPos, false);
                updateNextTopDup(startGIdx, tIdx, startGPos, false);
                updateParseDown(startGIdx, tIdx, startGPos, false);
            } else {
                const hal_index_t bIdx = rg.findBotSegAtSite(startGPos);
                boundByBot(rg, bIdx, startGPos, false);
                recordHit(startGIdx, startGPos, false);
                for (uint32_t c = 0; c < rg.botNumChildren; ++c) {
                    updateChild(startGIdx, bIdx, startGPos, false, c);
                }
            }
            return static_cast<uint32_t>(runLen_);
        }

      private:
        hal_index_t runLen_ = 1;

        inline void boundByTop(const ChalGenome &g, hal_index_t tIdx, hal_index_t pos, bool rev) {
            const hal_index_t s = g.topStart[static_cast<size_t>(tIdx)];
            const hal_index_t e = g.topStart[static_cast<size_t>(tIdx) + 1];
            const hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
            if (rem < runLen_) runLen_ = rem;
        }

        inline void boundByBot(const ChalGenome &g, hal_index_t bIdx, hal_index_t pos, bool rev) {
            const hal_index_t s = g.botStart[static_cast<size_t>(bIdx)];
            const hal_index_t e = g.botStart[static_cast<size_t>(bIdx) + 1];
            const hal_index_t rem = rev ? (pos - s + 1) : (e - pos);
            if (rem < runLen_) runLen_ = rem;
        }

        inline void recordHit(int32_t gIdx, hal_index_t gPos, bool rev) {
            const int32_t slot = ctx.genomeToLeafSlot[static_cast<size_t>(gIdx)];
            if (slot < 0) return;
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            const ChalSequence *seq = g.getSequenceBySite(gPos);
            if (seq == nullptr) return;
            hits.push_back(PhyloPColHit{
                gIdx, slot, seq->startPos, gPos - seq->startPos, static_cast<uint8_t>(rev ? 1 : 0)});
        }

        void updateParent(int32_t gIdx, hal_index_t tIdx, hal_index_t tPos, bool tRev) {
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            const hal_index_t pBotIdx = g.topParent[static_cast<size_t>(tIdx)];
            if (pBotIdx == NULL_INDEX || g.parentGenomeIdx < 0) return;
            const int32_t pGIdx = g.parentGenomeIdx;
            if (!activeScopeMask[static_cast<size_t>(pGIdx)]) return;

            ctx.ensureGenomeSegs(pGIdx);
            const ChalGenome &pg = ctx.aln.genomes[static_cast<size_t>(pGIdx)];
            const hal_index_t tStart = g.topStart[static_cast<size_t>(tIdx)];
            const hal_index_t tEnd = g.topStart[static_cast<size_t>(tIdx) + 1];
            const hal_index_t startOff = tRev ? (tEnd - 1 - tPos) : (tPos - tStart);

            const bool edgeRev = g.topParentRev[static_cast<size_t>(tIdx)] != 0;
            const bool pRev = tRev ^ edgeRev;
            const hal_index_t pStart = pg.botStart[static_cast<size_t>(pBotIdx)];
            const hal_index_t pEnd = pg.botStart[static_cast<size_t>(pBotIdx) + 1];
            const hal_index_t pPos = pRev ? (pEnd - 1 - startOff) : (pStart + startOff);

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
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            const int32_t cGIdx = g.childGenomeIdxs[childSlot];
            if (!activeScopeMask[static_cast<size_t>(cGIdx)]) return;
            const hal_index_t cTopIdx = g.botChildIndex(bIdx, childSlot);
            if (cTopIdx == NULL_INDEX) return;

            ctx.ensureGenomeSegs(cGIdx);
            const ChalGenome &cg = ctx.aln.genomes[static_cast<size_t>(cGIdx)];
            const hal_index_t bStart = g.botStart[static_cast<size_t>(bIdx)];
            const hal_index_t bEnd = g.botStart[static_cast<size_t>(bIdx) + 1];
            const hal_index_t startOff = bRev ? (bEnd - 1 - bPos) : (bPos - bStart);

            const bool edgeRev = g.botChildReversed(bIdx, childSlot);
            const bool cRev = bRev ^ edgeRev;
            const hal_index_t cStart = cg.topStart[static_cast<size_t>(cTopIdx)];
            const hal_index_t cEnd = cg.topStart[static_cast<size_t>(cTopIdx) + 1];
            const hal_index_t cPos = cRev ? (cEnd - 1 - startOff) : (cStart + startOff);

            boundByTop(cg, cTopIdx, cPos, cRev);
            recordHit(cGIdx, cPos, cRev);
            updateNextTopDup(cGIdx, cTopIdx, cPos, cRev);
            updateParseDown(cGIdx, cTopIdx, cPos, cRev);
        }

        void updateNextTopDup(int32_t gIdx, hal_index_t firstTopIdx, hal_index_t firstPos, bool firstRev) {
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            if (g.parentGenomeIdx < 0 || !activeScopeMask[static_cast<size_t>(g.parentGenomeIdx)]) return;
            if (g.topNextParalogy[static_cast<size_t>(firstTopIdx)] == NULL_INDEX) return;

            hal_index_t curIdx = firstTopIdx;
            hal_index_t curPos = firstPos;
            bool curRev = firstRev;
            do {
                const hal_index_t dupIdx = g.topNextParalogy[static_cast<size_t>(curIdx)];
                const hal_index_t curStart = g.topStart[static_cast<size_t>(curIdx)];
                const hal_index_t curEnd = g.topStart[static_cast<size_t>(curIdx) + 1];
                const hal_index_t startOff = curRev ? (curEnd - 1 - curPos) : (curPos - curStart);

                const bool curParRev = g.topParentRev[static_cast<size_t>(curIdx)] != 0;
                const bool dupParRev = g.topParentRev[static_cast<size_t>(dupIdx)] != 0;
                const bool dupRev = curRev ^ (curParRev != dupParRev);

                const hal_index_t dupStart = g.topStart[static_cast<size_t>(dupIdx)];
                const hal_index_t dupEnd = g.topStart[static_cast<size_t>(dupIdx) + 1];
                const hal_index_t dupPos = dupRev ? (dupEnd - 1 - startOff) : (dupStart + startOff);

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
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            hal_index_t tIdx = g.botTopParse[static_cast<size_t>(bIdx)];
            if (tIdx == NULL_INDEX) return;
            while (pos >= g.topStart[static_cast<size_t>(tIdx) + 1]) ++tIdx;
            boundByTop(g, tIdx, pos, rev);
            updateParent(gIdx, tIdx, pos, rev);
            updateNextTopDup(gIdx, tIdx, pos, rev);
        }

        void updateParseDown(int32_t gIdx, hal_index_t tIdx, hal_index_t pos, bool rev) {
            const ChalGenome &g = ctx.aln.genomes[static_cast<size_t>(gIdx)];
            hal_index_t bIdx = g.topBottomParse[static_cast<size_t>(tIdx)];
            if (bIdx == NULL_INDEX) return;
            while (pos >= g.botStart[static_cast<size_t>(bIdx) + 1]) ++bIdx;
            boundByBot(g, bIdx, pos, rev);
            for (uint32_t c = 0; c < g.botNumChildren; ++c) {
                updateChild(gIdx, bIdx, pos, rev, c);
            }
        }
    };

    void evaluateSpanToWiggle(const PhyloPWorkSpan &span,
                              std::vector<char> &outPrimaryWig,
                              std::vector<std::vector<char>> *outExtraSubtreeWigs) const {
        outPrimaryWig.clear();
        const size_t nExtra = opts.extraSubtrees.size();
        if (outExtraSubtreeWigs != nullptr) {
            if (outExtraSubtreeWigs->size() != nExtra) {
                outExtraSubtreeWigs->resize(nExtra);
            }
            for (size_t k = 0; k < nExtra; ++k) {
                (*outExtraSubtreeWigs)[k].clear();
            }
        }
        if (span.length == 0) return;

        const ChalGenome &refG = aln.genomes[static_cast<size_t>(refGenomeIdx)];
        const ChalSequence *refSeq = refG.getSequence(span.refSeqName);
        if (refSeq == nullptr) {
            throw chal_exception("Reference sequence '" + span.refSeqName + "' not found");
        }

        const uint32_t step = std::max<uint32_t>(1u, span.step);
        const size_t estSites = static_cast<size_t>((span.length + step - 1ULL) / step);
        const size_t estBytes = estSites * static_cast<size_t>(opts.prec + 5) + 96;
        outPrimaryWig.reserve(estBytes);
        if (outExtraSubtreeWigs != nullptr) {
            for (size_t k = 0; k < nExtra; ++k) {
                (*outExtraSubtreeWigs)[k].reserve(estBytes);
            }
        }

        if (span.emitFixedStepHeader) {
            appendFixedStepHeader(outPrimaryWig, span.refSeqName, span.start, step);
            if (outExtraSubtreeWigs != nullptr) {
                for (size_t k = 0; k < nExtra; ++k) {
                    appendFixedStepHeader((*outExtraSubtreeWigs)[k], span.refSeqName, span.start, step);
                }
            }
        }

        const size_t S = model.leafNames.size();
        const size_t nTracks = 1 + nExtra;

        PhyloPRunWalker walker(*this);
        PruningWorkspace ws;
        VTree vtree1D;
        VTree vtree2D;
        SitePatternCache cache(S, nTracks);

        std::vector<uint8_t> runLeafMask(S, 0);
        std::vector<uint8_t> col(S, 4);
        std::vector<double> scores(nTracks, 0.0);

        const hal_index_t spanEnd = span.start + static_cast<hal_index_t>(span.length);
        hal_index_t curSeqPos = span.start;
        hal_index_t nextSteppedPos = span.start;

        while (curSeqPos < spanEnd && nextSteppedPos < spanEnd) {
            // Jump directly to nextSteppedPos when step > runLen!
            if (curSeqPos < nextSteppedPos) {
                curSeqPos = nextSteppedPos;
            }
            const hal_index_t gPos = refSeq->startPos + curSeqPos;
            const uint32_t rl = walker.extractRun(refGenomeIdx, gPos, spanEnd - curSeqPos);
            const hal_index_t runEnd = curSeqPos + static_cast<hal_index_t>(rl);

            // Ensure DNA is loaded for all hit genomes in this IntervalRun & determine active leaf set
            std::fill(runLeafMask.begin(), runLeafMask.end(), 0);
            size_t distinctRunLeaves = 0;
            for (const PhyloPColHit &h : walker.hits) {
                ensureGenomeDna(h.genomeIdx);
                const size_t sl = static_cast<size_t>(h.leafSlot);
                if (!runLeafMask[sl]) {
                    runLeafMask[sl] = 1;
                    ++distinctRunLeaves;
                }
            }

            const size_t minNeededLeaves = primaryIsSubtree ? 3u : 2u;
            if (distinctRunLeaves < minNeededLeaves) {
                while (nextSteppedPos < runEnd) {
                    appendFormattedScore(outPrimaryWig, 0.0, opts.prec);
                    if (outExtraSubtreeWigs != nullptr) {
                        for (size_t k = 0; k < nExtra; ++k) {
                            appendFormattedScore((*outExtraSubtreeWigs)[k], 0.0, opts.prec);
                        }
                    }
                    nextSteppedPos += static_cast<hal_index_t>(step);
                }
                curSeqPos = runEnd;
                continue;
            }

            // Build induced contracted virtual tree ONCE for this entire IntervalRun!
            // Always use fully-contracted vtree1D for 1D CONACC & 1D null fit so primary CONACC scores are
            // 100% IEEE-754 bit-identical regardless of whether --subtrees is omitted or has N clades.
            vtree1D.build(model, runLeafMask, zeroNodeCladeMasks);
            if (!clades.empty()) {
                vtree2D.build(model, runLeafMask, fullNodeCladeMasks);
            }

            while (nextSteppedPos < runEnd) {
                const hal_index_t off = nextSteppedPos - curSeqPos;

                // Construct leaf base column with exact halPhyloP paralog duplication masking
                std::fill(col.begin(), col.end(), 5u); // 5 = UNSEEN ('*')
                bool hardMasked = false;

                for (const PhyloPColHit &h : walker.hits) {
                    const size_t sl = static_cast<size_t>(h.leafSlot);
                    const ChalGenome &hg = aln.genomes[static_cast<size_t>(h.genomeIdx)];
                    const hal_index_t hRel = (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                    const char rawC = dnaUnpackBase(hg.dnaPacked.data(), h.seqStartPos + hRel);
                    const uint8_t bCode = asciiToBaseCode(rawC, h.rev != 0);

                    if (col[sl] == 5u) {
                        col[sl] = bCode;
                    } else {
                        // Paralogous duplicate hit in species `sl`
                        if (opts.dupType == PhyloPDupType::AMBIGUOUS && col[sl] == bCode) {
                            continue;
                        }
                        if (opts.dupMask == PhyloPDupMask::HARD) {
                            hardMasked = true;
                            break;
                        }
                        col[sl] = 4u; // SOFT mask species `sl` to 'N'
                    }
                }

                if (hardMasked) {
                    appendFormattedScore(outPrimaryWig, 0.0, opts.prec);
                    if (outExtraSubtreeWigs != nullptr) {
                        for (size_t k = 0; k < nExtra; ++k) {
                            appendFormattedScore((*outExtraSubtreeWigs)[k], 0.0, opts.prec);
                        }
                    }
                    nextSteppedPos += static_cast<hal_index_t>(step);
                    continue;
                }

                size_t nObs = 0;
                uint8_t firstBase = 4u;
                bool isMonomorphic = true;
                for (size_t s = 0; s < S; ++s) {
                    if (col[s] >= 4u) {
                        col[s] = 4u;
                    } else {
                        if (nObs == 0) {
                            firstBase = col[s];
                        } else if (col[s] != firstBase) {
                            isMonomorphic = false;
                        }
                        ++nObs;
                    }
                }

                if (nObs < minNeededLeaves) {
                    appendFormattedScore(outPrimaryWig, 0.0, opts.prec);
                    if (outExtraSubtreeWigs != nullptr) {
                        for (size_t k = 0; k < nExtra; ++k) {
                            appendFormattedScore((*outExtraSubtreeWigs)[k], 0.0, opts.prec);
                        }
                    }
                    nextSteppedPos += static_cast<hal_index_t>(step);
                    continue;
                }

                size_t cacheSlot = 0;
                uint64_t cacheKey = 0;
                if (!cache.lookup(col.data(), scores.data(), cacheSlot, cacheKey)) {
                    // 1D uniform-scale fit (shared by CONACC AND as the null hypothesis for ALL subtree clades!)
                    const double null1DLnl = ws.evalNullScale1(model, vtree1D, col.data());
                    double rho1DHat = 0.0;
                    double alt1DLnl = null1DLnl;
                    if (model.isReversible && isMonomorphic) {
                        rho1DHat = 0.0;
                        alt1DLnl = model.logPi[firstBase];
                    } else {
                        ws.fitUniform1D(model, vtree1D, col.data(), null1DLnl, rho1DHat, alt1DLnl);
                    }

                    if (!primaryIsSubtree) {
                        scores[0] = lrtToPhyloPScore(alt1DLnl, null1DLnl, /*isAccelerated=*/(rho1DHat > 1.0));
                        if (nExtra > 0) {
                            const double nullSubLnl =
                                (model.isReversible && isMonomorphic)
                                    ? alt1DLnl
                                    : ws.eval1DLnlOnly(model, vtree2D, col.data(), rho1DHat);
                            for (size_t k = 0; k < nExtra; ++k) {
                                scores[1 + k] =
                                    evalCladeTrack(k, col.data(), nObs, isMonomorphic, rho1DHat, nullSubLnl, vtree2D, ws);
                            }
                        }
                    } else {
                        const double nullSubLnl =
                            (model.isReversible && isMonomorphic)
                                ? alt1DLnl
                                : ws.eval1DLnlOnly(model, vtree2D, col.data(), rho1DHat);
                        scores[0] =
                            evalCladeTrack(0, col.data(), nObs, isMonomorphic, rho1DHat, nullSubLnl, vtree2D, ws);
                    }

                    cache.store(cacheSlot, cacheKey, col.data(), scores.data());
                }

                appendFormattedScore(outPrimaryWig, scores[0], opts.prec);
                if (outExtraSubtreeWigs != nullptr) {
                    for (size_t k = 0; k < nExtra; ++k) {
                        appendFormattedScore((*outExtraSubtreeWigs)[k], scores[1 + k], opts.prec);
                    }
                }
                nextSteppedPos += static_cast<hal_index_t>(step);
            }

            curSeqPos = runEnd;
        }
    }

    inline double evalCladeTrack(size_t cladeIdx,
                                 const uint8_t *col,
                                 size_t nObsTotal,
                                 bool isMonomorphic,
                                 double rho1DHat,
                                 double alt1DLnl,
                                 const VTree &vtree,
                                 PruningWorkspace &ws) const {
        if (nObsTotal < 3) return 0.0;
        if (model.isReversible && isMonomorphic) {
            // Exact theorem: 1D null already attains global maximum ln(pi[b]) across all branch lengths >= 0!
            return 0.0;
        }
        const CladePartition &cp = clades[cladeIdx];
        const size_t S = model.leafNames.size();
        size_t nSub = 0;
        size_t nSup = 0;
        for (size_t s = 0; s < S; ++s) {
            if (col[s] < 4u) {
                if (cp.leafInSubtree[s]) ++nSub;
                else ++nSup;
            }
        }
        // Exact PHAST `col_has_data_sub` identifiability condition
        if (nSub < 1 || nSup < 1 || (nSub + nSup) < 3) {
            return 0.0;
        }
        return ws.fitSubtree2DScore(model, vtree, col, (1ULL << cladeIdx), rho1DHat, alt1DLnl);
    }

    void evaluateSpansWaveCladeBatched(const PhyloPWorkSpan *spans,
                                       size_t count,
                                       int numThreads,
                                       bool compressGzip,
                                       std::vector<std::vector<char>> &outRawPrimary,
                                       std::vector<std::vector<uint8_t>> &outGzPrimary,
                                       std::vector<std::vector<std::vector<char>>> *outRawExtra,
                                       std::vector<std::vector<std::vector<uint8_t>>> *outGzExtra) const {
        if (count == 0) return;
        const size_t S = model.leafNames.size();
        const size_t nExtra = opts.extraSubtrees.size();
        const size_t nTracks = 1 + nExtra;
        const size_t minNeededLeaves = primaryIsSubtree ? 3u : 2u;
        const ChalGenome &refG = aln.genomes[static_cast<size_t>(refGenomeIdx)];
        const int useT = std::max(1, numThreads);

        // Pre-resolve sequences & site counts per span
        std::vector<const ChalSequence *> spanSeqs(count, nullptr);
        std::vector<size_t> spanSiteCounts(count, 0);
        for (size_t i = 0; i < count; ++i) {
            if (spans[i].length == 0) continue;
            const ChalSequence *sq = refG.getSequence(spans[i].refSeqName);
            if (sq == nullptr) {
                throw chal_exception("Reference sequence '" + spans[i].refSeqName + "' not found");
            }
            spanSeqs[i] = sq;
            const uint32_t st = std::max<uint32_t>(1u, spans[i].step);
            spanSiteCounts[i] = static_cast<size_t>((spans[i].length + st - 1ULL) / st);
        }

        // Group spans into sub-windows capped at ~2 GiB dense column matrix (5.9 Mbp for 363 birds -> 1 pass!)
        const size_t maxWinBytes = 2ULL << 30;
        const size_t maxWinSites = std::max<size_t>(1, maxWinBytes / std::max<size_t>(1, S));

        size_t swBeg = 0;
        while (swBeg < count) {
            size_t swEnd = swBeg;
            size_t totalSubSites = 0;
            while (swEnd < count) {
                const size_t addS = spanSiteCounts[swEnd];
                if (swEnd > swBeg && totalSubSites + addS > maxWinSites) {
                    break;
                }
                totalSubSites += addS;
                ++swEnd;
            }
            const size_t swCnt = swEnd - swBeg;
            std::vector<size_t> spanSiteOff(swCnt, 0);
            size_t curOff = 0;
            for (size_t li = 0; li < swCnt; ++li) {
                spanSiteOff[li] = curOff;
                curOff += spanSiteCounts[swBeg + li];
            }

            // Dense column matrix: 0..3 = A/C/G/T, 4 = N (present), 5 = UNSEEN
            std::vector<uint8_t> colMat(totalSubSites * S, 5u);
            std::vector<uint8_t> hardMasked(totalSubSites, 0u);

            const int walkT = std::max(1, std::min(useT, static_cast<int>(swCnt)));
            bool workerErr = false;
            std::string workerErrMsg;

            // Phase 1: Clade-partitioned HAL projection (each clade batch fits cleanly under cgroup RAM!)
            for (size_t kb = 0; kb < cladeBatches.size(); ++kb) {
                const CladeBatch &batch = cladeBatches[kb];
                preloadCladeBatch(batch, useT);

#pragma omp parallel num_threads(walkT) if (walkT > 1)
                {
                    PhyloPRunWalker walker(*this, &batch.scopeMask);
#pragma omp for schedule(dynamic, 1)
                    for (size_t li = 0; li < swCnt; ++li) {
                        if (workerErr) continue;
                        const PhyloPWorkSpan &sp = spans[swBeg + li];
                        if (sp.length == 0) continue;
                        try {
                            const ChalSequence *refSeq = spanSeqs[swBeg + li];
                            const uint32_t step = std::max<uint32_t>(1u, sp.step);
                            const hal_index_t spanEnd = sp.start + static_cast<hal_index_t>(sp.length);
                            const size_t baseSiteIdx = spanSiteOff[li];
                            hal_index_t curSeqPos = sp.start;
                            hal_index_t nextSteppedPos = sp.start;
                            size_t stepCounter = 0;

                            while (curSeqPos < spanEnd && nextSteppedPos < spanEnd) {
                                if (curSeqPos < nextSteppedPos) {
                                    curSeqPos = nextSteppedPos;
                                }
                                const hal_index_t gPos = refSeq->startPos + curSeqPos;
                                const uint32_t rl = walker.extractRun(refGenomeIdx, gPos, spanEnd - curSeqPos);
                                const hal_index_t runEnd = curSeqPos + static_cast<hal_index_t>(rl);

                                while (nextSteppedPos < runEnd) {
                                    const size_t siteIdx = baseSiteIdx + stepCounter;
                                    if (!hardMasked[siteIdx]) {
                                        const hal_index_t off = nextSteppedPos - curSeqPos;
                                        uint8_t *row = colMat.data() + siteIdx * S;
                                        for (const PhyloPColHit &h : walker.hits) {
                                            const size_t gi = static_cast<size_t>(h.genomeIdx);
                                            if (!batch.targetMask[gi]) continue;
                                            const size_t sl = static_cast<size_t>(h.leafSlot);
                                            const ChalGenome &hg = aln.genomes[gi];
                                            const hal_index_t hRel =
                                                (h.rev != 0) ? (h.seqRelPos - off) : (h.seqRelPos + off);
                                            const char rawC = dnaUnpackBase(hg.dnaPacked.data(), h.seqStartPos + hRel);
                                            const uint8_t bCode = asciiToBaseCode(rawC, h.rev != 0);

                                            if (row[sl] == 5u) {
                                                row[sl] = bCode;
                                            } else {
                                                if (opts.dupType == PhyloPDupType::AMBIGUOUS && row[sl] == bCode) {
                                                    continue;
                                                }
                                                if (opts.dupMask == PhyloPDupMask::HARD) {
                                                    hardMasked[siteIdx] = 1u;
                                                    break;
                                                }
                                                row[sl] = 4u;
                                            }
                                        }
                                    }
                                    nextSteppedPos += static_cast<hal_index_t>(step);
                                    ++stepCounter;
                                }
                                curSeqPos = runEnd;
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
                evictNonSpineGenomes();
                if (workerErr) {
                    throw chal_exception(workerErrMsg);
                }
            }

            // Phase 2: Exact parallel Felsenstein pruning + 1D/2D LRT on dense column matrix (zero shards resident!)
#pragma omp parallel num_threads(walkT) if (walkT > 1)
            {
                PruningWorkspace ws;
                VTree vtree1D;
                VTree vtree2D;
                SitePatternCache cache(S, nTracks);
                std::vector<uint8_t> runLeafMask(S, 0);
                std::vector<uint8_t> prevLeafMask(S, 255);
                std::vector<uint8_t> col(S, 4);
                std::vector<double> scores(nTracks, 0.0);
                std::vector<std::vector<char>> localExtras(nExtra);

#pragma omp for schedule(dynamic, 1)
                for (size_t li = 0; li < swCnt; ++li) {
                    if (workerErr) continue;
                    const size_t giSpan = swBeg + li;
                    const PhyloPWorkSpan &sp = spans[giSpan];
                    try {
                        std::vector<char> &outPrimaryWig = outRawPrimary[giSpan];
                        outPrimaryWig.clear();
                        for (size_t k = 0; k < nExtra; ++k) {
                            localExtras[k].clear();
                        }
                        if (sp.length == 0) {
                            if (compressGzip) {
                                outGzPrimary[giSpan].clear();
                                if (outGzExtra != nullptr) {
                                    for (size_t k = 0; k < nExtra; ++k) (*outGzExtra)[k][giSpan].clear();
                                }
                            } else if (outRawExtra != nullptr) {
                                for (size_t k = 0; k < nExtra; ++k) (*outRawExtra)[k][giSpan].clear();
                            }
                            continue;
                        }

                        const uint32_t step = std::max<uint32_t>(1u, sp.step);
                        const size_t nSites = spanSiteCounts[giSpan];
                        const size_t estBytes = nSites * static_cast<size_t>(opts.prec + 5) + 96;
                        outPrimaryWig.reserve(estBytes);
                        for (size_t k = 0; k < nExtra; ++k) {
                            localExtras[k].reserve(estBytes);
                        }
                        if (sp.emitFixedStepHeader) {
                            appendFixedStepHeader(outPrimaryWig, sp.refSeqName, sp.start, step);
                            for (size_t k = 0; k < nExtra; ++k) {
                                appendFixedStepHeader(localExtras[k], sp.refSeqName, sp.start, step);
                            }
                        }

                        const size_t baseSiteIdx = spanSiteOff[li];
                        bool haveVTree = false;

                        for (size_t si = 0; si < nSites; ++si) {
                            const size_t siteIdx = baseSiteIdx + si;
                            if (hardMasked[siteIdx]) {
                                appendFormattedScore(outPrimaryWig, 0.0, opts.prec);
                                for (size_t k = 0; k < nExtra; ++k) {
                                    appendFormattedScore(localExtras[k], 0.0, opts.prec);
                                }
                                continue;
                            }

                            const uint8_t *rawRow = colMat.data() + siteIdx * S;
                            size_t distinctRunLeaves = 0;
                            size_t nObs = 0;
                            uint8_t firstBase = 4u;
                            bool isMonomorphic = true;
                            for (size_t s = 0; s < S; ++s) {
                                const uint8_t v = rawRow[s];
                                if (v <= 4u) {
                                    runLeafMask[s] = 1u;
                                    ++distinctRunLeaves;
                                } else {
                                    runLeafMask[s] = 0u;
                                }
                                if (v < 4u) {
                                    col[s] = v;
                                    if (nObs == 0) {
                                        firstBase = v;
                                    } else if (v != firstBase) {
                                        isMonomorphic = false;
                                    }
                                    ++nObs;
                                } else {
                                    col[s] = 4u;
                                }
                            }

                            if (distinctRunLeaves < minNeededLeaves || nObs < minNeededLeaves) {
                                appendFormattedScore(outPrimaryWig, 0.0, opts.prec);
                                for (size_t k = 0; k < nExtra; ++k) {
                                    appendFormattedScore(localExtras[k], 0.0, opts.prec);
                                }
                                continue;
                            }

                            if (!haveVTree || std::memcmp(runLeafMask.data(), prevLeafMask.data(), S) != 0) {
                                vtree1D.build(model, runLeafMask, zeroNodeCladeMasks);
                                if (!clades.empty()) {
                                    vtree2D.build(model, runLeafMask, fullNodeCladeMasks);
                                }
                                std::memcpy(prevLeafMask.data(), runLeafMask.data(), S);
                                haveVTree = true;
                            }

                            size_t cacheSlot = 0;
                            uint64_t cacheKey = 0;
                            if (!cache.lookup(col.data(), scores.data(), cacheSlot, cacheKey)) {
                                const double null1DLnl = ws.evalNullScale1(model, vtree1D, col.data());
                                double rho1DHat = 0.0;
                                double alt1DLnl = null1DLnl;
                                if (model.isReversible && isMonomorphic) {
                                    rho1DHat = 0.0;
                                    alt1DLnl = model.logPi[firstBase];
                                } else {
                                    ws.fitUniform1D(model, vtree1D, col.data(), null1DLnl, rho1DHat, alt1DLnl);
                                }

                                if (!primaryIsSubtree) {
                                    scores[0] = lrtToPhyloPScore(alt1DLnl, null1DLnl, /*isAccelerated=*/(rho1DHat > 1.0));
                                    if (nExtra > 0) {
                                        const double nullSubLnl =
                                            (model.isReversible && isMonomorphic)
                                                ? alt1DLnl
                                                : ws.eval1DLnlOnly(model, vtree2D, col.data(), rho1DHat);
                                        for (size_t k = 0; k < nExtra; ++k) {
                                            scores[1 + k] = evalCladeTrack(
                                                k, col.data(), nObs, isMonomorphic, rho1DHat, nullSubLnl, vtree2D, ws);
                                        }
                                    }
                                } else {
                                    const double nullSubLnl =
                                        (model.isReversible && isMonomorphic)
                                            ? alt1DLnl
                                            : ws.eval1DLnlOnly(model, vtree2D, col.data(), rho1DHat);
                                    scores[0] = evalCladeTrack(
                                        0, col.data(), nObs, isMonomorphic, rho1DHat, nullSubLnl, vtree2D, ws);
                                }
                                cache.store(cacheSlot, cacheKey, col.data(), scores.data());
                            }

                            appendFormattedScore(outPrimaryWig, scores[0], opts.prec);
                            for (size_t k = 0; k < nExtra; ++k) {
                                appendFormattedScore(localExtras[k], scores[1 + k], opts.prec);
                            }
                        }

                        if (compressGzip) {
                            ChalPhyloPBatchEngine::compressGzipMember(
                                outPrimaryWig.data(), outPrimaryWig.size(), outGzPrimary[giSpan]);
                            std::vector<char>().swap(outPrimaryWig);
                            if (outGzExtra != nullptr) {
                                for (size_t k = 0; k < nExtra; ++k) {
                                    ChalPhyloPBatchEngine::compressGzipMember(
                                        localExtras[k].data(), localExtras[k].size(), (*outGzExtra)[k][giSpan]);
                                }
                            }
                        } else if (outRawExtra != nullptr) {
                            for (size_t k = 0; k < nExtra; ++k) {
                                (*outRawExtra)[k][giSpan].swap(localExtras[k]);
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
            if (workerErr) {
                throw chal_exception(workerErrMsg);
            }
            swBeg = swEnd;
        }
    }
};

// ============================================================================
// ChalPhyloPBatchEngine Public Interface & Single-Node Driver
// ============================================================================
ChalPhyloPBatchEngine::ChalPhyloPBatchEngine(ChalAlignment &aln, const ChalPhyloPOptions &opts, int initThreads)
    : impl_(new Impl(aln, opts, initThreads)) {}

ChalPhyloPBatchEngine::~ChalPhyloPBatchEngine() {
    delete impl_;
    impl_ = nullptr;
}

std::vector<PhyloPWorkSpan> ChalPhyloPBatchEngine::buildWorkSpans() const {
    return impl_->buildWorkSpans();
}

void ChalPhyloPBatchEngine::evaluateSpanToWiggle(const PhyloPWorkSpan &span,
                                                 std::vector<char> &outPrimaryWig,
                                                 std::vector<std::vector<char>> *outExtraSubtreeWigs) const {
    impl_->evaluateSpanToWiggle(span, outPrimaryWig, outExtraSubtreeWigs);
}

void ChalPhyloPBatchEngine::compressGzipMember(const char *src, size_t len, std::vector<uint8_t> &outGz) {
    compressBgzfBlocks(src, len, 6, outGz);
}

void ChalPhyloPBatchEngine::appendBgzfEofBlock(std::vector<uint8_t> &outGz) {
    chal::appendBgzfEofBlock(outGz);
}

bool ChalPhyloPBatchEngine::isStreamingMode() const {
    return impl_->streamingShards;
}

bool ChalPhyloPBatchEngine::isCladeBatchedMode() const {
    return impl_->cladeBatchedMode;
}

void ChalPhyloPBatchEngine::evaluateSpansWaveCladeBatched(
    const PhyloPWorkSpan *spans,
    size_t count,
    int numThreads,
    bool compressGzip,
    std::vector<std::vector<char>> &outRawPrimary,
    std::vector<std::vector<uint8_t>> &outGzPrimary,
    std::vector<std::vector<std::vector<char>>> *outRawExtra,
    std::vector<std::vector<std::vector<uint8_t>>> *outGzExtra) const {
    impl_->evaluateSpansWaveCladeBatched(
        spans, count, numThreads, compressGzip, outRawPrimary, outGzPrimary, outRawExtra, outGzExtra);
}

void ChalPhyloPBatchEngine::evictStreamingCachesIfNeeded() const {
    impl_->evictStreamingCachesIfNeeded();
}

size_t ChalPhyloPBatchEngine::numExtraSubtrees() const {
    return impl_->opts.extraSubtrees.size();
}

const std::string &ChalPhyloPBatchEngine::extraSubtreeName(size_t i) const {
    return impl_->opts.extraSubtrees.at(i);
}

namespace {

static bool endsWithGz(const std::string &s) {
    return s.size() >= 3 && s.compare(s.size() - 3, 3, ".gz") == 0;
}

static std::string sanitizeCladeFilename(const std::string &name) {
    std::string out;
    out.reserve(name.size());
    for (unsigned char c : name) {
        if (std::isalnum(c) || c == '.' || c == '_' || c == '-') out.push_back(static_cast<char>(c));
        else out.push_back('_');
    }
    return out.empty() ? "subtree" : out;
}

} // namespace

void runChalPhyloP(ChalAlignment &aln, const ChalPhyloPOptions &opts) {
    const int useT = std::max(1, opts.numThreads);
    ChalPhyloPBatchEngine engine(aln, opts, useT);
    const std::vector<PhyloPWorkSpan> spans = engine.buildWorkSpans();
    const size_t nSpans = spans.size();
    const size_t nExtra = engine.numExtraSubtrees();

    const bool toStdout = (opts.outWigglePath == "stdout" || opts.outWigglePath == "-");
    const bool isGzip = !toStdout && endsWithGz(opts.outWigglePath);

    std::ofstream primaryOfs;
    if (!toStdout && !opts.outWigglePath.empty()) {
        primaryOfs.open(opts.outWigglePath, std::ios::out | std::ios::binary | std::ios::trunc);
        if (!primaryOfs) {
            throw chal_exception("Cannot open output wiggle file: " + opts.outWigglePath);
        }
    }

    std::vector<std::ofstream> extraOfs(nExtra);
    if (nExtra > 0) {
        fs::create_directories(opts.outSubtreeDir);
        const std::string ext = isGzip ? ".wig.gz" : ".wig";
        for (size_t k = 0; k < nExtra; ++k) {
            fs::path p = fs::path(opts.outSubtreeDir) / (sanitizeCladeFilename(engine.extraSubtreeName(k)) + ext);
            extraOfs[k].open(p, std::ios::out | std::ios::binary | std::ios::trunc);
            if (!extraOfs[k]) {
                throw chal_exception("Cannot open output subtree wiggle file: " + p.string());
            }
        }
    }

    // Wave-pipelined OpenMP evaluation: bounds intermediate wiggle memory & triggers LRU shard eviction between waves
    const size_t waveSize = std::max<size_t>(1, static_cast<size_t>(useT) * 2);
    std::vector<std::vector<char>> rawPrimaryWave(waveSize);
    std::vector<std::vector<uint8_t>> gzPrimaryWave(isGzip ? waveSize : 0);
    std::vector<std::vector<std::vector<char>>> rawExtraWave(
        nExtra, std::vector<std::vector<char>>(waveSize));
    std::vector<std::vector<std::vector<uint8_t>>> gzExtraWave(
        isGzip ? nExtra : 0, std::vector<std::vector<uint8_t>>(isGzip ? waveSize : 0));

    bool workerErr = false;
    std::string workerErrMsg;

    for (size_t wBase = 0; wBase < nSpans; wBase += waveSize) {
        const size_t wCnt = std::min(waveSize, nSpans - wBase);
        const int waveT = std::max(1, std::min(useT, static_cast<int>(wCnt)));

        if (engine.isCladeBatchedMode()) {
            engine.evaluateSpansWaveCladeBatched(
                &spans[wBase],
                wCnt,
                useT,
                isGzip,
                rawPrimaryWave,
                gzPrimaryWave,
                nExtra > 0 ? &rawExtraWave : nullptr,
                (nExtra > 0 && isGzip) ? &gzExtraWave : nullptr);
        } else {
#pragma omp parallel num_threads(waveT) if (waveT > 1)
        {
            std::vector<std::vector<char>> localExtras(nExtra);
#pragma omp for schedule(dynamic, 1)
            for (size_t loc = 0; loc < wCnt; ++loc) {
                if (workerErr) continue;
                try {
                    engine.evaluateSpanToWiggle(
                        spans[wBase + loc], rawPrimaryWave[loc], nExtra > 0 ? &localExtras : nullptr);
                    if (isGzip) {
                        ChalPhyloPBatchEngine::compressGzipMember(
                            rawPrimaryWave[loc].data(), rawPrimaryWave[loc].size(), gzPrimaryWave[loc]);
                        std::vector<char>().swap(rawPrimaryWave[loc]);
                        for (size_t k = 0; k < nExtra; ++k) {
                            ChalPhyloPBatchEngine::compressGzipMember(
                                localExtras[k].data(), localExtras[k].size(), gzExtraWave[k][loc]);
                        }
                    } else {
                        for (size_t k = 0; k < nExtra; ++k) {
                            rawExtraWave[k][loc].swap(localExtras[k]);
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

        if (workerErr) {
            throw chal_exception(workerErrMsg);
        }
        }

        for (size_t loc = 0; loc < wCnt; ++loc) {
            if (toStdout) {
                if (!rawPrimaryWave[loc].empty()) {
                    std::cout.write(rawPrimaryWave[loc].data(),
                                    static_cast<std::streamsize>(rawPrimaryWave[loc].size()));
                }
                rawPrimaryWave[loc].clear();
            } else if (!opts.outWigglePath.empty()) {
                if (isGzip) {
                    if (!gzPrimaryWave[loc].empty()) {
                        primaryOfs.write(reinterpret_cast<const char *>(gzPrimaryWave[loc].data()),
                                         static_cast<std::streamsize>(gzPrimaryWave[loc].size()));
                    }
                    gzPrimaryWave[loc].clear();
                } else {
                    if (!rawPrimaryWave[loc].empty()) {
                        primaryOfs.write(rawPrimaryWave[loc].data(),
                                         static_cast<std::streamsize>(rawPrimaryWave[loc].size()));
                    }
                    rawPrimaryWave[loc].clear();
                }
            }

            for (size_t k = 0; k < nExtra; ++k) {
                if (isGzip) {
                    if (!gzExtraWave[k][loc].empty()) {
                        extraOfs[k].write(reinterpret_cast<const char *>(gzExtraWave[k][loc].data()),
                                          static_cast<std::streamsize>(gzExtraWave[k][loc].size()));
                    }
                    gzExtraWave[k][loc].clear();
                } else {
                    if (!rawExtraWave[k][loc].empty()) {
                        extraOfs[k].write(rawExtraWave[k][loc].data(),
                                          static_cast<std::streamsize>(rawExtraWave[k][loc].size()));
                    }
                    rawExtraWave[k][loc].clear();
                }
            }
        }

        if (engine.isStreamingMode()) {
            engine.evictStreamingCachesIfNeeded();
        }
    }

    if (isGzip) {
        std::vector<uint8_t> eofBlk;
        ChalPhyloPBatchEngine::appendBgzfEofBlock(eofBlk);
        if (!opts.outWigglePath.empty()) {
            primaryOfs.write(reinterpret_cast<const char *>(eofBlk.data()),
                             static_cast<std::streamsize>(eofBlk.size()));
        }
        for (size_t k = 0; k < nExtra; ++k) {
            extraOfs[k].write(reinterpret_cast<const char *>(eofBlk.data()),
                              static_cast<std::streamsize>(eofBlk.size()));
        }
    }

    if (toStdout) {
        std::cout.flush();
    } else if (!opts.outWigglePath.empty()) {
        primaryOfs.flush();
        if (!primaryOfs) {
            throw chal_exception("Short write on output wiggle file: " + opts.outWigglePath);
        }
    }
    for (size_t k = 0; k < nExtra; ++k) {
        extraOfs[k].flush();
        if (!extraOfs[k]) {
            throw chal_exception("Short write on output subtree wiggle file");
        }
    }
}

} // namespace chal
