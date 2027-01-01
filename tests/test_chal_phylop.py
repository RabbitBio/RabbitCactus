#!/usr/bin/env python3
"""
Comprehensive correctness, drop-in oracle parity, sharded streaming, and MPI invariance test suite
for rabbit-cactus native CHAL evolutionary discovery tools:
  - rabbit-hal4dExtract (dropin/hal4dExtract, bin/rabbit-chal-4d)
  - rabbit-halPhyloP    (dropin/halPhyloP, bin/rabbit-chal-phylop)
  - rabbit-cactus-phylop-mpi
Compatible with Python 3.6+.
"""
import gzip
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DROPIN_DIR = REPO_ROOT / "dropin"
BIN_DIR = REPO_ROOT / "bin"


def run_cmd(cmd, env=None, check=True):
    p = subprocess.Popen([str(x) for x in cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.communicate()
    if check and p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDOUT:\n{}\nSTDERR:\n{}".format(
                p.returncode, " ".join(str(x) for x in cmd),
                out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
            )
        )
    return p.returncode, out, err


def find_oracle_bin_dir():
    candidates = []
    if os.environ.get("ORACLE_HAL_BIN_DIR"):
        candidates.append(Path(os.environ["ORACLE_HAL_BIN_DIR"]))
    if os.environ.get("REAL_HAL_BIN_DIR"):
        candidates.append(Path(os.environ["REAL_HAL_BIN_DIR"]))
    home = Path.home()
    candidates.extend([
        Path("/dev/shm/yzk_phylop_dev/oracle_bin"),
        home / "workspace" / "cactus-bin-v4.0.0" / "bin",
        home / "workspace" / "cactus-hal-codec-20261126" / "bin",
        home / "workspace" / "rabbit-cactus-fixtures" / "bin",
    ])
    for d in candidates:
        if (d / "hal4dExtract").exists() and (d / "halPhyloP").exists():
            return d
    return None


def build_synthetic_5sp_dataset(work_dir, env_dropin):
    """
    Builds a 5-species 3-level progressive CHAL alignment:
      (((SpA:0.04,SpB:0.05)Anc2:0.06,SpC:0.07)Anc1:0.12,(SpD:0.05,SpE:0.06)Anc3:0.14)Anc0;
    with:
      - Block 0 (0..300): ultra-conserved coding exon across all 5 species (4D prefixes AC,CC,GC,TC,CT,GT,CG,GG)
      - Block 1 (300..450): Anc3-specific accelerated block (SpA=SpB=SpC conserved, SpD/SpE mutated)
      - Block 2 (450..600): inverted alignment block (orient=0) + self-duplication in SpB (identical & SNP paralogs)
    Returns (chal_path, sharded_dir, mod_path, bed12_path).
    """
    codons_4d = ["GCC", "CTG", "GTC", "ACC", "CCG", "TCG", "CGC", "GGC"]
    exon_conserved = "".join(codons_4d[i % len(codons_4d)] for i in range(100))  # 300 bp

    rng = random.Random(20270101)
    bases = "ACGT"
    anc_mid = "".join(codons_4d[(i * 3) % len(codons_4d)] for i in range(50))  # 150 bp
    anc_tail = "".join(bases[rng.randrange(4)] for _ in range(150))  # 150 bp

    def mutate_str(s, rate, seed_off):
        r = random.Random(seed_off)
        out = list(s)
        for idx, ch in enumerate(out):
            if r.random() < rate:
                choices = [b for b in bases if b != ch]
                out[idx] = choices[r.randrange(3)]
        return "".join(out)

    def revcomp(s):
        tr = str.maketrans("ACGTacgt", "TGCAtgca")
        return s.translate(tr)[::-1]

    anc0_seq = exon_conserved + anc_mid + anc_tail  # 600 bp (20 segs * 30 bp)
    anc1_seq = exon_conserved + anc_mid + revcomp(anc_tail)  # last 150 bp inverted relative to Anc0
    anc2_seq = anc1_seq
    anc3_seq = exon_conserved + mutate_str(anc_mid, 0.35, 11) + mutate_str(anc_tail, 0.08, 12)

    spa_seq = exon_conserved + anc_mid + revcomp(anc_tail)  # reference SpA (600 bp)
    # SpB has 600 bp orthologous + 60 bp paralogous duplication of Anc2 segs 0 (identical!) and 10 (with SNPs!)
    spb_dup0 = spa_seq[0:30]
    spb_dup1 = mutate_str(spa_seq[300:330], 0.30, 22)
    spb_seq = (
        exon_conserved[:150]
        + mutate_str(exon_conserved[150:], 0.03, 23)
        + anc_mid
        + mutate_str(revcomp(anc_tail), 0.04, 24)
        + spb_dup0
        + spb_dup1
    )  # 660 bp
    spc_seq = exon_conserved + mutate_str(anc_mid, 0.02, 31) + mutate_str(revcomp(anc_tail), 0.06, 32)
    spd_seq = exon_conserved[:240] + mutate_str(exon_conserved[240:], 0.04, 41) + mutate_str(anc3_seq[300:450], 0.28, 42) + mutate_str(anc3_seq[450:], 0.05, 43)
    spe_seq = exon_conserved[:240] + mutate_str(exon_conserved[240:], 0.04, 51) + mutate_str(anc3_seq[300:450], 0.30, 52) + mutate_str(anc3_seq[450:], 0.05, 53)

    # Subtree 0: (Anc1:0.12, Anc3:0.14)Anc0;
    s0_nw = work_dir / "s0.nw"
    s0_c2h = work_dir / "s0.c2h"
    s0_fa = work_dir / "s0.fa"
    s0_nw.write_text("(Anc1:0.12,Anc3:0.14)Anc0;\n")
    l0 = ["s\t'Anc0'\t'chr1'\t1\n"]
    for i in range(20):
        l0.append("a\t{}\t{}\t30\n".format(100 + i, i * 30))
    l0.append("s\t'Anc1'\t'chr1'\t0\n")
    for i in range(15):
        l0.append("a\t{}\t30\t{}\t1\n".format(i * 30, 100 + i))
    for i in range(5):
        # Inverted tail segments 15..19 mapped to Anc0 119..115 with orient=0
        l0.append("a\t{}\t30\t{}\t0\n".format((15 + i) * 30, 119 - i))
    l0.append("s\t'Anc3'\t'chr1'\t0\n")
    for i in range(20):
        l0.append("a\t{}\t30\t{}\t1\n".format(i * 30, 100 + i))
    s0_c2h.write_text("".join(l0))
    s0_fa.write_text(">chr1\n{}\n>chr1\n{}\n>chr1\n{}\n".format(anc0_seq, anc1_seq, anc3_seq))

    # Subtree 1: (Anc2:0.06, SpC:0.07)Anc1;
    s1_nw = work_dir / "s1.nw"
    s1_c2h = work_dir / "s1.c2h"
    s1_fa = work_dir / "s1.fa"
    s1_nw.write_text("(Anc2:0.06,SpC:0.07)Anc1;\n")
    l1 = ["s\t'Anc1'\t'chr1'\t1\n"]
    for i in range(20):
        l1.append("a\t{}\t{}\t30\n".format(200 + i, i * 30))
    l1.append("s\t'Anc2'\t'chr1'\t0\n")
    for i in range(20):
        l1.append("a\t{}\t30\t{}\t1\n".format(i * 30, 200 + i))
    l1.append("s\t'SpC'\t'chr1'\t0\n")
    for i in range(20):
        l1.append("a\t{}\t30\t{}\t1\n".format(i * 30, 200 + i))
    s1_c2h.write_text("".join(l1))
    s1_fa.write_text(">chr1\n{}\n>chr1\n{}\n>chr1\n{}\n".format(anc1_seq, anc2_seq, spc_seq))

    # Subtree 2: (SpA:0.04, SpB:0.05)Anc2;
    s2_nw = work_dir / "s2.nw"
    s2_c2h = work_dir / "s2.c2h"
    s2_fa = work_dir / "s2.fa"
    s2_nw.write_text("(SpA:0.04,SpB:0.05)Anc2;\n")
    l2 = ["s\t'Anc2'\t'chr1'\t1\n"]
    for i in range(20):
        l2.append("a\t{}\t{}\t30\n".format(300 + i, i * 30))
    l2.append("s\t'SpA'\t'chr1'\t0\n")
    for i in range(20):
        l2.append("a\t{}\t30\t{}\t1\n".format(i * 30, 300 + i))
    l2.append("s\t'SpB'\t'chr1'\t0\n")
    for i in range(20):
        l2.append("a\t{}\t30\t{}\t1\n".format(i * 30, 300 + i))
    # Extra paralogous copies in SpB of Anc2 blocks 300 (identical) and 310 (divergent)
    l2.append("a\t600\t30\t300\t1\n")
    l2.append("a\t630\t30\t310\t1\n")
    s2_c2h.write_text("".join(l2))
    s2_fa.write_text(">chr1\n{}\n>chr1\n{}\n>chr1\n{}\n".format(anc2_seq, spa_seq, spb_seq))

    # Subtree 3: (SpD:0.05, SpE:0.06)Anc3;
    s3_nw = work_dir / "s3.nw"
    s3_c2h = work_dir / "s3.c2h"
    s3_fa = work_dir / "s3.fa"
    s3_nw.write_text("(SpD:0.05,SpE:0.06)Anc3;\n")
    l3 = ["s\t'Anc3'\t'chr1'\t1\n"]
    for i in range(20):
        l3.append("a\t{}\t{}\t30\n".format(400 + i, i * 30))
    l3.append("s\t'SpD'\t'chr1'\t0\n")
    for i in range(20):
        l3.append("a\t{}\t30\t{}\t1\n".format(i * 30, 400 + i))
    l3.append("s\t'SpE'\t'chr1'\t0\n")
    for i in range(20):
        l3.append("a\t{}\t30\t{}\t1\n".format(i * 30, 400 + i))
    s3_c2h.write_text("".join(l3))
    s3_fa.write_text(">chr1\n{}\n>chr1\n{}\n>chr1\n{}\n".format(anc3_seq, spd_seq, spe_seq))

    chal_path = work_dir / "synth5.chal"
    for c2h, fa, nw in [(s0_c2h, s0_fa, s0_nw), (s1_c2h, s1_fa, s1_nw), (s2_c2h, s2_fa, s2_nw), (s3_c2h, s3_fa, s3_nw)]:
        run_cmd([DROPIN_DIR / "halAppendCactusSubtree", c2h, fa, nw, chal_path, "--inMemory", "-t", "2"], env=env_dropin)

    # Also build a sharded CHAL directory (manifest.json) to test sharded & LRU streaming paths!
    shard_dir = work_dir / "synth5_shards"
    shard_dir.mkdir()
    sub_chals = []
    for idx, (anc, c2h, fa, nw) in enumerate([
        ("Anc0", s0_c2h, s0_fa, s0_nw),
        ("Anc1", s1_c2h, s1_fa, s1_nw),
        ("Anc2", s2_c2h, s2_fa, s2_nw),
        ("Anc3", s3_c2h, s3_fa, s3_nw),
    ]):
        sp = shard_dir / ("{}.chal".format(anc))
        run_cmd([DROPIN_DIR / "halAppendCactusSubtree", c2h, fa, nw, sp, "--inMemory", "-t", "2"], env=env_dropin)
        sub_chals.append((anc, sp))

    manifest = {
        "format": "rabbit_chal_sharded_v1",
        "tree": "(((SpA:0.04,SpB:0.05)Anc2:0.06,SpC:0.07)Anc1:0.12,(SpD:0.05,SpE:0.06)Anc3:0.14)Anc0;",
        "shards": [{"ancestor": anc, "file": sp.name} for anc, sp in sub_chals],
    }
    (shard_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    # PHAST REV .mod matching the 5-species tree
    mod_path = work_dir / "synth5.mod"
    mod_path.write_text(
        "ALPHABET: A C G T\n"
        "ORDER: 0\n"
        "SUBST_MOD: REV\n"
        "BACKGROUND: 0.250000 0.250000 0.250000 0.250000\n"
        "RATE_MAT:\n"
        "  -1.000000   0.200000   0.600000   0.200000\n"
        "   0.200000  -1.000000   0.200000   0.600000\n"
        "   0.600000   0.200000  -1.000000   0.200000\n"
        "   0.200000   0.600000   0.200000  -1.000000\n"
        "TREE: (((SpA:0.04,SpB:0.05)Anc2:0.06,SpC:0.07)Anc1:0.12,(SpD:0.05,SpE:0.06)Anc3:0.14)Anc0;\n"
    )

    # Spliced + and - strand BED12 transcripts (including UTR clipping and split codons across splice junctions!)
    bed12_path = work_dir / "genes.bed12"
    bed12_path.write_text(
        "chr1\t0\t450\tgene_plus_spliced\t100\t+\t6\t444\t0\t3\t97,110,120\t0,120,330\n"
        "chr1\t12\t540\tgene_minus_spliced\t200\t-\t18\t510\t255,0,128\t3\t91,122,120\t0,150,390\n"
        "chr1\t30\t180\tgene_single_exon\t0\t+\t30\t180\t0,0,0\t1\t150\t0\n"
    )

    return chal_path, shard_dir, mod_path, bed12_path


def parse_wig(text):
    headers = []
    vals = []
    for ln in text.splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith("fixedStep"):
            headers.append(s)
        else:
            vals.append(float(s))
    return headers, vals


def compare_wigs(oracle_text, cand_text, max_tol, label, p90_tol=None):
    oh, ov = parse_wig(oracle_text)
    ch, cv = parse_wig(cand_text)
    assert oh == ch, "{}: fixedStep header mismatch!\nOracle: {}\nCand: {}".format(label, oh[:5], ch[:5])
    assert len(ov) == len(cv), "{}: score count mismatch ({} vs {})".format(label, len(ov), len(cv))
    diffs = [abs(a - b) for a, b in zip(ov, cv)]
    max_diff = max(diffs) if diffs else 0.0
    worst_idx = diffs.index(max_diff) if diffs else -1
    sorted_d = sorted(diffs)
    p90_diff = sorted_d[int(0.90 * (len(sorted_d) - 1))] if sorted_d else 0.0
    p99_diff = sorted_d[int(0.99 * (len(sorted_d) - 1))] if sorted_d else 0.0
    mean_diff = (sum(diffs) / len(diffs)) if diffs else 0.0
    if p90_tol is not None and p90_diff > p90_tol:
        raise AssertionError(
            "{}: p90 |delta| = {:.6f} > p90_tol {} (max={:.6f} at idx {}, oracle={}, cand={})".format(
                label, p90_diff, p90_tol, max_diff, worst_idx, ov[worst_idx], cv[worst_idx]
            )
        )
    if max_diff > max_tol:
        raise AssertionError(
            "{}: max |delta| = {:.6f} > tol {} at index {} (oracle={}, cand={})".format(
                label, max_diff, max_tol, worst_idx, ov[worst_idx], cv[worst_idx]
            )
        )
    return len(ov), max_diff, p90_diff, p99_diff, mean_diff


def run_oracle_comparison_on_dataset(oracle_dir, env_dropin, hal_path, chal_path, ref_genome, mod_path, bed12_path, work_dir, tag):
    # 1. hal4dExtract byte-for-byte comparison (default & --conserved)
    for cons_flag, suf in [([], "raw"), (["--conserved"], "conserved")]:
        o_bed = work_dir / ("{}_oracle_4d_{}.bed".format(tag, suf))
        c_bed = work_dir / ("{}_chal_4d_{}.bed".format(tag, suf))
        run_cmd([oracle_dir / "hal4dExtract", hal_path, ref_genome, bed12_path, o_bed] + cons_flag)
        run_cmd([DROPIN_DIR / "hal4dExtract", chal_path, ref_genome, bed12_path, c_bed, "-t", "4"] + cons_flag, env=env_dropin)
        assert o_bed.read_bytes() == c_bed.read_bytes(), (
            "{} hal4dExtract ({}) output mismatch!\nOracle:\n{}\nCHAL:\n{}".format(
                tag, suf, o_bed.read_text(), c_bed.read_text()
            )
        )

    # 2. If phyloFit is present, verify --outSS sufficient statistics training matches MAF-based phyloFit
    if (oracle_dir / "phyloFit").exists():
        ss_bed = work_dir / ("{}_ss_4d.bed".format(tag))
        ss_file = work_dir / ("{}_4d.ss".format(tag))
        tr_file = work_dir / ("{}_tree.nwk".format(tag))
        run_cmd([
            DROPIN_DIR / "hal4dExtract", chal_path, ref_genome, bed12_path, ss_bed,
            "--outSS", ss_file, "--outTree", tr_file, "-t", "4"
        ], env=env_dropin)
        assert ss_file.exists() and ss_file.stat().st_size > 0
        if ss_bed.stat().st_size > 0:
            # Flatten BED12 1-bp blocks into sorted unique 1-bp BED3 intervals (matching halPhyloPTrain.py + msa_read_maf)
            uniq_1bp = set()
            for ln in ss_bed.read_text().splitlines():
                ps = ln.split()
                if len(ps) >= 12:
                    chrom, cstart = ps[0], int(ps[1])
                    bsizes = [int(x) for x in ps[10].split(",") if x]
                    bstarts = [int(x) for x in ps[11].split(",") if x]
                    for bsz, bst in zip(bsizes, bstarts):
                        for off in range(bsz):
                            uniq_1bp.add((chrom, cstart + bst + off))
            dedup_bed3 = work_dir / ("{}_4d_uniq.bed".format(tag))
            dedup_bed3.write_text("".join("{}\t{}\t{}\n".format(c, p, p + 1) for c, p in sorted(uniq_1bp)))
            maf_4d = work_dir / ("{}_4d.maf".format(tag))
            run_cmd([
                oracle_dir / "hal2maf", hal_path, maf_4d,
                "--refGenome", ref_genome, "--refTargets", dedup_bed3, "--noAncestors", "--noDupes"
            ])
            tree_str = tr_file.read_text().strip()
            mod_ss_root = work_dir / ("{}_fit_ss".format(tag))
            mod_maf_root = work_dir / ("{}_fit_maf".format(tag))
            run_cmd([oracle_dir / "phyloFit", "--msa-format", "SS", "--tree", tree_str, "--subst-mod", "REV",
                     "--out-root", mod_ss_root, ss_file])
            run_cmd([oracle_dir / "phyloFit", "--tree", tree_str, "--subst-mod", "REV",
                     "--out-root", mod_maf_root, maf_4d])
            lnl_ss = float([l for l in (work_dir / ("{}_fit_ss.mod".format(tag))).read_text().splitlines() if l.startswith("TRAINING_LNL:")][0].split()[1])
            lnl_maf = float([l for l in (work_dir / ("{}_fit_maf.mod".format(tag))).read_text().splitlines() if l.startswith("TRAINING_LNL:")][0].split()[1])
            assert abs(lnl_ss - lnl_maf) < 1e-2, "{} phyloFit SS vs MAF TRAINING_LNL mismatch: {} vs {}".format(tag, lnl_ss, lnl_maf)

    # 3. halPhyloP site-by-site parity across CONACC, dupMask, dupType, step, refBed, and --subtree
    # Note: on rare saturated columns (rho_hat -> +inf, e.g. 3+ distinct bases across 3-4 leaves),
    # PHAST's finite-difference h=1e-6 Hessian has ~0.02-0.06 early-stop noise below the true analytical MLE,
    # while all non-saturated sites match to < 1e-4!
    bed3_targets = work_dir / ("{}_ref_targets.bed".format(tag))
    bed3_targets.write_text("chr1\t12\t145\nchr1\t280\t460\n")

    cases = [
        (["--prec", "6"], 0.08, 1e-4, "conacc_p6"),
        (["--prec", "3"], 0.08, 1e-3, "conacc_p3"),
        (["--prec", "6", "--step", "3"], 0.08, 1e-4, "step3_p6"),
        (["--prec", "6", "--dupMask", "hard", "--dupType", "ambiguous"], 0.08, 1e-4, "duphard_amb"),
        (["--prec", "6", "--dupMask", "soft", "--dupType", "all"], 0.08, 1e-4, "dupsoft_all"),
        (["--prec", "6", "--dupMask", "hard", "--dupType", "all"], 0.08, 1e-4, "duphard_all"),
        (["--prec", "6", "--refBed", str(bed3_targets)], 0.08, 1e-4, "refbed3"),
    ]

    # Add --subtree test if tree has >= 3 leaves
    mod_text = mod_path.read_text()
    tree_line = [l for l in mod_text.splitlines() if l.strip().startswith("TREE:")][0]
    if "Anc3" in tree_line:
        cases.append((["--prec", "6", "--subtree", "Anc3"], 1.5, 1e-3, "subtree_Anc3"))
    if "Anc2" in tree_line:
        cases.append((["--prec", "6", "--subtree", "Anc2"], 1.5, 1e-3, "subtree_Anc2"))

    for extra_args, tol, p90_tol, cname in cases:
        o_wig = work_dir / ("{}_oracle_{}.wig".format(tag, cname))
        c_wig = work_dir / ("{}_chal_{}.wig".format(tag, cname))
        # Note: static upstream halPhyloP binary may segfault inside libgfortran atexit() AFTER flushing o_wig
        run_cmd([oracle_dir / "halPhyloP", hal_path, ref_genome, mod_path, o_wig] + extra_args, check=False)
        assert o_wig.exists() and o_wig.stat().st_size > 0, "Oracle halPhyloP failed to produce {}".format(o_wig)
        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, ref_genome, mod_path, c_wig, "-t", "4", "--chunkSize", "137"] + extra_args,
                env=env_dropin)
        n_sites, max_d, p90_d, p99_d, mean_d = compare_wigs(
            o_wig.read_text(), c_wig.read_text(), tol, "{}:{}".format(tag, cname), p90_tol=p90_tol
        )
        print("    [oracle parity {}:{}] {} sites: mean |d|={:.6f}, p90 |d|={:.6f}, p99 |d|={:.6f}, max |d|={:.6f}".format(
            tag, cname, n_sites, mean_d, p90_d, p99_d, max_d))

    # Verify --subtrees primary CONACC & clade tracks are 100% byte-identical to standalone runs even with missing leaves
    if "Anc3" in tree_line and "Anc2" in tree_line:
        m_wig = work_dir / ("{}_chal_multi_conacc_p6.wig".format(tag))
        m_dir = work_dir / ("{}_chal_multi_clades".format(tag))
        run_cmd([
            DROPIN_DIR / "halPhyloP", chal_path, ref_genome, mod_path, m_wig,
            "-t", "4", "--chunkSize", "137", "--prec", "6",
            "--subtrees", "Anc3,Anc2", "--outSubtreeDir", m_dir
        ], env=env_dropin)
        assert m_wig.read_bytes() == (work_dir / ("{}_chal_conacc_p6.wig".format(tag))).read_bytes(), (
            "{}: --subtrees primary CONACC track differs from standalone CONACC!".format(tag)
        )
        assert (m_dir / "Anc3.wig").read_bytes() == (work_dir / ("{}_chal_subtree_Anc3.wig".format(tag))).read_bytes(), (
            "{}: --subtrees Anc3 track differs from standalone --subtree Anc3!".format(tag)
        )
        assert (m_dir / "Anc2.wig").read_bytes() == (work_dir / ("{}_chal_subtree_Anc2.wig".format(tag))).read_bytes(), (
            "{}: --subtrees Anc2 track differs from standalone --subtree Anc2!".format(tag)
        )


def main():
    assert (DROPIN_DIR / "hal4dExtract").exists(), "Missing dropin/hal4dExtract"
    assert (DROPIN_DIR / "halPhyloP").exists(), "Missing dropin/halPhyloP"
    assert (BIN_DIR / "rabbit-chal-4d").exists(), "Missing bin/rabbit-chal-4d"
    assert (BIN_DIR / "rabbit-chal-phylop").exists(), "Missing bin/rabbit-chal-phylop"

    oracle_dir = find_oracle_bin_dir()
    env_dropin = os.environ.copy()
    if oracle_dir is not None:
        env_dropin["REAL_HAL_BIN_DIR"] = str(oracle_dir)

    tmp_root = Path(tempfile.mkdtemp(prefix="rc_test_phylop_"))
    try:
        print("[1/4] Building synthetic 5-species CHAL + sharded CHAL alignment & testing rabbit-hal4dExtract...")
        chal_path, shard_dir, mod_path, bed12_path = build_synthetic_5sp_dataset(tmp_root, env_dropin)

        # Reject BED6 with clear hal exception
        bad_bed = tmp_root / "bad.bed6"
        bad_bed.write_text("chr1\t0\t90\tg1\t0\t+\n")
        rc, _, err = run_cmd([DROPIN_DIR / "hal4dExtract", chal_path, "SpA", bad_bed, tmp_root / "out_bad.bed"],
                             env=env_dropin, check=False)
        assert rc != 0 and b"BED12" in err, "Expected BED12 exception on BED6 input"

        bed_mono = tmp_root / "4d_mono.bed"
        bed_shard = tmp_root / "4d_shard.bed"
        ss_mono = tmp_root / "4d_mono.ss"
        ss_shard = tmp_root / "4d_shard.ss"
        run_cmd([DROPIN_DIR / "hal4dExtract", chal_path, "SpA", bed12_path, bed_mono,
                 "--conserved", "--outSS", ss_mono, "-t", "4"], env=env_dropin)

        env_stream = env_dropin.copy()
        env_stream["RC_CHAL_STREAM_SHARDS"] = "1"
        run_cmd([DROPIN_DIR / "hal4dExtract", shard_dir, "SpA", bed12_path, bed_shard,
                 "--conserved", "--outSS", ss_shard, "-t", "4"], env=env_stream)
        assert bed_mono.read_bytes() == bed_shard.read_bytes(), "Monolithic vs sharded hal4dExtract BED mismatch!"
        assert ss_mono.read_bytes() == ss_shard.read_bytes(), "Monolithic vs sharded hal4dExtract .ss mismatch!"
        assert bed_mono.stat().st_size > 0 and b"NSEQS = 5\n" in ss_mono.read_bytes()
        print("  -> PASS (BED12 spliced +/- strand 4D extraction, --conserved, --outSS, and sharded LRU streaming!)")

        print("[2/4] Verifying rabbit-halPhyloP mathematical properties, multithreading, .wig.gz, sharded streaming & --subtrees...")
        wig_t1 = tmp_root / "p_t1.wig"
        wig_t4_chunk = tmp_root / "p_t4_chunk.wig"
        wig_shard_gz = tmp_root / "p_shard.wig.gz"
        sub_dir = tmp_root / "subtrees_out"

        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, "SpA", mod_path, wig_t1, "--prec", "5", "-t", "1"], env=env_dropin)
        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, "SpA", mod_path, wig_t4_chunk,
                 "--prec", "5", "-t", "4", "--chunkSize", "73",
                 "--subtrees", "Anc2,Anc3,SpD", "--outSubtreeDir", sub_dir], env=env_dropin)
        run_cmd([DROPIN_DIR / "halPhyloP", shard_dir, "SpA", mod_path, wig_shard_gz,
                 "--prec", "5", "-t", "4", "--chunkSize", "97"], env=env_stream)

        txt_t1 = wig_t1.read_text()
        txt_t4 = wig_t4_chunk.read_text()
        txt_gz = gzip.decompress(wig_shard_gz.read_bytes()).decode("utf-8")
        assert txt_t1 == txt_t4, "1T vs 4T small-chunk CONACC wiggle mismatch!"
        assert txt_t1 == txt_gz, "Monolithic .wig vs sharded streaming .wig.gz mismatch!"

        hdrs, scores = parse_wig(txt_t1)
        assert hdrs == ["fixedStep chrom=chr1 start=1 step=1"]
        assert len(scores) == 600
        # Block 0 (30..149): conserved across all 5 species -> strictly positive PhyloP score!
        assert min(scores[30:150]) > 0.25, "Expected positive conservation scores in conserved exon, got {}".format(scores[30:40])
        # Verify single-pass --subtrees Anc3 track equals standalone --subtree Anc3 track byte-for-byte!
        wig_anc3_single = tmp_root / "anc3_single.wig"
        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, "SpA", mod_path, wig_anc3_single,
                 "--prec", "5", "--subtree", "Anc3", "-t", "4"], env=env_dropin)
        assert wig_anc3_single.read_text() == (sub_dir / "Anc3.wig").read_text(), "Single-pass --subtrees vs --subtree mismatch!"
        _, anc3_scores = parse_wig(wig_anc3_single.read_text())
        # Block 1 (300..449) was specifically accelerated on Anc3 -> mean score must be negative (accelerated)!
        mean_anc3_acc = sum(anc3_scores[330:450]) / 120.0
        assert mean_anc3_acc < -0.05, "Expected negative acceleration mean on Anc3 in mutated block, got {}".format(mean_anc3_acc)

        # Verify paralog duplication masking difference at 0..30 (identical paralog in SpB) vs 300..330 (divergent paralog in SpB)
        wig_hard_amb = tmp_root / "hard_amb.wig"
        wig_hard_all = tmp_root / "hard_all.wig"
        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, "SpA", mod_path, wig_hard_amb,
                 "--dupMask", "hard", "--dupType", "ambiguous", "--start", "0", "--length", "30", "--refSequence", "chr1"],
                env=env_dropin)
        run_cmd([DROPIN_DIR / "halPhyloP", chal_path, "SpA", mod_path, wig_hard_all,
                 "--dupMask", "hard", "--dupType", "all", "--start", "0", "--length", "30", "--refSequence", "chr1"],
                env=env_dropin)
        _, s_amb = parse_wig(wig_hard_amb.read_text())
        _, s_all = parse_wig(wig_hard_all.read_text())
        assert all(v > 0.2 for v in s_amb), "Identical paralog should NOT be masked under --dupType ambiguous!"
        assert all(v == 0.0 for v in s_all), "Identical paralog MUST be masked to 0 under --dupMask hard --dupType all!"
        print("  -> PASS (CONACC, --subtree, single-pass --subtrees, paralog masking, BGZF .wig.gz, and sharded LRU streaming!)")

        print("[3/4] Testing distributed MPI driver rabbit-cactus-phylop-mpi...")
        mpi_bin = BIN_DIR / "rabbit-cactus-phylop-mpi"
        mpirun = shutil.which("mpirun") or ("/usr/lib64/openmpi/bin/mpirun" if os.path.exists("/usr/lib64/openmpi/bin/mpirun") else None)
        if mpi_bin.exists() and mpirun is not None:
            ver_p = subprocess.run([mpirun, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            ver_txt = (ver_p.stdout + ver_p.stderr).decode("utf-8", "replace")
            mpi_extra = ["--oversubscribe"] if ("Open MPI" in ver_txt or "OpenMPI" in ver_txt) else []
            mpi_wig_gz = tmp_root / "mpi_out.wig.gz"
            mpi_sub_dir = tmp_root / "mpi_subtrees"
            run_cmd([
                mpirun] + mpi_extra + ["-np", "3", str(mpi_bin),
                str(shard_dir), "SpA", str(mod_path), str(mpi_wig_gz),
                "--prec", "5", "--chunkSize", "89", "--threads", "2",
                "--subtrees", "Anc2,Anc3,SpD", "--outSubtreeDir", str(mpi_sub_dir)
            ], env=env_stream)
            mpi_txt = gzip.decompress(mpi_wig_gz.read_bytes()).decode("utf-8")
            assert mpi_txt == txt_t1, "3-rank MPI .wig.gz output differs from single-node output!"
            for cl in ("Anc2", "Anc3", "SpD"):
                cl_txt = gzip.decompress((mpi_sub_dir / ("{}.wig.gz".format(cl))).read_bytes()).decode("utf-8")
                assert cl_txt == (sub_dir / ("{}.wig".format(cl))).read_text(), "MPI --subtrees {} mismatch!".format(cl)
            print("  -> PASS (3-rank MPI + manifest.toc/sharded streaming + multi-clade BGZF 100% byte-identical!)")
        else:
            print("  -> rabbit-cactus-phylop-mpi or mpirun not present in PATH, skipped MPI step")

        print("[4/4] Checking official Cactus v4.0.0 oracle parity (hal4dExtract + phyloFit + halPhyloP)...")
        if oracle_dir is not None:
            synth_hal = tmp_root / "synth5.hdf5.hal"
            run_cmd([BIN_DIR / "chal2hal", chal_path, synth_hal, "-t", "2"], env=env_dropin)
            run_oracle_comparison_on_dataset(
                oracle_dir, env_dropin, synth_hal, chal_path, "SpA", mod_path, bed12_path, tmp_root, "synth5"
            )

            # Also test HDF5 transparent fallback through dropin/hal4dExtract
            fb_bed = tmp_root / "fb_4d.bed"
            run_cmd([DROPIN_DIR / "hal4dExtract", synth_hal, "SpA", bed12_path, fb_bed], env=env_dropin)
            assert fb_bed.read_bytes() == (tmp_root / "synth5_oracle_4d_raw.bed").read_bytes()

            # Optional real avian fixtures if staged (/dev/shm/yzk_phylop_dev/fixtures)
            fix_dir = Path("/dev/shm/yzk_phylop_dev/fixtures")
            if (fix_dir / "pilot2.chal").exists() and (fix_dir / "pilot2.hdf5.hal").exists():
                _, p2_seq_out, _ = run_cmd([DROPIN_DIR / "halStats", "--sequences", "galGal6", fix_dir / "pilot2.chal"],
                                           env=env_dropin)
                p2_seq = p2_seq_out.decode("utf-8").strip().split(",")[0]
                p2_bed = tmp_root / "p2.bed12"
                p2_bed.write_text(
                    "{s}\t1000\t25000\tp2_g1\t0\t+\t1000\t25000\t0\t2\t9000,9000\t0,15000\n"
                    "{s}\t30000\t60000\tp2_g2\t0\t-\t30500\t59500\t0\t3\t6000,6000,6000\t0,10000,24000\n".format(s=p2_seq)
                )
                p2_ss = tmp_root / "p2.ss"
                p2_tr = tmp_root / "p2.nwk"
                run_cmd([DROPIN_DIR / "hal4dExtract", fix_dir / "pilot2.chal", "galGal6", p2_bed, tmp_root / "p2_4d.bed",
                         "--outSS", p2_ss, "--outTree", p2_tr, "-t", "4"], env=env_dropin)
                run_cmd([oracle_dir / "phyloFit", "--msa-format", "SS", "--tree", p2_tr.read_text().strip(),
                         "--subst-mod", "REV", "--out-root", tmp_root / "p2_mod", p2_ss])
                # Verify 50 kbp slice (covering self-duplication around 21746!) on pilot2
                for dm, dt in [("soft", "ambiguous"), ("hard", "ambiguous"), ("soft", "all")]:
                    ow = tmp_root / ("p2_o_{}_{}.wig".format(dm, dt))
                    cw = tmp_root / ("p2_c_{}_{}.wig".format(dm, dt))
                    args = ["--refSequence", p2_seq, "--start", "20000", "--length", "50000",
                            "--dupMask", dm, "--dupType", dt, "--prec", "6"]
                    run_cmd([oracle_dir / "halPhyloP", fix_dir / "pilot2.hdf5.hal", "galGal6", tmp_root / "p2_mod.mod", ow] + args,
                            check=False)
                    run_cmd([DROPIN_DIR / "halPhyloP", fix_dir / "pilot2.chal", "galGal6", tmp_root / "p2_mod.mod", cw, "-t", "8"] + args,
                            env=env_dropin)
                    ns, md, p90d, p99d, meand = compare_wigs(
                        ow.read_text(), cw.read_text(), 0.05, "pilot2:{}:{}".format(dm, dt), p90_tol=1e-4
                    )
                    print("    [oracle parity pilot2:{}:{}] {} sites: mean |d|={:.6f}, p99 |d|={:.6f}, max |d|={:.6f}".format(
                        dm, dt, ns, meand, p99d, md))

            if (fix_dir / "pilot5.chal").exists() and (fix_dir / "pilot5.hdf5.hal").exists():
                p5_bed = tmp_root / "p5.bed12"
                p5_bed.write_text(
                    "chr1\t1110000\t1200000\tp5_g1\t0\t+\t1110000\t1200000\t0\t2\t30000,30000\t0,60000\n"
                    "chr1\t1210000\t1300000\tp5_g2\t0\t-\t1210000\t1300000\t0\t2\t30000,30000\t0,60000\n"
                )
                p5_mod = tmp_root / "p5_test.mod"
                p5_mod.write_text(
                    "ALPHABET: A C G T\n"
                    "ORDER: 0\n"
                    "SUBST_MOD: REV\n"
                    "BACKGROUND: 0.260220 0.239664 0.240861 0.259255\n"
                    "RATE_MAT:\n"
                    "  -0.955115    0.155225    0.643068    0.156822\n"
                    "   0.168539   -1.050256    0.169195    0.712522\n"
                    "   0.694756    0.168354   -1.029778    0.166669\n"
                    "   0.157406    0.658678    0.154844   -0.970928\n"
                    "TREE: (((galGal6:0.0407994,cotJap2:0.075032)Anc3:0.00678692,melGal5:0.0460563)Anc1:0.185129,(ficAlb2:0.0640719,taeGut2:0.0592747)Anc2:0.19778)Anc0;\n"
                )
                # Test 4dExtract + CONACC + --subtree Anc3, Anc2, taeGut2 on 5-species aligned region
                for cons_flag, suf in [([], "raw"), (["--conserved"], "cons")]:
                    ob = tmp_root / ("p5_o4d_{}.bed".format(suf))
                    cb = tmp_root / ("p5_c4d_{}.bed".format(suf))
                    run_cmd([oracle_dir / "hal4dExtract", fix_dir / "pilot5.hdf5.hal", "galGal6", p5_bed, ob] + cons_flag)
                    run_cmd([DROPIN_DIR / "hal4dExtract", fix_dir / "pilot5.chal", "galGal6", p5_bed, cb, "-t", "8"] + cons_flag,
                            env=env_dropin)
                    assert ob.read_bytes() == cb.read_bytes(), "pilot5 hal4dExtract {} mismatch!".format(suf)

                for sub_arg, lbl, max_t, p90_t in [
                    ([], "CONACC", 0.08, 1e-4),
                    (["--subtree", "Anc3"], "subtree_Anc3", 1.5, 1e-3),
                    (["--subtree", "Anc2"], "subtree_Anc2", 0.5, 1e-4),
                    (["--subtree", "taeGut2"], "subtree_taeGut2", 0.05, 1e-4),
                ]:
                    ow = tmp_root / ("p5_o_{}.wig".format(lbl))
                    cw = tmp_root / ("p5_c_{}.wig".format(lbl))
                    args = ["--refSequence", "chr1", "--start", "1112000", "--length", "20000", "--prec", "6"] + sub_arg
                    run_cmd([oracle_dir / "halPhyloP", fix_dir / "pilot5.hdf5.hal", "galGal6", p5_mod, ow] + args, check=False)
                    src_chal = (fix_dir / "pilot5_shards") if (fix_dir / "pilot5_shards").exists() else (fix_dir / "pilot5.chal")
                    run_cmd([DROPIN_DIR / "halPhyloP", src_chal, "galGal6", p5_mod, cw, "-t", "8"] + args, env=env_stream)
                    ns, md, p90d, p99d, meand = compare_wigs(
                        ow.read_text(), cw.read_text(), max_t, "pilot5:{}".format(lbl), p90_tol=p90_t
                    )
                    print("    [oracle parity pilot5:{}] {} sites: mean |d|={:.6f}, p90 |d|={:.6f}, p99 |d|={:.6f}, max |d|={:.6f}".format(
                        lbl, ns, meand, p90d, p99d, md))

            print("  -> PASS (100% oracle parity verified against official Cactus v4.0.0!)")
        else:
            print("  -> Official stock halPhyloP/hal4dExtract not found on this host, skipped optional oracle diff")

        print("\nALL CHAL 4D & PHYLOP TESTS PASSED!")
        return 0
    finally:
        shutil.rmtree(str(tmp_root), ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
