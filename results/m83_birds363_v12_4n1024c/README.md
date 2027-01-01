# B10K 363-Bird Whole-Genome Alignment & 4-Layer Scientific Validation (`RabbitCactus v12`)

## 1. Progressive Alignment Run Summary (`JobID 7359230`)

- **Dataset**: B10K Phase II 363 avian species (`UCSC 363-avian-2020-hub`, `399.80 Gbp` across 363 leaf assemblies; 42 assemblies with `, = /` characters in FASTA headers sanitized with `0` base changes; `725` total genomes = `363` leaves + `362` reconstructed ancestors).
- **Cluster & Topology**: `bscc-m8` (`amd_9755-m83`), **4 nodes × 256 physical cores = 1,024 cores** (`2 × AMD EPYC 9Y25 128-Core Zen 5` per node, SMT disabled, `8` MPI ranks × `128` OpenMP threads, `1 Socket = 1 Rank`, OpenMPI 4.1.0 + UCX 100 Gbps IB).
- **Equivalence Mode**: Lossless bit-exact `Progressive Cactus v4.0.0` (`94b1d5b6`) algorithm (`RC_MPI_DIST_BAR=1`, `--shardSubtrees`, `--noMonolithicHal`, `--validate`).
- **Measured Performance & Resource Footprint**:
  - **End-to-End Alignment Wall-Clock**: **`30,465 s` (`8h 27m 45s`)**
  - **Total Compute Cost**: **`8,665.6` physical core-hours** (`23.94` core-hours / internal ancestor)
  - **Peak Single-Node Memory (Alignment)**: **`86.5 GiB`** (`0` `/dev/shm` leaks)
  - **Output Sharded CHAL Archive**: **`422 GB`** across **`362`** per-ancestor `.chal` shards + `manifest.json` / `manifest.toc.zst`

---

## 2. Downstream Bounded-RAM Streaming Performance (`JobID 7366581`, 1 Node × 256 Cores)

Full-tree uncompressed working set across all `725` genomes is **`1,145.2 GiB`** (`20.42B` TopSegments = `627.7 GiB`; `10.46B` BottomSegments = `331.3 GiB`; `399.80 Gbp` 4-bit leaf DNA = `186.2 GiB`). Using Cgroup-aware **Clade-Partitioned Bounded-RAM Streaming** (9 disjoint clade batches on a standard `675 GiB` cgroup-capped node):

| Downstream Task | Tool | Scope | 1-Node (256C) Runtime | Peak RSS | Reduction vs Full-Tree (`1,145 GiB`) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| **L1 Assembly QC** | `rabbit-halStats` | All `725` genomes (`363` leaves + `362` ancestors) | **`9 s`** | `< 2 GiB` | Metadata-only TOC read |
| **L2 Multi-Species MAF** | `rabbit-cactus-hal2maf` | `Gallus_gallus.chr28` (`4.74 Mbp`, `725`-way `norm`) | **`8m 35s`** (`515 s`) | **`254.1 GiB`** | **`4.51×` lower** |
| **L3a Genome-Wide 4D + `.ss`** | `rabbit-hal4dExtract` | All `17,874` chicken coding genes → `3,859,106` 4D sites | **`4m 45s`** (`285 s`) | **`191.1 GiB`** | **`5.99×` lower** |
| **L3b Strict Conserved 4D** | `rabbit-hal4dExtract --conserved` | All `17,874` genes → `1,370,267` conserved 4D sites | **`11m 28s`** (`688 s`) | **`190.3 GiB`** | **`6.02×` lower** |
| **L4 Single-Base PhyloP** | `rabbit-halPhyloP` | `Gallus_gallus.chr28` (`4,742,627 bp`, `CONACC`) | **`4m 28s`** (`268 s`) | **`190.9 GiB`** | **`6.00×` lower** |

---

## 3. Four-Layer Scientific Consistency Validation vs *Nature 2020* (`363-avian-2020`)

| Layer | Validation Dimension | Reference Ground Truth | Measured Result |
| :---: | :--- | :--- | :--- |
| **L1** | **Tree & Ancestral Assembly Integrity** (`validation/halStats.txt`) | 363 extant avian inputs (median `1.074 Gbp`, range `0.907–1.595 Gbp`) | All **`725/725`** genomes intact; 362 reconstructed ancestors median **`1.050 Gbp`** (`P05–P95: 0.990–1.173 Gbp`, `root = 1.081 Gbp`); **`0`** collapsed or inflated nodes |
| **L2** | **Homologous Alignment Coverage** (`validation/layer2_chr28_maf_parity.json`) | UCSC `363-avian-2020` `chicken.bigMaf` on microchromosome `chr28` | Coding (`CDS`) mean depth **`321.7` vs `322.2` species (`99.84%` match)**; coordinate recall across 7 representative avian orders **`91.57%–98.78%`** |
| **L3** | **Zero-Prior Blind Neutral Phylogeny** (`validation/layer3_tree_parity_100k.json`) | *Nature 2020* `363-avian-2020-phast.nh` (`ancRep`) & `363-avian-2020.nh` (`4D`) | **`3,859,106`** 4D sites extracted with **`0/363` missing species** (min `65.45%`, median `78.49%`); topology-only blind `phyloFit --subst-mod REV --EM` (`100,135` random 4D sites, all prior branch lengths stripped) matches all `723/723` splits at **`r = 0.9757`** (leaf Spearman **`ρ = 0.9813`**, internal vs 4D tree **`r = 0.9858`**) |
| **L4** | **Single-Base Evolutionary Conservation** (`validation/layer4_chr28_phylop_parity.json`) | UCSC *Nature 2020* `ancRep_separate_models_rev.bw` & `conserved.bb` (`687.5 Kbp`) | Official conserved-element **`AUROC = 0.9654`**; conserved fraction (`PhyloP >= 2.0` across `4,442,632` shared valid bp) **`15.31%` vs `15.30%`**; per-base **`r = 0.8571`** (`CDS r = 0.8852`); codon phase `CDS pos 1+2` (`+4.59`) >> `CDS pos 3` (`+0.01`) > non-coding (`-0.09 ~ -0.25`), `CDS 1+2 vs 3` **`AUROC = 0.7806`** (official `0.7693`) |

---

## 4. Directory Contents

- `summary.txt`, `job_birds363_v12_4n1024c_mpi.sbatch`, `01_align_mpi.log`, `01_align_mpi_7359230.time.txt`: 4-node (`1,024`-core) MPI progressive alignment script, execution log, and timing summary.
- `validation/run_val_clade_batched.sh`, `validation/val_cb_7366581.{out,err}`, `validation/*.time.txt`: Single-node (`256`-core) bounded-RAM validation script, runtime logs, and `/usr/bin/time -v` RSS profiles.
- `validation/halStats.txt`: Complete 725-genome assembly & segment statistics.
- `validation/layer2_chr28_maf_parity.json`, `validation/our_chr28_stats.json`, `validation/official_chr28_ungapped.json`: `chr28` alignment coverage and coordinate recall metrics.
- `validation/birds363_4d_stats.json`, `validation/birds363_4d_cons_stats.json`, `validation/birds363_4d.nh`, `validation/our_4d_100k_fit.mod`, `validation/layer3_tree_parity_100k*.json`: Genome-wide 4D extraction coverage statistics and zero-prior blind `phyloFit` neutral model & branch-length parity metrics.
- `validation/layer4_chr28_phylop_parity.json`: Single-base `chr28` PhyloP conservation correlation, functional compartment stratification, and conserved-element ROC/PR metrics.
