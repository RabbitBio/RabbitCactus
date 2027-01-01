#!/usr/bin/env bash
#SBATCH -J rc_b363_val_cb
#SBATCH -p amd_9755-m83
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=256
#SBATCH --exclusive
#SBATCH -o /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c/validation/val_cb_%j.out
#SBATCH -e /publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c/validation/val_cb_%j.err

set -eu

source /etc/profile.d/modules.sh 2>/dev/null || source /public1/soft/modules/module.sh 2>/dev/null || true
module load gcc/14.2.0 mpi/openmpi/4.1.0-gcc14.2.0

SRC=/publicfs01/fs1-m8/home/m8s001410/workspace/rabbit-cactus
RUN_DIR=/publicfs01/fs1-m8/home/m8s001410/workspace/runs/m83_birds363_v12_4n1024c
SHARDS=$RUN_DIR/shards
VAL=$RUN_DIR/validation
BIN=$SRC/bin

echo "=== Host, Memory & Build ==="
hostname
free -h
date
cd "$SRC"
make -j64 dropin mpi \
  EXTRA_CFLAGS="-mno-avxvnni -mno-avx512bf16 -mno-avx512fp16" \
  EXTRA_CXXFLAGS="-mno-avxvnni -mno-avx512bf16 -mno-avx512fp16"
echo "Build completed at $(date)"

# Use 180 GiB clade-batch ceiling (~7 clade batches for 363 birds -> Peak RSS ~210 GiB << 675 GiB cgroup!)
unset RC_CHAL_STREAM_SHARDS RC_CHAL_CLADE_BATCH_MAX_TARGETS || true
export RC_CHAL_CACHE_GIB=180
export RC_MAF_CACHE_GIB=180

echo ""
echo "=== [Step 1/5] Layer 3a: rabbit-hal4dExtract (genome-wide 17,874 genes -> 4D BED + PHAST .ss) ==="
/usr/bin/time -v -o $VAL/l3a_4d.time.txt \
  $BIN/rabbit-hal4dExtract "$SHARDS" Gallus_gallus \
    "$VAL/Gallus_gallus.genes.bed12" "$VAL/birds363_4d.bed" \
    --outSS "$VAL/birds363_4d.ss" \
    --outTree "$VAL/birds363_4d.nh" \
    --noAncestors --threads 256
echo "--- l3a_4d summary ---"
head -n 8 "$VAL/birds363_4d.ss"
grep -E "Elapsed|Maximum resident|User time|Percent of CPU" "$VAL/l3a_4d.time.txt"
ls -lh "$VAL/birds363_4d.bed" "$VAL/birds363_4d.ss" "$VAL/birds363_4d.nh"
gzip -c "$VAL/birds363_4d.ss" > "$VAL/birds363_4d.ss.gz"
date

echo ""
echo "=== [Step 2/5] Layer 3b: rabbit-hal4dExtract --conserved (genome-wide conserved 4D -> .ss) ==="
/usr/bin/time -v -o $VAL/l3b_4d_cons.time.txt \
  $BIN/rabbit-hal4dExtract "$SHARDS" Gallus_gallus \
    "$VAL/Gallus_gallus.genes.bed12" "$VAL/birds363_4d_cons.bed" \
    --conserved \
    --outSS "$VAL/birds363_4d_cons.ss" \
    --noAncestors --threads 256
echo "--- l3b_4d_cons summary ---"
head -n 8 "$VAL/birds363_4d_cons.ss"
grep -E "Elapsed|Maximum resident|User time|Percent of CPU" "$VAL/l3b_4d_cons.time.txt"
ls -lh "$VAL/birds363_4d_cons.bed" "$VAL/birds363_4d_cons.ss"
gzip -c "$VAL/birds363_4d_cons.ss" > "$VAL/birds363_4d_cons.ss.gz"
date

echo ""
echo "=== [Step 3/5] Layer 4: rabbit-halPhyloP (full chr28 4.74 Mbp, single-base --step 1) ==="
/usr/bin/time -v -o $VAL/l4_chr28_phylop.time.txt \
  $BIN/rabbit-halPhyloP "$SHARDS" Gallus_gallus \
    "$VAL/birds363_phast_init.mod" "$VAL/our_chr28_phylop.wig.gz" \
    --refSequence chr28 --step 1 --prec 3 --chunkSize 20000 --threads 256
echo "--- l4_chr28_phylop summary ---"
grep -E "Elapsed|Maximum resident|User time|Percent of CPU" "$VAL/l4_chr28_phylop.time.txt"
ls -lh "$VAL/our_chr28_phylop.wig.gz"
zcat "$VAL/our_chr28_phylop.wig.gz" | head -n 10 || true
date

echo ""
echo "=== [Step 4/5] Layer 2: rabbit-cactus-hal2maf (full chr28 4.74 Mbp, --noAncestors --outType norm) ==="
rm -rf "$VAL/js-maf" "$VAL/our_chr28.maf.gz"
/usr/bin/time -v -o $VAL/l2_chr28_maf_cb.time.txt \
  $BIN/rabbit-cactus-hal2maf "$VAL/js-maf" "$SHARDS" "$VAL/our_chr28.maf.gz" \
    --refGenome Gallus_gallus --refSequence chr28 --noAncestors \
    --outType norm --chunkSize 100000 --maxCores 64 \
    --logFile "$VAL/l2_chr28_maf_cb.log"
echo "--- l2_chr28_maf summary ---"
grep -E "Elapsed|Maximum resident|User time|Percent of CPU" "$VAL/l2_chr28_maf_cb.time.txt"
ls -lh "$VAL/our_chr28.maf.gz"
cat "$VAL/l2_chr28_maf_cb.log" || true
date

echo ""
echo "=== [Step 5/5] Layer 2 Stats Extraction on compute node ==="
python3 "$VAL/eval_layer2_maf_stdlib.py" \
  --maf "$VAL/our_chr28.maf.gz" \
  --genes-bed12 "$VAL/Gallus_gallus.chr28.genes.bed12" \
  --out-json "$VAL/our_chr28_stats.json" \
  --out-bin-gz "$VAL/our_chr28_cov.bin.gz"
ls -lh "$VAL/our_chr28_stats.json" "$VAL/our_chr28_cov.bin.gz"
date
echo "=== ALL 5 STEPS COMPLETED SUCCESSFULLY ==="
