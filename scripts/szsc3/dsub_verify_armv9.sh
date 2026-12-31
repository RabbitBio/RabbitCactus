#!/bin/bash
#DSUB -n rc_v11_armv9_verify
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=38;mem=65536MB
#DSUB -o /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/verify_armv9_%J.out
#DSUB -e /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/verify_armv9_%J.err

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-/home/share/nsls_yinzekun/yzk/rabbit-cactus}"
FIX_ROOT="${FIX_ROOT:-/home/share/nsls_yinzekun/yzk/rabbit-cactus-fixtures}"
source "${REPO_ROOT}/scripts/szsc3/env_bisheng_hmpi.sh"

cd "${REPO_ROOT}"

echo "=== RabbitCactus v11 ARMv9 Verification Suite (Traditional Mode 1A LASTZ) ==="
echo "Host : $(hostname)"
echo "Date : $(date -Is)"
lscpu | grep -E "Model name|CPU\(s\):|NUMA node\(s\)|Flags" | head -n 6 || true
echo "Affinity: $(taskset -pc $$)"
echo "RLZ_HPC_AI=${RLZ_HPC_AI}"

echo ""
echo "--- [1/6] In-process librc_lastz BPAF C unit test ---"
./components/lastz/tests/test_p2_inproc_lib

echo ""
echo "--- [2/6] LASTZ Cactus drop-in regression ---"
python3 tests/test_cactus_dropin_lastz.py

echo ""
echo "--- [3/6] CHAL / taffy / hal2maf drop-in regression ---"
python3 tests/test_chal_dropin.py

echo ""
echo "--- [4/6] Consolidated (abPOA/minipoa/BAR/CAF/Ref) golden 94b1d5b6 regression ---"
python3 tests/test_consolidated_dropin.py

echo ""
echo "--- [5/6] Single-node Progressive Engine (1T == 8T Mode 1A SHA-256) ---"
python3 tests/test_engine_progressive.py

echo ""
echo "--- [6/6] Distributed MPI Engine & Collective BGZF MAF (np=1 == np=2 == np=4 == single-node SHA-256) ---"
python3 tests/test_mpi_scaling.py

echo ""
echo "--- [Bonus] Quick ARMv9 v6_microbench LASTZ sanity (galGal6_0 vs cotJap2_0, 37T on NUMA0) ---"
if [ -f "${FIX_ROOT}/v6_microbench/READY" ]; then
    T0="$(date +%s%3N)"
    OMP_NUM_THREADS=37 FAST_LASTZ_PROFILE=1 RLZ_HPC_AI=0 \
        numactl --cpunodebind=0 --membind=0 \
        ./bin/rabbitlastz \
        "${FIX_ROOT}/v6_microbench/galGal6_0.fa[multiple][nameparse=darkspace]" \
        "${FIX_ROOT}/v6_microbench/cotJap2_0.fa[nameparse=darkspace]" \
        --format=paf:wfmash --step=48 --ambiguous=iupac,100,100 \
        --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000 -t 37 \
        > /tmp/rc_v6_gal_cot_${JOB_ID:-$$}.paf
    T1="$(date +%s%3N)"
    LINES="$(wc -l < /tmp/rc_v6_gal_cot_${JOB_ID:-$$}.paf)"
    SHA="$(sha256sum /tmp/rc_v6_gal_cot_${JOB_ID:-$$}.paf | awk '{print $1}')"
    rm -f /tmp/rc_v6_gal_cot_${JOB_ID:-$$}.paf
    echo "[v6_microbench galGal6_0 vs cotJap2_0] elapsed_ms=$((T1 - T0)) lines=${LINES} sha256=${SHA}"
fi

echo ""
echo "=== ALL ARMv9 MODE 1A VERIFICATION GATES PASSED ==="
