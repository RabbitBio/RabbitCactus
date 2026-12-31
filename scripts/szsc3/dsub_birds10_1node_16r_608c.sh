#!/bin/bash
#DSUB -n rc_v11_birds10_608c
#DSUB -q q_hpcapp
#DSUB -N 1
#DSUB -R cpu=608;mem=512000MB
#DSUB -o /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/birds10_608c_%J.out
#DSUB -e /home/share/nsls_yinzekun/yzk/rabbit-cactus/logs/birds10_608c_%J.err

# 10-Bird Mode 1A Whole-Genome Benchmark on szsc3 ARMv9 Full Node (16 NUMA dies x 37 compute cores = 592C, 16 MPI ranks)
set -euo pipefail

export LABEL="${LABEL:-szsc3_v11_armv9_16r592c}"
export NP=16
export MAX_CORES=592
export CONS_CORES=37
export NUMA_BIND=all
export RC_MPI_SUB_WORKERS="${RC_MPI_SUB_WORKERS:-1}"

exec bash "/home/share/nsls_yinzekun/yzk/rabbit-cactus/scripts/szsc3/dsub_birds10_2numa_76c.sh"
