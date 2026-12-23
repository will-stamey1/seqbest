#!/bin/bash
# UGE array job for the Table C.1 replication: 50 tasks.
#
#   qsub submit.sh                    # full run, 10000 replicates (as in the paper)
#   qsub -v N_REP=1000 submit.sh      # quicker trial run
#
# Edit the resource lines and the module line for your cluster.
#$ -N seqbest_c1
#$ -t 1-50
#$ -cwd
#$ -j y
#$ -o logs/
#$ -l h_rt=24:00:00
#$ -l h_vmem=2G
#$ -pe smp 1

N_TASKS=50
N_REP=${N_REP:-10000}
CHUNK=${CHUNK:-100}

# module load R   # <- adjust to your cluster's R module, if any

mkdir -p logs
Rscript run_sim.R "$SGE_TASK_ID" "$N_TASKS" "$N_REP" "$CHUNK"
