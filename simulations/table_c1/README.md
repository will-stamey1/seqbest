# Table C.1 replication

Replicates the simulation conditions in Table C.1 of the appendix of
Stamey et al. (2026) with the seqbest package, on a UGE cluster.

For each of the 16 conditions the scripts run `n_rep` trials under theta0 (all
arms at mu0 = 0) and `n_rep` trials under the least favourable configuration
(arm 1 at mu0 + psi2, the others at mu0 + psi1), with normal outcomes, alpha =
0.05, beta = 0.2, n0 = m0 = 30, and one new observation per active arm per
round. As in the paper, the phase 1 sample sizes are averaged over theta0, the
phase 2 sample size m over thetaLFC, the type I error is the rejection rate
under theta0, and P(CS) is the rate of rejecting with arm 1 selected under
thetaLFC.

Each trial uses the package as a user would: `seqbest_start()` fits h1, h2,
d1, d2 from that trial's pilot, then `seqbest_run()` samples until a decision.

## Files

- `conditions.R`: the 16 conditions and the paper's reported results.
- `run_sim.R`: one array task. Saves each finished chunk of 100 replicates to
  `results/` and skips chunks already saved, so a task that runs out of time
  can be resubmitted. Each replicate has a fixed seed, so results don't depend
  on how the work is split.
- `submit.sh`: UGE array job with 50 tasks.
- `summarize.R`: combines `results/` into `table_c1_replication.csv` and
  prints our values beside the paper's. Works on partial results too.

## Running

1. Install the package on the cluster, from the folder that contains `seqbest/`:
   `R CMD INSTALL seqbest` (add `-l ~/R/library` and set `R_LIBS_USER` if you
   need a personal library). nloptr must be installed too.
2. In `submit.sh`, adjust the `#$ -l` resource lines and the `module load R`
   line for your cluster.
3. From this folder:
   - trial run: `qsub -v N_REP=1000 submit.sh`
   - full run (10000 replicates, as in the paper): `qsub submit.sh`
4. When the jobs finish: `Rscript summarize.R 10000` (or `1000`).

## Run time

About 2 s per trial on average (0.8 s to 5 s depending on the condition,
mostly the solver fit). The full run is 320,000 trials, roughly 180 CPU hours,
so about 4 hours per task with 50 tasks. The 1000-replicate trial run takes
about 25 minutes per task.

To resubmit only the unfinished work, run `qsub submit.sh` again with the same
`N_REP`; finished chunks are skipped.
