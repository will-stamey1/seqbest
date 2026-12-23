# Combine the cluster results and compare with Table C.1.
#
# Usage: Rscript summarize.R [n_rep]
# Writes table_c1_replication.csv and prints the comparison. Reports how
# many units are still missing, so it can also be run on partial results.

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args) >= 1) as.integer(args[1]) else NA_integer_

here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "conditions.R"))

files <- list.files(file.path(here, "results"), pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("no results yet in results/")
res <- do.call(rbind, lapply(files, readRDS))

failed <- !is.na(res$error) & nzchar(res$error)
if (any(failed)) {
  cat(sprintf("%d of %d trials failed; first message: %s\n\n", sum(failed), nrow(res), res$error[failed][1]))
}
ok <- res[!failed, ]

summ <- do.call(rbind, lapply(table_c1$cond, function(k) {
  t0 <- ok[ok$cond == k & ok$scenario == "theta0", ]
  t1 <- ok[ok$cond == k & ok$scenario == "thetaLFC", ]
  row <- table_c1[table_c1$cond == k, ]
  # As in the paper: n from theta0, m from thetaLFC, P(CS) = reject with the
  # true best arm (arm1) selected, under thetaLFC.
  pcs <- if (nrow(t1)) mean(t1$reject & t1$selected == "arm1") else NA
  data.frame(
    cond = k, psi1 = row$psi1, psi2 = row$psi2, K = row$K,
    sds = paste(na.omit(c(row$sd1, row$sd2, row$sd3)), collapse = "/"),
    reps0 = nrow(t0), repsLFC = nrow(t1),
    n1 = mean(t0$n1), paper_n1 = row$paper_n1,
    n2 = mean(t0$n2), paper_n2 = row$paper_n2,
    n3 = if (row$K >= 3) mean(t0$n3) else NA, paper_n3 = row$paper_n3,
    m = mean(t1$m), paper_m = row$paper_m,
    type1 = mean(t0$reject), paper_type1 = row$paper_type1,
    pcs = pcs, paper_pcs = row$paper_pcs,
    sd_n1 = stats::sd(t0$n1), sd_m = stats::sd(t1$m),
    mean_d1 = mean(c(t0$d1, t1$d1)), mean_h1 = mean(c(t0$h1, t1$h1)),
    mean_d2 = mean(c(t0$d2, t1$d2)), mean_h2 = mean(c(t0$h2, t1$h2)),
    sec_per_trial = mean(c(t0$seconds, t1$seconds))
  )
}))

if (!is.na(n_rep)) {
  short <- summ$reps0 < n_rep | summ$repsLFC < n_rep
  if (any(short)) cat(sprintf("Incomplete: conditions %s have fewer than %d replicates per scenario.\n\n",
                              paste(summ$cond[short], collapse = ", "), n_rep))
}

write.csv(summ, file.path(here, "table_c1_replication.csv"), row.names = FALSE)
show <- summ[, c("cond", "psi1", "psi2", "K", "sds", "reps0", "n1", "paper_n1", "n2", "paper_n2",
                 "n3", "paper_n3", "m", "paper_m", "type1", "paper_type1", "pcs", "paper_pcs")]
num <- vapply(show, is.double, logical(1))
show[num] <- lapply(show[num], round, 4)
options(width = 250)
print(show, row.names = FALSE)
