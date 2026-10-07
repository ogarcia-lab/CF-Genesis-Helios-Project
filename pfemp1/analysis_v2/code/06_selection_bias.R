#############################################################################
## 06_selection_bias.R
##
## Why the honest FDR is above the nominal 0.02.
##
## The (p, log2FC) pair is chosen by scanning a grid and keeping the cell that
## retains the most designs subject to decoy FDR <= 0.02 -- and the decoys
## used to choose are the same decoys used to score. Cells whose decoy count
## happens to fall low are exactly the cells the search prefers, so the
## reported count is biased downward.
##
## Split-decoy estimate: choose the cut on a random half of the decoys, score
## it on the held-out half. Repeated over many splits to give a distribution
## rather than one draw.
#############################################################################
source("code/00_common.R")
d <- loadCounts(); A <- readRDS("results/fisher_all.rds")
mb <- d$category == "minibinder"; flat <- sum(mb)/sum(!mb)
r <- A$res[[FOCAL]]; TARGET_FDR <- 0.02
pG <- 10^seq(-2, -16, length.out = 90); fG <- seq(0, 5, by = 0.1)
dec <- which(!mb)

cat(sprintf("nominal cut: p <= %.3g, log2FC >= %.1f -> %d designs, %d decoys, FDR %.3f\n",
            CFG$PT, CFG$LFC, sum(r$p <= CFG$PT & r$l2 >= CFG$LFC & mb),
            sum(r$p <= CFG$PT & r$l2 >= CFG$LFC & !mb),
            sum(r$p <= CFG$PT & r$l2 >= CFG$LFC & !mb)*flat /
            sum(r$p <= CFG$PT & r$l2 >= CFG$LFC & mb)))
cat(sprintf("grid searched: %d cells\n\n", length(pG)*length(fG)))

set.seed(1)
out <- t(replicate(40, {
  h1 <- sample(dec, length(dec) %/% 2); h2 <- setdiff(dec, h1)
  best <- NULL
  for (pt in pG) for (ft in fG) {
    k <- r$p <= pt & r$l2 >= ft; nD <- sum(k & mb); if (nD < 5) next
    if (sum(k[h1])*2*flat/nD <= TARGET_FDR && (is.null(best) || nD > best[1]))
      best <- c(nD, pt, ft)
  }
  k <- r$p <= best[2] & r$l2 >= best[3]
  c(designs = best[1], heldout = sum(k[h2])*2*flat/best[1])
}))
cat("split-decoy, 40 random halves:\n")
cat(sprintf("  designs retained : median %.0f  (range %.0f-%.0f)\n",
            median(out[,1]), min(out[,1]), max(out[,1])))
cat(sprintf("  held-out FDR     : median %.3f  (IQR %.3f-%.3f, range %.3f-%.3f)\n",
            median(out[,2]), quantile(out[,2],.25), quantile(out[,2],.75),
            min(out[,2]), max(out[,2])))
nX <- median(out[,2]) * 613 / flat
cat(sprintf("\nThat median corresponds to ~%.0f decoys at the reported 613 designs,\n", nX))
cat(sprintf("against the %d actually observed at the chosen cut.\n",
            sum(r$p <= CFG$PT & r$l2 >= CFG$LFC & !mb)))
write.csv(data.frame(designs = out[,1], heldout_FDR = round(out[,2], 4)),
          "results/selection_bias.csv", row.names = FALSE)
