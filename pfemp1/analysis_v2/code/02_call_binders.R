#############################################################################
## 02_call_binders.R
##
## counts_annotated.csv -> the 613 CIDRa1.4 binders.
##
## Two thresholds, not one. Fisher p alone is a poor filter against this
## comparator: at high abundance it clears designs at barely 1.1-fold, so the
## called set fills with marginal cases. A fold-change floor removes those,
## and the pair is chosen by 2-D decoy search -- scan (p, log2FC) and keep the
## pair retaining the most designs at decoy FDR <= 0.02. The non-pfemp1
## library members are the decoys: same tube, same run, no reason to bind a
## CIDR domain, so every one that surfaces is a false positive.
##
## Outputs: CIDRa14_binders_613.csv, boundary_up.csv, boundary_down.csv,
##          fdr_frontier.csv, calling_summary.csv
#############################################################################
source("code/00_common.R")
d <- loadCounts(); A <- readRDS("results/fisher_all.rds")
mb <- d$category == "minibinder"; flat <- sum(mb)/sum(!mb)
r <- A$res[[FOCAL]]; ctrl <- A$ctrl; N1 <- r$N1; N2 <- r$N2

## ---- 2-D decoy search ------------------------------------------------------
pG <- 10^seq(-2, -16, length.out = 90); fG <- seq(0, 5, by = 0.1)
fr <- do.call(rbind, lapply(pG, function(pt) do.call(rbind, lapply(fG, function(ft) {
  k <- r$p <= pt & r$l2 >= ft; nD <- sum(k & mb); if (nD < 5) return(NULL)
  nX <- sum(k & !mb)
  data.frame(p = pt, log2FC = ft, designs = nD, decoys = nX,
             decoyFDR = nX*flat/nD) }))))
write.csv(fr[fr$decoyFDR <= 0.05, ], "results/fdr_frontier.csv", row.names = FALSE)
ok <- fr[fr$decoyFDR <= 0.02, ]; best <- ok[which.max(ok$designs), ]
cat(sprintf("best cut at decoy FDR <= 0.02: p <= %.3g, log2FC >= %.1f -> %d designs, %d decoys (FDR %.3f)\n",
            best$p, best$log2FC, best$designs, best$decoys, best$decoyFDR))
stopifnot(abs(best$p - CFG$PT) < 1e-12, abs(best$log2FC - CFG$LFC) < 1e-9)
PT <- CFG$PT; LFC <- CFG$LFC
up <- r$p <= PT & r$l2 >=  LFC
dn <- r$p <= PT & r$l2 <= -LFC

## ---- the mirror: depletion at the same thresholds --------------------------
## Up and down are symmetric under the null, so the depletion tally is a
## direct read of the false-positive rate that needs no decoys at all.
cat(sprintf("mirror (depletion) at the same cut: %d designs, %d decoys, decoy FDR %.2f\n",
            sum(dn & mb), sum(dn & !mb), sum(dn & !mb)*flat/max(1,sum(dn & mb))))
write.csv(data.frame(direction = c("up","down"),
                     designs = c(sum(up & mb), sum(dn & mb)),
                     decoys  = c(sum(up & !mb), sum(dn & !mb)),
                     decoyFDR = round(c(sum(up & !mb)*flat/sum(up & mb),
                                        sum(dn & !mb)*flat/max(1,sum(dn & mb))), 3)),
          "results/calling_summary.csv", row.names = FALSE)

## ---- exact decision boundaries ---------------------------------------------
## Fisher p depends only on the two counts and the two fixed totals, so the
## called region has a real edge. Both conditions must hold, so the operative
## boundary is the envelope of a p curve and a straight fold-change line.
pf <- function(a, c_) fisher.test(matrix(c(a, N1-a, c_, N2-c_), 2, 2))$p.value
minP <- function(c_) { lo <- max(1, floor(c_*N1/N2)+1); hi <- max(lo+64, lo*2)
  while (pf(hi,c_) > PT) { hi <- hi*2; if (hi > N1) return(NA_integer_) }
  while (lo < hi) { m <- (lo+hi)%/%2; if (pf(m,c_) <= PT) hi <- m else lo <- m+1 }; lo }
maxP <- function(c_) { hi <- max(0, floor(c_*N1/N2)-1); if (hi < 0 || pf(0,c_) > PT) return(NA_integer_)
  lo <- 0; while (lo < hi) { m <- (lo+hi+1)%/%2; if (pf(m,c_) <= PT) lo <- m else hi <- m-1 }; lo }
grid <- unique(round(c(0:60, exp(seq(log(61), log(max(ctrl)), length.out = 110)))))
upFC <- ceiling(2^LFC  * (N1/N2) * (grid+0.5) - 0.5)
dnFC <- floor(  2^-LFC * (N1/N2) * (grid+0.5) - 0.5)
envU <- pmax(vapply(grid, minP, 0), upFC)
envD <- pmin(vapply(grid, maxP, 0), dnFC)
write.csv(data.frame(control = grid, min_CIDRa1.4 = envU,
                     governed_by = ifelse(vapply(grid, minP, 0) >= upFC, "p", "FC")),
          "results/boundary_up.csv", row.names = FALSE)
write.csv(data.frame(control = grid, max_CIDRa1.4 = envD),
          "results/boundary_down.csv", row.names = FALSE)
cat(sprintf("up boundary: %d reads needed at zero baseline; p governs below control=%d\n",
            envU[1], grid[which(vapply(grid, minP, 0) < upFC)[1]]))

## ---- the called set --------------------------------------------------------
sc <- function(v) v * CFG$TARGET/sum(v)
xs <- sc(ctrl); Ys <- sapply(names(CID), function(nm) sc(d[[CID[nm]]]))
FC <- (Ys + 1)/(xs + 1)
sel <- which(up & mb)
out <- data.frame(id = shortID(d$library_member[sel]),
                  library_member = d$library_member[sel],
                  sequence = d$designedSequence[sel],
                  ipae = d$lx_ipae[sel], pae = d$lx_pae[sel],
                  plddt = d$lx_plddt[sel], plddt_binder = d$lx_plddt_binder[sel],
                  rmsd = d$lx_rmsd[sel],
                  baseline = round(xs[sel], 1),
                  round(setNames(as.data.frame(FC[sel, , drop = FALSE]),
                                 paste0("FC_", names(CID))), 2),
                  fisher_p = signif(r$p[sel], 3), log2FC = round(r$l2[sel], 3))
out <- out[order(-out$log2FC), ]
write.csv(out, "results/CIDRa14_binders_613.csv", row.names = FALSE)
cat("wrote results/CIDRa14_binders_613.csv (", nrow(out), " designs)\n", sep = "")
