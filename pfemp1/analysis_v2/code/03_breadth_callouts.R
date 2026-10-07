#############################################################################
## 03_breadth_callouts.R
##
## Cross-variant breadth, and the 38 designs called out on the figure.
##
## Breadth = called in CIDRa1.4 (the cut from 02) AND positive in at least
## NOTH of the other five at p <= 1e-03, log2FC >= 1.6 (3-fold).
##
## Why those thresholds are not inherited from CIDRa1.4: applied to the other
## five, the CIDRa1.4 pair carries a decoy FDR of 0.33-0.81, so each of those
## legs is individually weak and it is the conjunction that gives stringency.
## And why the decoys cannot calibrate the breadth leg: only 8 decoys survive
## the CIDRa1.4 cut at all, so any subset of the 613 carries ~0-1 of them and
## the FDR estimate is counting noise. The depletion direction is used instead
## -- at the same p and |log2FC|, how many of the 613 are DOWN in >= k others.
##
## Outputs: breadth_grid.csv, breadth_designs.csv, callouts_38.csv,
##          shortlist.csv, toOrder.csv
#############################################################################
source("code/00_common.R")
d <- loadCounts(); A <- readRDS("results/fisher_all.rds")
mb <- d$category == "minibinder"; sid <- shortID(d$library_member)
r14 <- A$res[[FOCAL]]; ctrl <- A$ctrl
pass14 <- r14$p <= CFG$PT & r14$l2 >= CFG$LFC
sel <- which(pass14 & mb)
oth <- setdiff(names(CID), FOCAL)

## ---- up/down tally over the other five, for a grid of thresholds ----------
zero <- lapply(oth, function(nm) {
  N1 <- A$res[[nm]]$N1; N2 <- A$res[[nm]]$N2
  list(p = vapply(ctrl[sel], function(c_)
         fisher.test(matrix(c(0, N1, c_, N2-c_), 2, 2))$p.value, 0),
       l2 = log2((0.5/N1*1e6)/((ctrl[sel]+0.5)/N2*1e6))) })
names(zero) <- oth
grid <- expand.grid(p = c(1e-3,1e-4,1e-5,1e-6), log2FC = seq(1.0, 2.4, 0.2),
                    k = 2:4, KEEP.OUT.ATTRS = FALSE)
G <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  P <- grid$p[i]; L <- grid$log2FC[i]; k <- grid$k[i]
  U <- sapply(oth, function(nm) A$res[[nm]]$p[sel] <= P & A$res[[nm]]$l2[sel] >=  L)
  D <- sapply(oth, function(nm) A$res[[nm]]$p[sel] <= P & A$res[[nm]]$l2[sel] <= -L)
  R <- sapply(oth, function(nm) zero[[nm]]$p <= P & zero[[nm]]$l2 <= -L)
  data.frame(p = P, log2FC = L, k = k, up = sum(rowSums(U) >= k),
             down = sum(rowSums(D) >= k), reachable = round(mean(rowSums(R) >= k), 2)) }))
write.csv(G, "results/breadth_grid.csv", row.names = FALSE)
g <- G[G$p == CFG$PT5 & abs(G$log2FC - CFG$LFC5) < 1e-9 & G$k == CFG$NOTH, ]
cat(sprintf("breadth at p<=%.0e, log2FC>=%.1f, >=%d of 5: %d up, %d down (reachable %.2f)\n",
            CFG$PT5, CFG$LFC5, CFG$NOTH, g$up, g$down, g$reachable))

PASS6  <- sapply(A$res, function(x) x$p <= CFG$PT5 & x$l2 >= CFG$LFC5)
nOther <- rowSums(PASS6[, colnames(PASS6) != FOCAL, drop = FALSE])
BREADTH <- sid[pass14 & nOther >= CFG$NOTH & mb]
topFC <- function(nm, taken) { x <- A$res[[nm]]
  k <- which(mb & x$p <= CFG$PT & x$l2 >= CFG$LFC & !(sid %in% taken))
  sid[k[order(-x$l2[k])][1:10]] }
TOP14 <- topFC("CIDRa1.4", BREADTH)          # priority: breadth > 1.4 > 1.1
TOP11 <- topFC("CIDRa1.1", c(BREADTH, TOP14))
ids <- c(BREADTH, TOP14, TOP11)
sta <- rep(c(sprintf("breadth_CIDRa1.4+>=%dof5", CFG$NOTH), "topFC_CIDRa1.4",
             "topFC_CIDRa1.1"), c(length(BREADTH), length(TOP14), length(TOP11)))
stopifnot(!anyDuplicated(ids))

## rank within category: own-variant FC for the top-FC groups; for breadth the
## SECOND highest FC of the six, so one outlier variant cannot carry a design
L2 <- sapply(A$res, function(x) x$l2)
second <- apply(L2, 1, function(v) sort(v, decreasing = TRUE)[2])
i <- match(ids, sid)
by <- ifelse(sta == "topFC_CIDRa1.4", r14$l2[i],
      ifelse(sta == "topFC_CIDRa1.1", A$res[["CIDRa1.1"]]$l2[i], second[i]))
rnk <- ave(-by, sta, FUN = function(z) rank(z, ties.method = "first"))
o <- order(factor(sta, levels = unique(sta)), rnk)
ids <- ids[o]; sta <- sta[o]; rnk <- rnk[o]; by <- by[o]; i <- i[o]
sc <- function(v) v * CFG$TARGET/sum(v); xs <- sc(ctrl)
short <- data.frame(id = ids, rank = as.integer(rnk), rank_FC = round(2^by, 1),
                    ipae = d$lx_ipae[i], pae = d$lx_pae[i], plddt = d$lx_plddt[i],
                    plddt_binder = d$lx_plddt_binder[i], rmsd = d$lx_rmsd[i],
                    baseline = round(xs[i], 1), status = sta,
                    sequence = d$designedSequence[i])
write.csv(short, "results/callouts_38.csv", row.names = FALSE)
write.csv(short, "results/shortlist.csv", row.names = FALSE)
write.csv(short[, c("id","sequence")], "results/toOrder.csv",
          row.names = FALSE, quote = FALSE)
bd <- short[grepl("^breadth", short$status), ]
write.csv(bd, "results/breadth_designs.csv", row.names = FALSE)
cat(sprintf("call-outs: %d breadth + %d topFC CIDRa1.4 + %d topFC CIDRa1.1 = %d\n",
            length(BREADTH), length(TOP14), length(TOP11), nrow(short)))
