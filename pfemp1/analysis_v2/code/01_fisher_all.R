#############################################################################
## 01_fisher_all.R -- build the non-CIDR baseline and run Fisher for all six
## CIDR variants against it. ~5 minutes. Output: results/fisher_all.rds
#############################################################################
source("code/00_common.R"); dir.create("results", showWarnings = FALSE)
d <- loadCounts(); B <- nonCIDRbaseline(d)
write.csv(B$qc, "results/baseline_channel_qc.csv", row.names = FALSE)
res <- lapply(names(CID), function(nm) { cat("fisher:", nm, "\n")
                                         fisherVs(d[[CID[nm]]], B$ctrl) })
names(res) <- names(CID)
saveRDS(list(res = res, ctrl = B$ctrl, channels = B$channels),
        "results/fisher_all.rds")
cat("saved results/fisher_all.rds\n")
