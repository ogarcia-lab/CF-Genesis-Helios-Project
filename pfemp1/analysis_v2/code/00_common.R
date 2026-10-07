#############################################################################
## 00_common.R -- shared config and helpers. Run from the package root.
#############################################################################
CFG <- list(counts = "data/counts_annotated.csv", TARGET = 3e6,
            ## CIDRa1.4 calling cut, chosen by 2-D decoy search at FDR 0.02
            PT = 2.117594e-05, LFC = 1.9,
            ## corroboration cut for the other five (round values)
            PT5 = 1e-03, LFC5 = 1.6, NOTH = 3,
            ## channel QC for the non-CIDR baseline
            MAXZERO = 0.10, MINRHO = 0.70)

CID <- c(CIDRa1.4="DP4_CIDRa1.4_1X_0.1pmol", CIDRa1.1="DP4_CIDRa1.1_1X_0.1pmol",
         CIDRa1.5a="DP4_CIDRa1.5a_1X_0.1pmol", CIDRa1.6b="DP4_CIDRa1.6b_1X_0.1pmol",
         CIDRa1.7="DP4_CIDRa1.7_1X_0.1pmol", CIDRa1.8a="DP4_CIDRa1.8a_1X_0.1pmol")
FOCAL <- "CIDRa1.4"
NP <- c("DP4_NoProt_0.1pmol_A","DP4_NoProt_0.1pmol_B","DP4_DP4_NoProt_0.1pmol_C",
        "DP4_NoProt_0.1pmol_D","DP4_NoProt_0.1pmol_E")

loadCounts <- function() {
  d <- read.csv(CFG$counts, check.names = FALSE)
  ## guards against the pre-2026-09-23 field-shift defect
  stopifnot(ncol(d) == 147, !any(names(d) == ""),
            all(vapply(d[grep("^DP4_", names(d))], is.numeric, TRUE)),
            all(c(CID, NP) %in% names(d)))
  d
}
shortID <- function(m) paste0("DP4_", vapply(strsplit(m, "_", fixed = TRUE), `[`, "", 2))

## The comparator. Non-CIDR protein samples (mAb pools + 8pww) are protein-G
## beads loaded with Fc, exactly as the CIDR samples are, differing only in the
## binding domain -- so they control for Fc and bead binding, which the
## no-protein wells do not. Channels are QC'd first: drop any with >10% of
## designs at zero, or Spearman < 0.70 against the per-design consensus.
nonCIDRbaseline <- function(d, verbose = TRUE) {
  AB <- grep("^DP4_(mAbs_Pool|8pww)", names(d), value = TRUE)
  mb <- d$category == "minibinder"
  M  <- log10(1 + sapply(AB, function(cc) d[[cc]] * CFG$TARGET/sum(d[[cc]])))
  cons <- apply(M[mb, ], 1, median)
  rho  <- apply(M[mb, ], 2, function(v) cor(v, cons, method = "spearman"))
  zero <- apply(d[AB], 2, function(v) mean(v[mb] == 0))
  keep <- zero <= CFG$MAXZERO & rho >= CFG$MINRHO
  if (verbose)
    cat(sprintf("baseline: %d of %d channels kept (dropped: %s)\n", sum(keep), length(AB),
                paste(sub("^DP4_(mAbs_)?", "", AB[!keep]), collapse = ", ")))
  list(ctrl = round(apply(sapply(AB[keep], function(cc)
                                 d[[cc]] * CFG$TARGET/sum(d[[cc]])), 1, median)),
       channels = AB[keep], qc = data.frame(channel = AB, pctZero = round(100*zero,1),
                                            rho = round(rho,3), kept = keep))
}

fisherVs <- function(y, x) {
  N1 <- sum(y); N2 <- sum(x)
  p <- vapply(seq_along(y), function(j)
    fisher.test(matrix(c(y[j], N1-y[j], x[j], N2-x[j]), 2, 2))$p.value, 0)
  list(p = p, l2 = log2(((y+0.5)/N1*1e6)/((x+0.5)/N2*1e6)), N1 = N1, N2 = N2)
}
