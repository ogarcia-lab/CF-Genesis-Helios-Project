#############################################################################
## 04_other_boundaries.R -- exact up/down Fisher boundaries for the five
## non-CIDRa1.4 variants at the breadth thresholds (p <= 1e-03, |log2FC| >=
## 1.6). Each variant has its own sequencing total so each gets its own pair.
#############################################################################
source("code/00_common.R")
d <- loadCounts(); A <- readRDS("results/fisher_all.rds")
ctrl <- A$ctrl; N2 <- A$res[[FOCAL]]$N2
oth  <- setdiff(names(CID), FOCAL)
grid <- unique(round(c(0:60, exp(seq(log(61), log(max(ctrl)), length.out = 110)))))
out <- lapply(oth, function(nm) {
  N1 <- A$res[[nm]]$N1
  pf <- function(a, c_) fisher.test(matrix(c(a, N1-a, c_, N2-c_), 2, 2))$p.value
  minP <- function(c_) { lo <- max(1, floor(c_*N1/N2)+1); hi <- max(lo+64, lo*2)
    while (pf(hi,c_) > CFG$PT5) { hi <- hi*2; if (hi > N1) return(NA_integer_) }
    while (lo < hi) { m <- (lo+hi)%/%2; if (pf(m,c_) <= CFG$PT5) hi <- m else lo <- m+1 }; lo }
  maxP <- function(c_) { hi <- max(0, floor(c_*N1/N2)-1)
    if (hi < 0 || pf(0,c_) > CFG$PT5) return(NA_integer_); lo <- 0
    while (lo < hi) { m <- (lo+hi+1)%/%2; if (pf(m,c_) <= CFG$PT5) lo <- m else hi <- m-1 }; lo }
  list(grid = grid, N1 = N1,
       up = pmax(vapply(grid, minP, 0),
                 ceiling(2^CFG$LFC5 * (N1/N2) * (grid+0.5) - 0.5)),
       dn = pmin(vapply(grid, maxP, 0),
                 floor(2^-CFG$LFC5 * (N1/N2) * (grid+0.5) - 0.5))) })
names(out) <- oth
saveRDS(out, "results/otherBoundaries.rds")
cat("saved results/otherBoundaries.rds for", paste(oth, collapse=", "), "\n")
