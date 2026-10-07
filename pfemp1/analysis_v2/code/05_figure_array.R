#############################################################################
## 05_figure_array.R -- the six-variant figure.
##   panel 1  CIDRa1.4, minibinders coloured by lx_ipae, with the exact
##            up (solid) and down (dash-dot) boundaries of the calling cut
##   panels 2-6  the other five, with their own boundaries at the breadth
##            thresholds; the 613 shown in magenta throughout
## Call-outs: breadth (black), top-10 CIDRa1.4 (grey), top-10 CIDRa1.1 (white).
#############################################################################
source("code/00_common.R")
outPdf <- "figures/CIDRarray.pdf"
d  <- loadCounts()
VV <- readRDS("results/fisher_all.rds")
OB <- readRDS("results/otherBoundaries.rds")
BU <- read.csv("results/boundary_up.csv")
BD <- read.csv("results/boundary_down.csv")
CO <- read.csv("results/callouts_38.csv")
TARGET <- CFG$TARGET; PT <- CFG$PT; LFC <- CFG$LFC
LAB  <- names(CID)
FOC  <- CID[[FOCAL]]; REST <- CID[setdiff(names(CID), FOCAL)]
mb <- d$category == "minibinder"; oth <- !mb
shortID <- shortID(d$library_member)
r14  <- VV$res[[FOCAL]]
ctrl <- VV$ctrl; N1 <- r14$N1
pass <- r14$p <= PT & r14$l2 >= LFC
selT <- which(pass & mb); NEWN <- length(selT); NEWD <- sum(pass & !mb)
base <- ctrl
bX <- log10(1 + BU$control); bY <- log10(1 + BU$min_CIDRa1.4 * TARGET/N1)
okD <- !is.na(BD$max_CIDRa1.4) & BD$max_CIDRa1.4 >= 0
dX <- log10(1 + BD$control[okD]); dY <- log10(1 + BD$max_CIDRa1.4[okD] * TARGET/N1)
BREADTH <- CO$id[grepl("^breadth", CO$status)]
TOP14   <- CO$id[CO$status == "topFC_CIDRa1.4"]
TOP11   <- CO$id[CO$status == "topFC_CIDRa1.1"]
mark <- match(c(BREADTH, TOP14, TOP11), shortID)
grp  <- ifelse(shortID[mark] %in% TOP14, "t14",
        ifelse(shortID[mark] %in% TOP11, "t11", "breadth"))
HICOL <- "#e5007e"; BROAD <- "#111111"; COL14 <- "#8e8b83"; COL11 <- "#ffffff"
markBg  <- ifelse(grp == "t14", COL14, ifelse(grp == "t11", COL11, BROAD))
markPen <- "#111111"
X   <- log10(1 + base)
Ys  <- lapply(c(FOC, REST), function(cc) log10(1 + d[[cc]] * TARGET/sum(d[[cc]])))
lim <- range(c(X, unlist(Ys)))
NKEEP <- length(VV$channels)
NOTH   <- CFG$NOTH
DOTCEX <- 1.25

## ---- ipae rainbow (panel 1 only) -------------------------------------------
ip <- d$lx_ipae[mb]
ramp <- colorRampPalette(c("#5c00a3","#1030e0","#00b0f0","#00b050",
                           "#ffd000","#ff7a00","#d40000"))
NB <- 256; pal <- ramp(NB)
qq <- (rank(ip, ties.method = "average") - 0.5)/length(ip)
ipCol <- pal[pmin(NB, pmax(1, ceiling(qq * NB)))]
set.seed(1); ordMB <- sample.int(length(ip))
selCol <- ipCol[match(selT, which(mb))]

## `mark` and `markBg` are built together in the header; do not rebuild
## `mark` here -- an earlier copy did, in a different group order, which
## silently permuted the fills.
cat(sprintf("call-outs: %d breadth, %d topFC CIDRa1.4, %d topFC CIDRa1.1\n",
            length(BREADTH), length(TOP14), length(TOP11)))
cat(sprintf("of these, %d sit above the CIDRa1.4 boundary\n", sum(mark %in% selT)))

## Leader-line labels. Each label is pushed off its marker along whichever of
## twelve directions keeps its whole text box inside the panel and furthest
## from the other marked points, then joined back by a short segment and laid
## on a white backing so the point cloud cannot swallow it. Writing the text
## on the dot (pos=) hid DP4_18039 in every panel.
## The six labels are parked on a staircase that climbs from lower-left to
## upper-right, entirely inside the upper-left triangle (every slot sits well
## above y = x, where the panel is empty). Slots are assigned in order of the
## marker's x, so a given label keeps the same slot in all six panels and can
## be tracked down a column. Leaders run from the marker centre to the facing
## edge of the label box; the markers are drawn afterwards, so each line is
## covered at its own dot and reads as touching it.
LCEX0 <- 0.68
## Fractions of the axis range. The last slot is pushed well right and up out
## of the even step: at the default spacing its box sat on the two high-x
## markers (DP4_16289 / DP4_18655 reach y ~ 4.35 in the bottom row) and hid them.
## Labels now sit INSIDE the markers: two tiny lines, "DP4_" over the five
## digits. No leader lines, no slot layout -- with twenty call-outs the leaders
## had become a fan across the whole panel. All three call-out groups are drawn
## at one constant size so the categories differ only by fill.
DOTCEX <- 1.25           # one constant size for all three call-out groups
drawLabels <- function(px, py, lab, lim, bg, pen = "#111111") {
  points(px, py, pch = 21, bg = bg, col = pen, cex = DOTCEX, lwd = 1.0)
}

pdf(outPdf, width = 15.4, height = 11.2)
par(mfrow = c(2, 3), pty = "s", mar = c(4.2, 4.4, 3.4, 1.0),
    oma = c(3.4, 3.2, 7.6, 1.0), mgp = c(2.4, 0.55, 0), tcl = -0.25)
for (i in seq_along(LAB)) {
  Y <- Ys[[i]]
  if (i == 1) {
    plot(X[mb][ordMB], Y[mb][ordMB], pch = 16, col = ipCol[ordMB], cex = 0.26,
         xlim = lim, ylim = lim, las = 1, xlab = "", ylab = "", cex.axis = 1.25,
         col.axis = "#333333")
    points(X[oth], Y[oth], pch = 16, col = "#00000055", cex = 0.16)
    lines(bX, bY, col = "#111111", lwd = 2.4)
    lines(dX, dY, col = "#111111", lwd = 2.4, lty = 4)
    points(X[selT], Y[selT], pch = 16, col = selCol, cex = 0.75)
    text(lim[1] + 0.012*diff(lim), lim[2] - 0.004*diff(lim),
         sprintf("n=%d designs + %d decoys above the solid line (decoy FDR 0.02)\nFisher p <= %.1e and |log2FC| >= %.1f", NEWN, NEWD, PT, LFC),
         adj = c(0, 1), cex = 0.95, font = 2, col = "#111111")
    drawLabels(X[mark], Y[mark], shortID[mark], lim, markBg, markPen)
    abline(0, 1, col = "#000000", lwd = 1.5)   # y = x, solid, drawn last
  } else {
    plot(X[mb], Y[mb], pch = 16, col = "#c9c9c4", cex = 0.22,
         xlim = lim, ylim = lim, las = 1, xlab = "", ylab = "", cex.axis = 1.25,
         col.axis = "#333333")
    points(X[oth], Y[oth], pch = 16, col = "#00000055", cex = 0.16)
    points(X[selT], Y[selT], pch = 16, col = HICOL, cex = 0.75)
    ## this variant's own thresholds, same construction as the CIDRa1.4 pair
    ob <- OB[[LAB[i]]]
    ku <- !is.na(ob$up)
    lines(log10(1 + ob$grid[ku]), log10(1 + ob$up[ku] * TARGET/ob$N1),
          col = "#111111", lwd = 1.8)
    kd <- !is.na(ob$dn) & ob$dn >= 0
    lines(log10(1 + ob$grid[kd]), log10(1 + ob$dn[kd] * TARGET/ob$N1),
          col = "#111111", lwd = 1.8, lty = 4)
    drawLabels(X[mark], Y[mark], shortID[mark], lim, markBg, markPen)
    abline(0, 1, col = "#000000", lwd = 1.5)   # y = x, solid, drawn last
  }
  mtext(LAB[i], side = 3, line = 0.7, font = 2, cex = 1.55)
}
mtext(sprintf("log10(1 + depth-scaled counts):  median of %d QC-passing non-CIDR protein samples", NKEEP), side = 1, outer = TRUE,
      line = 1.2, cex = 1.35, col = "#555555")
mtext("log10(1 + depth-scaled counts):  CIDR variant", side = 2, outer = TRUE,
      line = 0.6, cex = 1.35, col = "#555555")

## colour bar sitting above the CIDRa1.4 panel, key to its right
par(xpd = NA)
bx  <- grconvertX(c(0.080, 0.308), "ndc", "user")   # centred on the CIDRa1.4 panel
byy <- grconvertY(c(0.940, 0.960), "ndc", "user")
xs  <- seq(bx[1], bx[2], length.out = NB + 1)
rect(xs[-(NB+1)], byy[1], xs[-1], byy[2], col = pal, border = NA)
rect(bx[1], byy[1], bx[2], byy[2], border = "#888888", lwd = 0.6)
tq <- seq(0, 1, .25); tx <- bx[1] + tq * diff(bx)
segments(tx, byy[1], tx, byy[1] - 0.3*diff(byy), col = "#888888", lwd = 0.6)
text(tx, byy[1] - 0.6*diff(byy), sprintf("%.2f", quantile(ip, tq)), cex = 0.85,
     col = "#555555", adj = c(0.5, 1))
text(mean(bx), byy[2] + 0.45*diff(byy), "lx_ipae", cex = 1.15, font = 2, adj = c(0.5, 0))

## Four-entry key, left justified, markers drawn as they appear in the panels.
kd <- grconvertX(0.545, "ndc", "user")
kt <- grconvertX(0.563, "ndc", "user")
ky <- grconvertY(c(0.982, 0.964, 0.946, 0.928, 0.910), "ndc", "user")
points(kd, ky[1], pch = 16, col = HICOL, cex = 1.5)
text(kt, ky[1], sprintf("CIDR1.4 binders  (n=%s)", format(length(selT), big.mark=",")),
     adj = c(0, 0.5), cex = 1.35, font = 2, col = HICOL)
points(kd, ky[2], pch = 16, col = "#9a9890", cex = 0.8)
text(kt, ky[2], sprintf("others  (n=%s)", format(nrow(d)-length(selT), big.mark=",")),
     adj = c(0, 0.5), cex = 1.35, font = 2, col = "#9a9890")
points(kd, ky[3], pch = 21, bg = COL14, col = "#111111", cex = 1.8, lwd = 1.0)
text(kt, ky[3], sprintf("top fold change, CIDRa1.4  (n=%d)", length(TOP14)), adj = c(0, 0.5), cex = 1.35,
     font = 2, col = "#111111")
points(kd, ky[4], pch = 21, bg = COL11, col = "#111111", cex = 1.8, lwd = 1.0)
text(kt, ky[4], sprintf("top fold change, CIDRa1.1  (n=%d)", length(TOP11)), adj = c(0, 0.5), cex = 1.35,
     font = 2, col = "#111111")
points(kd, ky[5], pch = 21, bg = BROAD, col = "#111111", cex = 1.8, lwd = 1.0)
text(kt, ky[5], sprintf("CIDRa1.4 + >=%d of 5 others at 3-fold  (n=%d)", NOTH, length(BREADTH)), adj = c(0, 0.5), cex = 1.35,
     font = 2, col = "#111111")
par(xpd = FALSE)
dev.off()
cat("wrote", outPdf, "\n\n")

## where do the 406 sit in the other five?
cat("of the", length(selT), "CIDRa1.4 calls:\n")
for (i in seq_along(LAB)) {
  Y <- Ys[[i]]
  cat(sprintf("  %-10s above y=x: %3d (%4.1f%%)   >2x: %3d   >10x: %3d   median log2FC %5.2f\n",
      LAB[i], sum(Y[selT] > X[selT]), 100*mean(Y[selT] > X[selT]),
      sum(Y[selT] > X[selT] + log10(2)), sum(Y[selT] > X[selT] + 1),
      median(Y[selT] - X[selT])/log10(2)))
}
