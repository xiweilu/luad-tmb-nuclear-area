# Final manuscript panels. The axes and labels are specific to the study cohorts.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1)
setwd(args[1])
out <- "."
options(stringsAsFactors = FALSE, warn = 1)
rd <- function(n) {
  if ("case_id" %in% names(read.csv(n, nrows = 0))) read.csv(n, colClasses = c(case_id = "character")) else read.csv(n)
}
A <- rd("flow.csv")
A$proliferation_10 <- A$prolif
tcmeta <- rd("TCGA/cases.csv")
A$tmb <- tcmeta$tmb_score[match(A$case_id, tcmeta$case_id)]
D <- rd("Hospital/plot_variables.csv")
color <- rd("TCGA/votes.csv")
stopifnot(all(c("plus20", "minus20") %in% names(color)))
color$minus20_shift <- color$minus20 - color$raw
color$plus20_shift <- color$plus20 - color$raw
getpair <- function(n) {
  m <- rd(paste0(n, "/arms.csv"))
  z <- merge(subset(m, arm == "low"), subset(m, arm == "high"), by = "case_id", suffixes = c(".l", ".h"))
  z$diff <- z$p90.h - z$p90.l
  z[!is.na(z$diff), ]
}
X <- getpair("TCGA")
Y <- getpair("Hospital")
r <- function(x, y) cor(x, y, method = "spearman", use = "complete.obs")
stopifnot(nrow(A) == 401, nrow(D) == 45, nrow(X) == 325, nrow(Y) == 28, sum(X$diff > 0) == 209, sum(Y$diff > 0) == 21, round(r(A$score, A$proliferation_10), 3) == .385, round(r(D$score, D$ki), 3) == .052, round(r(D$p90, D$ki), 3) == .039, round(r(A$hover, A$cellvit), 3) == .873)
tc <- rd("TCGA/effects.csv")
ex <- rd("Hospital/effects.csv")
stopifnot(abs(median(X$diff) - tc$median[1]) < 1e-7, abs(median(Y$diff) - ex$median[1]) < 1e-7)
ink <- "#172F44"
subtle <- "#466076"
teal <- "#00796F"
vio <- "#754893"
warm <- "#A34A24"
pale <- "#DEE7EA"
wh <- "white"
mu <- "<U+00B5>m<U+00B2>"
pr <- "Proliferation signature"
nn <- "Nuclear area P90 (<U+00B5>m<U+00B2>)"
sc <- "Histologic score (%)"
mix <- function(co, a = .48) adjustcolor(co, alpha.f = a)
T0 <- function(x, y, s, col = ink, b = FALSE, sz = 1, adj = .5) text(x, y, s, col = col, font = if (b) 2 else 1, cex = sz, adj = c(adj, .5), xpd = NA)
axes <- function(xl, yl, xlab, ylab, xt = pretty(xl, 4), yt = pretty(yl, 4), lab = xt) {
  par(new = T, mar = c(2.95, 3.8, 3.65, 1.15))
  plot.new()
  plot.window(xl, yl)
  abline(h = yt, col = pale, lwd = .75)
  axis(1, xt, lab, gap.axis = .2, lwd = 0, lwd.ticks = .7, cex.axis = .88)
  axis(2, yt, gap.axis = .2, lwd = 0, lwd.ticks = .7, cex.axis = .88)
  mtext(xlab, 1, 1.58, cex = .96)
  mtext(ylab, 2, 2.53, las = 0, cex = .96)
}
roc <- function() {
  begin("High-TMB discrimination", "AUC for TMB <U+2265>10 mutations/Mb")
  axes(c(0, 1), c(0, 1), "1 <U+2212> specificity", "Sensitivity", seq(0, 1, .2), seq(0, 1, .2))
  abline(0, 1, col = subtle, lty = 3)
  for (i in 1:2) {
    a <- list(A, D)[[i]]
    y <- a$tmb >= 10
    v <- sort(unique(a$score), decreasing = T)
    u <- c(0, sapply(v, function(z) mean(a$score[!y] >= z)))
    w <- c(0, sapply(v, function(z) mean(a$score[y] >= z)))
    stopifnot(round(sum(diff(u) * (w[-1] + w[-length(w)]) / 2), 3) == c(.666, .598)[i])
    lines(u, w, lwd = 1.55, col = c(teal, vio)[i])
  }
  legend("bottomright", c("TCGA   0.666", "Hospital   0.598"), lwd = 1.6, col = c(teal, vio), bty = "n", cex = .85, bg = wh)
}
sig <- c("Proliferation", "CD8 T cells", "Cytolytic activity", "Stromal features")
rna <- rd("rna_association_results.csv")[c(1, 3, 2, 4), ]
adj <- rd("rna_adjusted.csv")[c(1, 3, 2, 4), ]
stopifnot(all(adj$gene_set == rna$gene_set))
joint <- subset(rd("conditional.csv"), family == "score")
sit <- subset(rd("site_sensitivity.csv"), grepl("^M7", model))
ss <- rd("TCGA/stability_summary.csv")
jlab <- c("Proliferation", "log(1 + TMB)", "Nuclear P90")
model <- function(k, site = F) {
  b <- if (site) sit else joint
  z <- b[b$model == c("M7_hover", "M7_cellvit")[k], ][c(2, 1, 3), ]
  forest(c("HoVer-NeXt", "CellViT-SAM-H")[k], if (site) "Site-clustered intervals   |   26 sites" else "Joint model   |   339 TCGA patients", jlab, z$beta, z$low, z$high, c(teal, vio)[k], "Score difference per SD (percentage points)", seq(-4, 12, 4))
}
eff <- function(ext = F) {
  a <- if (ext) ex else tc
  z <- a[c(1, 7, 6), ]
  forest(if (ext) "Hospital sampling checks" else "TCGA sampling checks", "Median paired differences and 95% intervals", paste0(c("Primary", "<U+2265>100 nuclei", "Tile weights"), "  (", z$n, ")"), z$median, z$low, z$high, if (ext) vio else teal, "High <U+2212> low P90 (<U+00B5>m<U+00B2>)", if (ext) seq(-10, 40, 10) else seq(-3, 12, 3), scale = .93)
}
pdat <- function(v) list(D[[v]][D$tp == 0], D[[v]][D$tp == 1])
teal <- "#008980"
vio <- "#7060AE"
warm <- "#CB503D"
gold <- "#E5A532"
salmon <- "#F37D61"
mint <- "#91D7C6"
blue <- "#307AA5"
sky <- "#8DC0D9"
ink <- "#192C42"
subtle <- "#435B70"

start <- function() {
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Arial", fg = ink, col = ink, col.axis = subtle, mgp = c(1.7, .35, 0), tcl = -.17, las = 1, cex = 1)
  plot.new()
  plot.window(c(0, 100), c(0, 100))
}
begin <- function(title, desc = "") {
  start()
  T0(3, 94, tolower(letter), ink, T, 1.48, 0)
  T0(11, 94, title, ink, T, 1.11, 0)
  T0(11, 86.5, desc, subtle, F, .87, 0)
}
radial <- function() {
  start()
  T0(3, 96, "a", ink, T, 1.48, 0)
  T0(11, 96, "Tile votes by TCGA patient", ink, T, 1.11, 0)
  T0(11, 91, "Clockwise from highest to lowest histologic score", subtle, F, .86, 0)
  k <- par("pin")[1] / par("pin")[2]
  X0 <- 50
  Y0 <- 50.5
  ord <- order(-A$score, A$case_id)
  v <- A$score[ord]
  n <- length(v)
  a <- seq(pi / 2 - .13, -3 * pi / 2 + .13, length.out = n + 1)
  ray <- function(i, l, h, co) {
    u <- c(a[i], a[i + 1] - .0005, a[i + 1] - .0005, a[i])
    z <- c(l, l, h, h)
    polygon(X0 + z * cos(u), Y0 + k * z * sin(u), col = co, border = NA)
  }
  ring <- function(rad, inner, co) {
    u <- c(as.vector(rbind(a[-(n + 1)], a[-1])), rev(a))
    z <- c(rep(rad, each = 2), rep(inner, n + 1))
    polygon(X0 + z * cos(u), Y0 + k * z * sin(u), col = co, border = NA)
  }
  ring(rep(34.5, n), 16, "#A3DED0")
  ring(16 + .185 * v, 16, teal)
  ring(rep(39, n), 36, sky)
  for (i in 1:n) {
    if (A$tmb[ord[i]] >= 10) ray(i, 36, 39, vio)
    if ((i - 1) %% 10 == 0) segments(X0 + 39.6 * cos(a[i]), Y0 + k * 39.6 * sin(a[i]), X0 + 41 * cos(a[i]), Y0 + k * 41 * sin(a[i]), col = subtle, lwd = .7)
  }
  T0(50, 54, "401", teal, T, 2.4)
  T0(50, 47, "patients", ink, F, 1.1)
  T0(rep(50, 3), Y0 + k * c(16, 25.25, 34.5), c("0", "50", "100"), subtle, F, .72)
  for (i in 1:4) {
    x <- 6 + 46 * ((i - 1) %% 2)
    y <- 10 - 5 * ((i - 1) %/% 2)
    points(x, y, pch = 15, col = c(teal, "#BCE8DD", vio, sky)[i], cex = 1.35)
    T0(x + 4, y, c("High tile vote", "Low tile vote", "High TMB", "Low TMB")[i], ink, F, .9, 0)
  }
}
stack <- function() {
  start()
  T0(3, 89, "b", ink, T, 1.48, 0)
  T0(11, 89, "Measured TMB by cohort", ink, T, 1.11, 0)
  for (j in 1:2) {
    y <- c(53, 22)[j]
    v <- list(A, D)[[j]]$tmb >= 10
    x <- 28 + 68 * mean(v)
    T0(3, y, c("TCGA", "Hospital")[j], ink, T, .93, 0)
    rect(28, y - 11, x, y + 11, col = vio, border = NA)
    rect(x + .5, y - 11, 96, y + 11, col = sky, border = NA)
    T0((28 + x) / 2, y, sum(v), wh, T)
    T0((96 + x) / 2, y, sum(!v), ink, T)
  }
}
flow <- function() {
  begin("Nuclear count eligibility", "TCGA   |   400 sampled pairs")
  b <- rd("TCGA/arms.csv")
  mm <- table(b$n[b$arm == "low"] >= 30, b$n[b$arm == "high"] >= 30)[2:1, 2:1]
  stopifnot(mm[1, 1] == 325)
  for (j in 1:2) T0(c(26, 74)[j], 76, c("Low-score tiles", "High-score tiles")[j], ink, T, .92)
  for (j in 1:2) {
    n <- if (j == 1) rowSums(mm) else colSums(mm)
    x <- c(24, 76)[j]
    ys <- c(69, 69 - 52 * n[1] / 400 - 5)
    bottom <- ys - 52 * n / 400
    for (i in 1:2) {
      rect(x - 1.6, bottom[i], x + 1.6, ys[i], col = c(teal, salmon)[i], border = NA)
      T0(x + c(-4, 4)[j], mean(c(ys[i], bottom[i])), n[i], ink, T, .93, 2 - j)
    }
    if (j == 1) lhs <- ys else rhs <- ys
  }
  for (i in 1:2) {
    for (j in 1:2) {
      dy <- mm[i, j] * 52 / 400
      u <- seq(0, 1, length.out = 120)
      yy <- lhs[i] + (rhs[j] - lhs[i]) * (3 * u^2 - 2 * u^3)
      polygon(26 + 48 * c(u, rev(u)), c(yy, rev(yy) - dy), col = mix(if (i == j) c(teal, salmon)[i] else gold, .54), border = wh, lwd = .6)
      lhs[i] <- lhs[i] - dy
      rhs[j] <- rhs[j] - dy
    }
  }
  T0(50, 48, "325", ink, T, 1.55)
  T0(50, 40, "both eligible", ink, F, .88)
  for (i in 1:3) {
    x <- c(6, 38, 67)[i]
    points(x, 5, pch = 15, col = c(teal, salmon, gold)[i])
    T0(x + 3, 5, c("<U+2265>30 nuclei", "<30 nuclei", "Discordant")[i], subtle, F, .83, 0)
  }
}
heat <- function() {
  begin("Paired assessment", "Counts by region meeting the 30-nucleus rule")
  for (i in 1:2) {
    y <- 59 - 26 * (i - 1)
    a <- list(c(325, 30, 32, 13), c(28, 4, 7, 6))[[i]]
    T0(3, y, c("TCGA", "Hospital")[i], ink, T, .88, 0)
    for (j in 1:4) {
      x <- 33 + 17 * (j - 1)
      rect(x - 8, y - 11, x + 8, y + 11, col = mix(c(teal, blue, gold, salmon)[j], .14 + .85 * a[j] / sum(a)), border = NA)
      T0(x, y, a[j], if (j == 1) wh else ink, T, 1.18)
      if (i == 2) T0(x, 14, c("Both", "Low only", "High only", "Neither")[j], ink, F, .78)
    }
  }
}
rain <- function(values, co, labs, title, desc, xlab, ref = 0) {
  begin(title, desc)
  ran <- range(unlist(values))
  w <- diff(ran)
  par(new = T, mar = c(2.9, 1.6, 3.7, 1.6))
  plot.new()
  plot.window(ran + c(-1, 1) * w * .065, c(0, 2.15))
  axis(1, cex.axis = .88, col = subtle)
  mtext(xlab, 1, 1.6, cex = .95)
  set.seed(9)
  for (j in 1:2) {
    y <- 2.15 - j
    a <- values[[j]]
    k <- density(a, from = min(a), to = max(a))
    cc <- co[j]
    polygon(c(k$x, rev(k$x)), c(y + .23 + .48 * k$y / max(k$y), rep(y + .23, length(k$x))), col = mix(cc, .32), border = NA)
    lines(k$x, y + .23 + .48 * k$y / max(k$y), col = cc, lwd = 1.55)
    segments(quantile(a, .25), y + .17, quantile(a, .75), y + .17, col = cc, lwd = 3)
    points(median(a), y + .17, pch = 21, col = cc, bg = "white", cex = .86)
    points(a, y + runif(length(a), -.11, .1), pch = 16, col = mix(cc, .72), cex = .43)
    T0(ran[1], y + .8, labs[j], cc, T, .87, 0)
  }
  abline(v = ref, col = subtle, lty = 2, lwd = .8)
}
boxes <- function(data, tit, desc, yl, lb, cols, cut = NULL) {
  begin(tit, desc)
  v <- na.omit(unlist(data))
  n <- length(data)
  axes(c(.42, n + .55), range(c(v, cut)) + c(-1, 1) * .09 * diff(range(v)), "", yl, 1:n, lab = lb)
  if (!is.null(cut)) abline(h = cut, lty = 2, col = warm)
  set.seed(224)
  for (j in 1:n) {
    z <- na.omit(data[[j]])
    co <- if (n == 4) c(blue, vio, blue, vio)[j] else c(teal, warm)[j]
    if (n == 4) {
      h <- density(z, from = min(z), to = max(z))
      u <- j - .04 - .38 * h$y / max(h$y)
      polygon(c(u, rep(j - .04, length(u))), c(h$x, rev(h$x)), col = mix(co, .34), border = NA)
      lines(u, h$x, col = co, lwd = 1.1)
    }
    if (n == 4) points(j + runif(length(z), .09, .36), z, pch = 16, col = mix(co, .64), cex = .56) else points(j + runif(length(z), -.24, .24), z, pch = 21, bg = mix(co, .62), col = wh, lwd = .45, cex = .88)
    q <- quantile(z, c(.25, .5, .75))
    segments(j, q[1], j, q[3], col = co, lwd = 3.2)
    points(j, q[2], pch = 21, col = co, bg = wh, cex = .85)
    mtext(paste0("n = ", length(z)), 1, 1.57, at = j, cex = .84, col = subtle)
  }
}

rose <- "#C44965"
plum <- "#7252A3"
ocean <- "#206899"
amber <- "#D78019"
stripe <- c(teal, ocean, amber, plum)
scatter <- function(x, y, title, xlab, ylab, co = teal, desc = NULL, equal = F) {
  ok <- complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]
  begin(title, sprintf("n = %d     |     Spearman <U+03C1> = %.3f", length(x), r(x, y)))
  pad <- function(x) range(x) + c(-1, 1) * diff(range(x)) * .045
  xl <- pad(x)
  yl <- pad(y)
  if (xlab == nn && ylab == pr) {
    xl <- c(25, 200)
    yl <- pad(na.omit(A$proliferation_10))
  }
  if (equal) xl <- yl <- pad(c(x, y))
  par(new = T, mar = c(2.95, 3.8, 4.65, 2.48))
  plot.new()
  plot.window(xl, yl)
  abline(h = pretty(yl, 4), v = pretty(xl, 4), col = "#EAF0F4", lwd = .65)
  axis(1, pretty(xl, 5), cex.axis = .86, lwd = .6)
  axis(2, pretty(yl, 4), cex.axis = .86, lwd = .6)
  mtext(xlab, 1, 1.58, cex = .96)
  mtext(ylab, 2, 2.53, las = 0, cex = .96)
  if (equal) abline(0, 1, lty = 2, col = subtle)
  big <- length(x) > 100
  points(x, y, pch = 21, bg = mix(co, if (big) .46 else .78), col = if (big) mix(co, .62) else wh, lwd = .55, cex = if (big) .69 else 1.02)
  par(xpd = NA)
  for (i in 1:2) {
    v <- if (i == 1) x else y
    h <- hist(v, breaks = seq(min(v), max(v), length.out = if (big) 23 else 12), plot = F)
    w <- diff(h$breaks)[1] * .46
    u <- h$counts / max(h$counts) * .104
    if (i == 1) {
      rect(h$mids - w, yl[2] + diff(yl) * .012, h$mids + w, yl[2] + diff(yl) * (.012 + u), col = mix(co, .77), border = NA)
    } else {
      rect(xl[2] + diff(xl) * .009, h$mids - w, xl[2] + diff(xl) * (.009 + .077 * u / .104), h$mids + w, col = mix(co, .77), border = NA)
    }
  }
  par(xpd = F)
}
forest <- function(title, desc, labs, val, lo, hi, co, xlab, xx = NULL, dig = 2, ref = 0, scale = 1) {
  begin(title, desc)
  T0(61, 77, "95% CI", subtle, T, .76)
  T0(96, 77, "Estimate", subtle, T, .76, 1)
  n <- length(val)
  p <- function(x) 39 + 44 * (x - min(xx)) / diff(range(xx))
  stopifnot(all(lo >= min(xx)), all(hi <= max(xx)))
  cc <- if (n == 4) stripe else if (grepl("checks", title)) c(teal, ocean, plum) else c(teal, amber, plum)
  yy <- seq(65, 26, length.out = n)
  for (i in 1:n) rect(3, yy[i] - 5.9, 97, yy[i] + 5.9, col = mix(cc[i], .066), border = NA)
  for (v in xx) {
    segments(p(v), 17, p(v), 73, col = if (v == 0) subtle else pale, lty = if (v == 0) 2 else 1, lwd = .75)
    T0(p(v), 12, format(round(v, 3), trim = T), subtle, F, .78)
  }
  for (i in 1:n) {
    y <- yy[i]
    T0(4, y, labs[i], ink, F, .91 * scale, 0)
    segments(p(lo[i]), y, p(hi[i]), y, col = cc[i], lwd = 2)
    segments(p(c(lo[i], hi[i])), y - 1.4, p(c(lo[i], hi[i])), y + 1.4, col = cc[i])
    points(p(val[i]), y, pch = c(21, 23, 22, 24)[i], bg = cc[i], col = wh, cex = 1.21, lwd = .6)
    T0(96, y, sprintf(paste0("%.", dig, "f"), val[i]), ink, T, .88, 1)
  }
  T0(52, 4, xlab, ink, F, .9)
}
water <- function(a, t) {
  d <- sort(a$diff)
  n <- length(d)
  begin(t, sprintf("%d of %d pairs above zero    |    Median %+.2f <U+00B5>m<U+00B2>", sum(d > 0), n, median(d)))
  axes(c(0, n + 1), c(-1, 1) * max(abs(c(X$diff, Y$diff))) * 1.06, "Patients ordered by paired difference", "High <U+2212> low P90 (<U+00B5>m<U+00B2>)", unique(c(1, round(n * (1:4) / 4))))
  x <- seq_along(d)
  w <- if (n > 100) .51 else .42
  rect(x - w, 0, x + w, d, col = ifelse(d > 0, teal, rose), border = NA)
  abline(h = 0, col = ink, lwd = .8)
}
stability <- function(key, title, ylabel, ylim, mult = 1) {
  begin(title, "399 eligible cases   |   500 paired draws")
  axes(c(.6, 4.4), ylim, "Tiles per sample", ylabel, 1:4, lab = c(8, 16, 32, 64))
  one <- key == "fraction"
  for (j in if (one) 1 else 1:2) {
    s <- ss[ss$subset == c("available", "common")[j], ]
    u <- matrix(s[[key]] * mult, nrow = 3)
    stopifnot(all(u >= ylim[1]), all(u <= ylim[2]), all(s$size == rep(c(8, 16, 32, 64), each = 3)))
    co <- c(teal, plum)[j]
    x <- 1:4 + if (one) 0 else c(-.048, .048)[j]
    if (one) {
      rect(x - .24, u[1, ], x + .24, u[3, ], col = mix(ocean, .26), border = NA)
      segments(x - .24, u[2, ], x + .24, u[2, ], col = ocean, lwd = 2)
      T0(x, u[1, ] - 1.55, sprintf("%.1f%%", u[2, ]), ocean, T, .84)
    } else {
      polygon(c(x, rev(x)), c(u[1, ], rev(u[3, ])), col = mix(co, .17), border = NA)
      lines(x, u[2, ], col = co, lwd = 1.5, lty = j)
      segments(x, u[1, ], x, u[3, ], col = co)
      points(x, u[2, ], pch = c(21, 22)[j], bg = co, col = wh, cex = .92)
    }
  }
  if (!one) legend(if (key == "rho") "topleft" else "topright", legend = c("Available", "Common"), pch = c(16, 15), col = c(teal, plum), cex = .78, bty = "n")
}
pt <- function(v, t, y, desc) {
  begin(t, desc)
  z <- lapply(pdat(v), function(a) sort(na.omit(a)))
  rg <- range(unlist(z))
  axes(c(.47, 2.53), rg + c(-1, 1) * diff(rg) * .09, "", y, 1:2, lab = c("Unreported", "Detected"))
  for (j in 1:2) {
    a <- z[[j]]
    co <- c(ocean, rose)[j]
    q <- quantile(a, c(.25, .5, .75))
    rect(j - .31, q[1], j + .31, q[3], col = mix(co, .12), border = NA)
    segments(j - .31, q[2], j + .31, q[2], col = co, lwd = 1.7)
    dx <- numeric(length(a))
    for (i in seq_along(a)) {
      cand <- c(0, as.vector(rbind(1:20, -(1:20))))
      ix <- seq_len(i - 1)
      close <- ix[abs(a[ix] - a[i]) < .045 * diff(rg)]
      dx[i] <- setdiff(cand, dx[close])[1]
    }
    points(j + dx * min(.062, .28 / max(abs(dx))), a, pch = 21, bg = mix(co, .82), col = wh, cex = .91, lwd = .55)
    mtext(paste0("n = ", length(a)), 1, 1.57, at = j, cex = .84, col = subtle)
  }
}

sets <- list()
sets$F1 <- list(patient_votes = radial, TMB_counts = stack, scores = NULL, nuclear_flow = flow, paired_yield = heat, ROC = roc, TMB_groups = function() boxes(list(A$score[A$tmb < 10], A$score[A$tmb >= 10], D$score[D$tmb < 10], D$score[D$tmb >= 10]), "Scores by measured TMB", "Dashed line at the 50% voting threshold", sc, c("TCGA L", "TCGA H", "Hosp. L", "Hosp. H"), c(teal, teal, vio, vio), 50))
sets$F1[[3]] <- function() {
  start()
  T0(3, 95, "c", ink, T, 1.48, 0)
  T0(11, 95, "TCGA score distribution", ink, T, 1.11, 0)
  h <- function(v) hist(v, breaks = seq(0, 100, 5), plot = F)$counts
  a <- h(A$score)
  b <- h(A$score[A$tmb < 10])
  axes(c(0, 100), c(0, 1.24 * max(a)), sc, "TCGA patients")
  x <- seq(2.5, 98, 5)
  rect(x - 2.32, 0, x + 2.32, a, col = vio, border = NA)
  rect(x - 2.32, 0, x + 2.32, b, col = sky, border = NA)
  abline(v = median(A$score), lty = 2, col = warm, lwd = 1.6)
  T0(97, max(a) * 1.1, sprintf("Median %.1f%%", median(A$score)), warm, T, .91, 1)
}
sets$F4 <- list(
  RNA = function() scatter(A$score, A$proliferation_10, "TCGA bulk RNA", sc, pr),
  Ki67 = function() scatter(D$score, D$ki, "Hospital Ki-67", sc, "Ki-67 labeling (%)", vio),
  correlations = NULL, partial = NULL
)
sets$F4[[3]] <- function() {
  begin("RNA signature correlations", "TCGA   |   398 patients   |   Spearman <U+03C1>")
  z <- cbind(rna$spearman, rna$partial_spearman_tmb)
  stopifnot(all(z >= 0 & z <= .4))
  pal <- colorRampPalette(c("#F2F5FA", "#A5DECF", "#198F91", "#244579"))(401)
  for (j in 1:2) {
    x <- c(56, 82)[j]
    T0(x, 75, c("Crude", "TMB-adjusted")[j], ink, T, .84)
    for (i in 1:4) {
      y <- 64 - (i - 1) * 14
      if (j == 1) T0(4, y, sig[i], ink, F, .93, 0)
      rect(x - 12.5, y - 6.45, x + 12.5, y + 6.45, col = pal[1 + round(z[i, j] * 1000)], border = NA)
      T0(x, y, sprintf("%.3f", z[i, j]), if (z[i, j] > .25) wh else ink, T, 1.02)
    }
  }
  for (i in 1:400) rect(43 + (i - 1) * .13, 9, 43 + i * .13, 12, col = pal[i], border = pal[i], lwd = .22)
  T0(seq(43, 95, length.out = 5), 4.8, c("0", "0.1", "0.2", "0.3", "0.4"), subtle, F, .79)
}
sets$F4[[4]] <- function() {
  begin("Correlation estimates", "Case bootstrap   |   95% confidence intervals")
  for (i in 1:2) {
    x <- c(7, 46)[i]
    points(x, 76, pch = c(21, 23)[i], bg = c(teal, rose)[i], col = NA, cex = 1.12)
    T0(x + 4, 76, c("Crude", "TMB-adjusted")[i], ink, F, .87, 0)
  }
  p <- function(v) 39 + 55 * (v + .1) / .6
  for (t in seq(-.1, .5, .1)) {
    segments(p(t), 16, p(t), 70, col = if (abs(t) < .001) subtle else pale, lty = if (abs(t) < .001) 2 else 1)
    T0(p(t), 11, sprintf("%.1f", t), subtle, F, .78)
  }
  for (i in 1:4) {
    y <- 64 - (i - 1) * 14
    T0(4, y, sig[i], ink, F, .89, 0)
    for (j in 1:2) {
      a <- rna[i, ]
      v <- if (j == 1) c(a$ci_lo, a$spearman, a$ci_hi) else c(a$partial_ci_lo, a$partial_spearman_tmb, a$partial_ci_hi)
      stopifnot(min(v) >= -.1, max(v) <= .5)
      b <- y + c(2.3, -2.3)[j]
      co <- c(teal, rose)[j]
      segments(p(v[1]), b, p(v[3]), b, col = co, lwd = 1.65)
      points(p(v[2]), b, pch = c(21, 23)[j], col = wh, bg = co, lwd = .55, cex = 1.03)
    }
  }
  T0(66, 4, "Spearman <U+03C1>", ink, F, .9)
}
sets$F5 <- list(
  Hover_RNA = function() scatter(A$hover, A$proliferation_10, "HoVer-NeXt and RNA", nn, pr),
  CellViT_RNA = function() scatter(A$cellvit, A$proliferation_10, "CellViT-SAM-H and RNA", nn, pr, vio),
  Hover_model = function() model(1), CellViT_model = function() model(2)
)

sets$S1 <- list(TCGA_pair = function() water(X, "TCGA paired differences"), hospital_pair = function() water(Y, "Hospital paired differences"), TCGA_checks = function() eff(), hospital_checks = function() eff(T))
sets$S2 <- list(
  agreement = function() scatter(A$hover, A$cellvit, "Between-method comparison", "HoVer-NeXt P90 (<U+00B5>m<U+00B2>)", "CellViT-SAM-H P90 (<U+00B5>m<U+00B2>)", teal, NULL, T),
  yield = function() stability("fraction", "Paired evaluability", "Evaluable pairs (%)", c(80, 102), 100),
  rank = function() stability("rho", "Rank repeatability", "Spearman <U+03C1>", c(.6, 1)),
  difference = function() stability("median_absolute", "Absolute discrepancy", "Median absolute gap (<U+00B5>m<U+00B2>)", c(1, 12))
)
sets$S3 <- list(
  score_tp53 = function() pt("score", "TP53 and score", sc, "Hospital cohort   |   q = 0.653"),
  P90_tp53 = function() pt("p90", "TP53 and nuclear area", nn, "Hospital cohort   |   q = 0.173"),
  delta_tp53 = function() pt("delta", "TP53 and paired contrast", "High <U+2212> low P90 (<U+00B5>m<U+00B2>)", "Hospital cohort   |   q = 1.000"),
  Ki67_P90 = function() scatter(D$p90, D$ki, "Ki-67 and nuclear area", nn, "Ki-67 labeling (%)", vio)
)
sets$S4 <- list(
  adjusted = function() forest("Adjusted RNA models", "370 TCGA patients   |   Site fixed effects", sig, adj$beta / 10, adj$low / 10, adj$high / 10, teal, "Signature change per 10 score points", seq(-.05, .2, .05), 3),
  color = NULL,
  hover_site = function() model(1, T), cellvit_site = function() model(2, T)
)
sets$S4[[2]] <- function() rain(list(100 * color$minus20_shift, 100 * color$plus20_shift), c(blue, warm), c("Saturation <U+2212>20%", "Saturation +20%"), "Color sensitivity", "TCGA   |   401 patients in each condition", "Change in score (percentage points)")
W <- 3.56
H <- 2.69
dir.create("Figures", showWarnings = FALSE)
saveplot <- function(k, fmt = "pdf") {
  g <- sets[[k]]
  path <- paste0("Figures/", k)
  file <- file.path(out, paste0(path, ".", fmt))
  mat <- if (k == "F1") rbind(c(1, 2), c(1, 3), c(4, 5), c(6, 7)) else matrix(seq_along(g), ncol = 2, byrow = T)
  heights <- if (k == "F1") c(.54, .88, 1, 1) else rep(1, nrow(mat))
  w <- 2 * W
  h <- H * sum(heights)
  switch(fmt,
    pdf = cairo_pdf(file, width = w, height = h, pointsize = 9, family = "Arial", bg = "white"),
    png = ragg::agg_png(file, width = w, height = h, units = "in", res = 400, pointsize = 9, background = "white"),
    tiff = ragg::agg_tiff(file, width = w, height = h, units = "in", res = 600, pointsize = 9, compression = "lzw", background = "white")
  )
  layout(mat, heights = heights)
  for (i in seq_along(g)) {
    letter <<- letters[i]
    g[[i]]()
  }
  invisible(dev.off())
}
for (k in names(sets)) {
  saveplot(k)
  if ("--raster" %in% args) for (fmt in c("png", "tiff")) saveplot(k, fmt = fmt)
}
