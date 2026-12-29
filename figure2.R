# Optional. Local, authorised display tiles and masks only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
setwd(file.path(args[1], "Figure2"))
library(grid)
options(warn = 1)
dir.create("Panels", showWarnings = FALSE)
tab <- read.csv("Masks/tiles.csv")
cells <- read.csv("Masks/nuclei.csv")
paths <- jsonlite::fromJSON("Masks/contours.json", simplifyVector = FALSE)
paths <- split(paths, vapply(paths, function(z) z[[1]], ""))
stopifnot(nrow(tab) == 32, all(as.logical(tab$match)), sum(tab$kept) == nrow(cells))
nav <- "#142C42"
mut <- "#425E71"
teal <- "#00847C"
vi <- "#7350A0"
coral <- "#C74738"
cyan <- "#34F5DF"
gold <- "#FFD553"
white <- "#FFFFFF"
groups <- c("TCGA_low", "TCGA_high", "Hospital_low", "Hospital_high")
sel <- do.call(rbind, lapply(groups, function(key) {
  a <- tab[startsWith(tab$tile, key), ]
  v <- subset(cells, tile %in% a$tile & type == 1)
  p <- unname(quantile(v$area, .9))
  aa <- subset(a, neoplastic >= 15)
  t <- aa[which.min(abs(aa$P90 - p)), ]
  q <- subset(v, tile == t$tile)
  pos <- expand.grid(x = seq(16, 368, 8), y = seq(16, 368, 8))
  n <- apply(pos, 1, function(pt) sum(abs(q$x - pt[1] - 64) < 51 & abs(q$y - pt[2] - 64) < 51))
  i <- which.max(n - ((pos$x - 192)^2 + (pos$y - 192)^2) / 1e6)
  data.frame(t, pooled = p, total = nrow(v), left = pos$x[i], top = pos$y[i])
}))
stopifnot(max(abs(sel$pooled[c(2, 4)] - sel$pooled[c(1, 3)] - c(4.544886, 6.92044))) < .0001)
write.csv(sel, "Selected_regions.csv", row.names = F)
mm <- function(x) unit(x, "mm")
vp <- function(x, y, w, h) pushViewport(viewport(x = mm(x), y = unit(1, "npc") - mm(y), width = mm(w), height = mm(h), just = c("left", "top"), xscale = c(0, w), yscale = c(h, 0), clip = "on"))
tx <- function(x, y, t, size = 8, c = nav, b = F, just = "left") grid.text(t, x, y, default.units = "native", just = c(just, "centre"), gp = gpar(fontfamily = "Arial", fontsize = size, col = c, fontface = if (b) 2 else 1))
ln <- function(x, y, X, Y, c = nav, l = 1, d = 1) grid.segments(x, y, X, Y, default.units = "native", gp = gpar(col = c, lwd = l, lineend = "butt", lty = d))
bx <- function(x, y, w, h, fill = NA, c = NA, l = 1) grid.rect(x + w / 2, y + h / 2, w, h, default.units = "native", gp = gpar(fill = fill, col = c, lwd = l))
dot <- function(x, y, r, c, border = NA) grid.circle(x, y, r = mm(r), default.units = "native", gp = gpar(fill = c, col = border, lwd = .6))
fld <- function(nm, x, y, size, off = c(0, 0), side = 512, outline = F, alltypes = F) {
  vp(x, y, size, size)
  im <- jpeg::readJPEG(paste0("images/", nm, ".jpg"))
  ii <- seq_len(side / 2)
  grid.raster(im[ii + off[2] / 2, ii + off[1] / 2, , drop = F], width = unit(1, "npc"), height = unit(1, "npc"), interpolate = T)
  if (outline) {
    for (z in paths[[nm]]) {
      if (!alltypes && z[[3]] != 1) next
      xx <- (unlist(z[[4]]) - off[1]) * size / side
      yy <- (unlist(z[[5]]) - off[2]) * size / side
      if (min(xx) > size || max(xx) < 0 || min(yy) > size || max(yy) < 0) next
      cc <- c(cyan, gold, "#FF8997", "#F9F9FF", "#80B6FF")[z[[3]]]
      grid.lines(xx, yy, default.units = "native", gp = gpar(col = "#182036", lwd = if (side == 512) .95 else 1.5))
      grid.lines(xx, yy, default.units = "native", gp = gpar(col = cc, lwd = if (side == 512) .52 else .9))
    }
  }
  popViewport()
}
bar <- function(x, y, s, len, k, side = 512) {
  w <- len * s / (side * k / 2)
  ln(x, y, x + w, y, "#182336", 3.5)
  ln(x, y, x + w, y, white, 1.95)
}
panel <- function(i) {
  a <- sel[i, ]
  cool <- i %% 2 == 1
  co <- if (cool) teal else vi
  tx(2, 4, letters[i], 13, nav, T)
  tx(8, 4, paste(a$cohort, if (cool) " /  Low score" else " /  High score"), 9.6, nav, T)
  tx(87, 4, sprintf("Tile %d / 8", a$draw + 1), 7.4, mut, F, "right")
  ln(2, 8, 87, 8, co, 1.5)
  x <- 2
  y <- 10
  s <- 54
  q <- 26.4
  xx <- 60.6
  fld(a$tile, x, y, s)
  l <- x + a$left * s / 512
  t <- y + a$top * s / 512
  w <- s / 4
  for (j in 1:2) {
    ln(l + w, t + (j - 1) * w, x + s, y + (j - 1) * s, "#273241", 1.05)
    ln(l + w, t + (j - 1) * w, x + s, y + (j - 1) * s, "white", .68)
  }
  bx(l, t, w, w, NA, nav, 2.1)
  bx(l, t, w, w, NA, gold, 1.24)
  bar(4, 62, s, 25, a$mpp_x)
  for (j in 0:1) {
    yp <- y + j * (s - q)
    fld(a$tile, xx, yp, q, c(a$left, a$top), 128, j == 1)
    bx(xx, yp, q, q, NA, if (j == 0) "#BE8823" else teal, .65)
    bar(xx + 1.3, yp + q - 1.5, q, 10, a$mpp_x, 128)
  }
  tx(2, 68.5, sprintf("Pooled P90   %.1f <U+00B5>m<U+00B2>", a$pooled), 8.4, co, T)
  tx(87, 68.5, sprintf("%d nuclei across 8 tiles", a$total), 7.4, mut, F, "right")
}
ad <- function(n) read.csv(file.path("../", n, "paired.csv"))$p90
vals <- list(na.omit(ad("TCGA")), na.omit(ad("Hospital")))
ef <- rbind(read.csv("../TCGA/effects.csv")[1, ], read.csv("../Hospital/effects.csv")[1, ])
stopifnot(max(abs(sapply(vals, median) - ef$median)) < 1e-6)
stat <- function(i) {
  tx(2, 5, letters[i], 13, nav, T)
  tx(8, 5, if (i == 5) "Within-slide differences" else "Median differences", 9.4, nav, T)
  tx(8, 11, if (i == 5) "Each dot represents one evaluable case" else "Patient bootstrap  <U+00B7>  95% confidence intervals", 7.4, mut)
  pos <- if (i == 5) function(v) 8 + (v + 80) * .47 else function(v) 7 + v * 5.25
  stopifnot(max(abs(unlist(vals))) < 85)
  ticks <- if (i == 5) c(-75, -50, -25, 0, 25, 50, 75) else seq(0, 15, 5)
  for (m in ticks) {
    x <- pos(m)
    ln(x, if (i == 5) 19 else 17, x, 54, if (m == 0) mut else "#DFE8ED", .65, if (m == 0) 2 else 1)
    tx(x, 57.4, m, 7, mut, F, "centre")
  }
  set.seed(298)
  for (j in 1:2) {
    v <- vals[[j]]
    u <- ef[j, ]
    y <- 17 + (j - 1) * 19
    co <- c(teal, vi)[j]
    if (i == 5) {
      d <- density(v, from = min(v), to = max(v))
      grid.polygon(c(pos(d$x), rev(pos(d$x))), c(y + 9 - 7.4 * d$y / max(d$y), rep(y + 9, length(d$x))), default.units = "native", gp = gpar(fill = adjustcolor(co, .26), col = NA))
      grid.lines(pos(d$x), y + 9 - 7.4 * d$y / max(d$y), default.units = "native", gp = gpar(col = co, lwd = 1.2))
      ln(pos(quantile(v, .25)), y + 10, pos(quantile(v, .75)), y + 10, co, 2.7)
      dot(pos(median(v)), y + 10, .79, white, co)
      dot(pos(v), y + runif(length(v), 11.7, 16), .34, adjustcolor(co, .72))
      tx(4, y, sprintf("%s   %d/%d above zero", c("TCGA", "Hospital")[j], sum(v > 0), length(v)), 7.3, co, T)
    } else {
      tx(9, y + 3, paste0(c("TCGA", "Hospital")[j], "   n = ", length(v)), 7.8, nav, T)
      tx(86, y + 3, sprintf("+%.2f  (%.2f<U+2013>%.2f)", u$median, u$low, u$high), 7.9, co, T, "right")
      ln(pos(u$low), y + 11, pos(u$high), y + 11, co, 1.8)
      for (b in c(u$low, u$high)) ln(pos(b), y + 9.5, pos(b), y + 12.5, co, 1.25)
      dot(pos(u$median), y + 11, 1.6, co, white)
    }
  }
  tx(45, 63, "Nuclear area P90, high <U+2212> low (<U+00B5>m<U+00B2>)", 8, nav, F, "centre")
}
key <- function() {
  bx(0, 0, 180, 10, "#EDF4F5")
  bx(3, 3, 4, 4, NA, "#C59225", 1.2)
  tx(9, 5, "Matched detail above and below", 7.4, nav)
  dot(68, 5, 1.7, "#463657")
  dot(68, 5, 1.1, NA, cyan)
  tx(72, 5, "Predicted neoplastic nuclei", 7.4, nav)
  tx(177, 5, "Scale bars   25 <U+00B5>m  /  10 <U+00B5>m insets", 7.4, nav, T, "right")
}
open <- function(path, w, h, fmt) {
  file <- paste0(path, ".", fmt)
  switch(fmt,
    pdf = grDevices::cairo_pdf(file, width = w / 25.4, height = h / 25.4, family = "Arial"),
    png = ragg::agg_png(file, width = w, height = h, units = "mm", res = 400, background = "white"),
    tiff = ragg::agg_tiff(file, width = w, height = h, units = "mm", res = 600, background = "white", compression = "lzw")
  )
  grid.newpage()
}
for (fmt in c("pdf", "png", "tiff")) {
  open("Figure_2", 180, 223, fmt)
  for (i in 1:6) {
    vp((i - 1) %% 2 * 90, c(0, 72, 156)[ceiling(i / 2)], 90, if (i < 5) 72 else 67)
    if (i <= 4) panel(i) else stat(i)
    popViewport()
  }
  vp(0, 145, 180, 10)
  key()
  popViewport()
  dev.off()
  if (fmt != "tiff") {
    for (i in 1:6) {
      h <- if (i <= 4) 72 else 67
      open(paste0("Panels/F2", letters[i]), 90, h, fmt)
      vp(0, 0, 90, h)
      if (i <= 4) panel(i) else stat(i)
      popViewport()
      dev.off()
    }
  }
}
