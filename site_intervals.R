# Post hoc variance audit only. Same observations, same linear predictors.
library(sandwich)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
setwd(args[1])
dst <- src <- "./"
rows <- list()
check <- function(model, d, f, terms, original) {
  fit <- lm(f, data = d)
  G <- length(unique(d$tss))
  se <- sqrt(diag(vcovCL(fit, cluster = d$tss, type = "HC1", cadjust = TRUE, fix = FALSE))[terms])
  b <- coef(fit)[terms]
  stopifnot(max(abs(b - original)) < 1e-9)
  leave <- sapply(unique(d$tss), function(s) coef(lm(f, data = d[d$tss != s, ]))[terms])
  leave <- matrix(leave, nrow = length(terms))
  data.frame(model = model, n = nrow(d), sites = G, term = terms, beta = b, cluster_se = se, low = b - qt(.975, G - 1) * se, high = b + qt(.975, G - 1) * se, omit_min = apply(leave, 1, min), omit_max = apply(leave, 1, max), row.names = NULL)
}
d <- read.csv(paste0(src, "flow.csv"), colClasses = c(tss = "character"))
d <- d[as.logical(d$eligible), ]
r <- read.csv(paste0(src, "conditional.csv"))
for (id in unique(r$model[r$family != "descriptive"])) {
  z <- r[r$model == id, ]
  a <- d
  for (v in setdiff(z$term, c("TP53", "smoke_ever"))) a[[v]] <- as.numeric(scale(a[[v]])) * sqrt(nrow(a) / (nrow(a) - 1))
  sel <- z$family != "descriptive"
  rows[[id]] <- check(id, a, reformulate(c(z$term, "factor(tss)"), z$outcome[1]), z$term[sel], z$beta[sel])
}
x <- read.csv("rna_gene_set_scores.csv", colClasses = c(tss = "character"))
x <- x[complete.cases(x[, c("purity", "smoke_ever")]), ]
x <- x[ave(x$raw, x$tss, FUN = length) > 1, ]
rows[["rna"]] <- check("proliferation_10", x, proliferation_10 ~ raw + tmb_score + purity + smoke_ever + factor(tss), "raw", read.csv(paste0(dst, "rna_adjusted.csv"))$beta[1])
out <- do.call(rbind, rows)
write.csv(out, paste0(dst, "site_sensitivity.csv"), row.names = FALSE)
print(out[, c("model", "term", "beta", "low", "high", "omit_min", "omit_max")], digits = 3)
