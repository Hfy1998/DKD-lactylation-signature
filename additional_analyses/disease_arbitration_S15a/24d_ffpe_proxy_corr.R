# 24d_ffpe_proxy_corr.R ----
# FFPE (GSE273763) signature-score vs tubular/fibrosis proxies under the two
# matrix-M calibers (log2CPM primary, median-of-ratios sensitivity); Spearman
# with asymptotic P (exact = FALSE). Companion to 24 (Table S15a). Run from
# the project root. Output: results/aux/gse273763_proxy_corr.csv
suppressWarnings(suppressMessages({ library(data.table) }))
fm <- fread("results/frozen/final_model_coefficients.csv")
bh <- setNames(fm$canonical_deviance, fm$term)
zrow <- function(v) (v - mean(v)) / sd(v)
M <- read.table(gzfile("data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz"),
                sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
colnames(M) <- gsub("\\s+", "", colnames(M))
M <- as.matrix(M); storage.mode(M) <- "numeric"
stopifnot(ncol(M) == 63)
norm_cpm <- function(m) log2(t(t(m) / colSums(m)) * 1e6 + 1)
norm_mor <- function(m) {
  g <- m[rowSums(m > 0) == ncol(m), , drop = FALSE]
  ref <- exp(rowMeans(log(g)))
  size <- apply(sweep(g, 1, ref, "/"), 2, median)
  log2(sweep(m, 2, size, "/") + 1)
}
mk <- function(mx) {
  g <- function(x) if (x %in% rownames(mx)) as.numeric(mx[x, ]) else NA
  list(tub = (scale(g("LRP2")) + scale(g("CUBN"))) / 2,
       fib = (scale(g("COL1A1")) + scale(g("COL3A1"))) / 2)
}
score <- function(mx) bh[["(Intercept)"]] + bh[["PDK2"]] * zrow(mx["PDK2", ]) +
                    bh[["PDK4"]] * zrow(mx["PDK4", ])
rows <- list()
for (spec in list(list(tag = "log2CPM", mx = norm_cpm(M)),
                  list(tag = "medianRatio", mx = norm_mor(M)))) {
  sc <- score(spec$mx); pr <- mk(spec$mx)
  for (v in c("tub", "fib")) {
    rho <- suppressWarnings(cor(sc, pr[[v]], method = "spearman"))
    pv <- suppressWarnings(cor.test(sc, pr[[v]], method = "spearman", exact = FALSE)$p.value)
    ana <- paste0("score_vs_", v, "_GSE273763")
    if (spec$tag == "medianRatio") ana <- paste0(ana, "_medianRatio")
    rows[[length(rows) + 1]] <- data.frame(analysis = ana,
      estimate = round(rho, 3), lo = NA, hi = NA, n1 = ncol(M), n2 = NA,
      p = sprintf("%.4g", pv),
      note = paste0("FFPE matrix M, ", spec$tag, " caliber; Spearman exact = FALSE"))
  }
}
out <- rbindlist(rows); fwrite(out, "results/aux/gse273763_proxy_corr.csv")
print(out)
cat("FFPE_PROXY_DONE\n")
