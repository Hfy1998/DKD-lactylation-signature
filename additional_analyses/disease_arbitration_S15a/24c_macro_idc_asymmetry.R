# 24c_macro_idc_asymmetry.R ----
# Is the PDK2-macrophage coupling macrophage-specific, or a general
# myeloid/tissue-composition effect? Tests the PDK2-macrophage correlation
# against the PDK2-iDC and PDK2-DC correlations (dependent overlapping
# correlations: bootstrap 10k, seed 42), and partial
# versions controlling tubular-content and fibrosis proxies, in the training
# cohort and the RNA-seq replication GSE142025.
# Run from the project root. Output: results/aux/macro_idc_asymmetry.csv
suppressWarnings(suppressMessages({
  library(data.table); library(GSVA)
}))
set.seed(42)

hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bhf <- setNames(fm$canonical_deviance, fm$term)
zrows <- function(m) t(apply(m, 1, function(r) (r - mean(r)) / sd(r)))
sig_of <- function(e) {
  hg <- intersect(hub, rownames(e))
  Xv <- t(zrows(e[hg, , drop = FALSE]))
  as.vector(Xv %*% bhf[hg] + bhf[["(Intercept)"]])
}
mk_proxies <- function(e) {
  g <- function(x) if (x %in% rownames(e)) as.numeric(e[x, ]) else NA
  tub <- (scale(g("LRP2")) + scale(g("CUBN"))) / 2
  fib <- (scale(g("COL1A1")) + scale(g("COL3A1"))) / 2
  list(tub = tub, fib = fib)
}
# ppcor semantics (as in 24_disease_arbitration.R): x, y and the covariates are
# ranked, the ranks of x and y are regressed on the covariate ranks, and the
# Pearson correlation of the residual vectors is the partial Spearman rho; its
# two-sided P value uses the t approximation with df = n - k - 2.
partial_spearman <- function(x, y, ...) {
  rk <- rank; d2 <- data.frame(x = rk(x), y = rk(y), ...)
  k <- length(list(...))
  r1 <- residuals(lm(x ~ ., d2[, setdiff(names(d2), "y"), drop = FALSE]))
  r2 <- residuals(lm(y ~ ., d2[, setdiff(names(d2), "x"), drop = FALSE]))
  rho <- cor(r1, r2, method = "pearson"); dfs <- length(x) - k - 2
  list(rho = rho, p = 2 * pt(-abs(rho * sqrt(dfs / (1 - rho^2))), dfs), df = dfs)
}

ev <- new.env(); load("data/signature_collection.rda", envir = ev)
scoll <- get("signature_collection", envir = ev)
cn <- grep("_Bindea_et_al$", names(scoll), value = TRUE)
cn <- setdiff(cn, c("SW480_cancer_cells_Bindea_et_al"))
gsets <- scoll[cn]; names(gsets) <- sub("_Bindea_et_al$", "", cn)
bindea_cells <- c("B_cells","T_cells","T_helper_cells","Tcm","Tem","Th1_cells","Th2_cells","TFH",
  "CD8_T_cells","Cytotoxic_cells","NK_cells","NK_CD56dim_cells","DC","iDC","Eosinophils",
  "Macrophages","Mast_cells","Neutrophils")
sig18 <- gsets[intersect(bindea_cells, names(gsets))]
sig18 <- lapply(sig18, function(x) unique(toupper(x)))
ss_of <- function(e) {
  par <- ssgseaParam(exprData = e, geneSets = sig18, normalize = TRUE)
  gsva(par, verbose = FALSE)
}

boot_diff <- function(v1, v2, v3, B = 10000) { # v2/v3 correlate with v1; diff of spearman rhos
  n <- length(v1)
  d <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    r2 <- suppressWarnings(cor(v1[idx], v2[idx], method = "spearman"))
    r3 <- suppressWarnings(cor(v1[idx], v3[idx], method = "spearman"))
    if (is.na(r2) || is.na(r3)) NA else r2 - r3
  })
  d <- d[!is.na(d)]
  p <- 2 * min(mean(d <= 0), mean(d >= 0))
  c(quantile(d, .025), quantile(d, .975), p)
}

out <- list(); i <- 0
add <- function(df) { i <<- i + 1; out[[i]] <<- df }

run_cohort <- function(label, e, pdk2) {
  ss <- ss_of(e)
  mac <- as.numeric(ss["Macrophages", ]); idc <- as.numeric(ss["iDC", ]); dc <- as.numeric(ss["DC", ])
  n <- length(pdk2)
  pr <- mk_proxies(e)
  for (other in c("iDC", "DC")) {
    v_other <- if (other == "iDC") idc else dc
    r1 <- suppressWarnings(cor(pdk2, mac, method = "spearman"))
    r2 <- suppressWarnings(cor(pdk2, v_other, method = "spearman"))
    rab <- suppressWarnings(cor(mac, v_other, method = "spearman"))
    bd <- boot_diff(pdk2, mac, v_other)
    add(data.frame(cohort = label, analysis = paste0("PDK2mac_vs_PDK2", other),
                   rho_macro = round(r1, 3), rho_other = round(r2, 3),
                   diff = round(r1 - r2, 3), boot_lo = round(bd[1], 3), boot_hi = round(bd[2], 3),
                   boot_p = signif(bd[3], 3), 
                   n = n, note = "dependent overlapping correlations", stringsAsFactors = FALSE))
    # partial versions controlling tubular-content and fibrosis proxies
    if (!any(is.na(pr$tub))) {
      r1p <- partial_spearman(pdk2, mac, tub = rank(pr$tub), fib = rank(pr$fib))
      r2p <- partial_spearman(pdk2, v_other, tub = rank(pr$tub), fib = rank(pr$fib))
      add(data.frame(cohort = label, analysis = paste0("PDK2mac_vs_PDK2", other, "_partial"),
                     rho_macro = round(r1p$rho, 3), rho_other = round(r2p$rho, 3),
                     diff = round(r1p$rho - r2p$rho, 3), boot_lo = NA, boot_hi = NA,
                     boot_p = NA,
                     n = n, note = sprintf("partial Spearman controlling tubule and fibrosis; P from t approximation, df = %d: macrophage %.3g, %s %.3g",
                                           r1p$df, r1p$p, other, r2p$p), stringsAsFactors = FALSE))
    }
  }
}

# training
te <- as.matrix(readRDS("data/GSE96804_expr_symbol.rds"))
run_cohort("GSE96804_train", te, as.numeric(te["PDK2", ]))

# GSE142025
e14 <- readRDS("data/GSE142025_expr.rds")
ml <- readLines("data/GSE142025_meta.txt", warn = FALSE)
cl <- function(l) trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", l), "\t", fixed = TRUE)[[1]]))
p14 <- data.frame(gsm = cl(ml[grepl("^!Sample_geo_accession", ml)][1]),
                  group = sub("^group:\\s*", "", cl(ml[grepl("^!Sample_characteristics_ch1", ml)][1])),
                  stringsAsFactors = FALSE)
colnames(e14) <- p14$gsm[match(sub("_.*$", "", colnames(e14)), p14$gsm)]
rownames(e14) <- toupper(rownames(e14))
k3 <- p14$group %in% c("Advanced_DN", "Early_DN", "Control")
e14k <- as.matrix(e14[, k3, drop = FALSE])
run_cohort("GSE142025", e14k, as.numeric(e14k["PDK2", ]))

res <- rbindlist(out, fill = TRUE)
fwrite(res, "results/aux/macro_idc_asymmetry.csv")
print(res)
cat("\nMACRO_IDC_DONE\n")