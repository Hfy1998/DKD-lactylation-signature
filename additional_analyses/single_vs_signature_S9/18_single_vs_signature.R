# 18_single_vs_signature.R ----
# Single-gene versus signature analyses:
#   Per-cohort AUCs of PDK2-only / PDK4-only / the two-gene signature + DeLong (signature vs PDK4 and vs PDK2);
#       also the median direction of PDK4/PDK2 (direct evidence for the compartment interpretation of the direction conflict)
#   Exact binomial 95% CIs for the Table S29 sensitivity/specificity (in-sample optimal Youden cutoff, noted in the caption)
#   Mean |rho| per cell type from immune_gene_corr
suppressWarnings(suppressMessages({ library(data.table); library(pROC) }))
hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bh <- setNames(fm$canonical_deviance, fm$term)
train_expr <- readRDS("data/GSE96804_expr_symbol.rds")
train_ph   <- read.csv("data/GSE96804_pheno.csv", stringsAsFactors = FALSE)
zrows <- function(m) t(apply(m, 1, function(r) (r - mean(r)) / sd(r)))
sig  <- function(e) { hg <- intersect(hub, rownames(e)); Xv <- t(zrows(e[hg, , drop = FALSE]))
                      as.vector(Xv %*% bh[hg] + bh[["(Intercept)"]]) }
one  <- function(e, g) as.numeric(zrows(as.matrix(e[g, , drop = FALSE]))[1, ])
med  <- function(e, g, yy) { m <- as.matrix(e[g, , drop = FALSE])
  c(median(m[1, yy == 1]), median(m[1, yy == 0])) }

row_out <- list(); i <- 0
addrow <- function(label, e, yy, n_case, n_ctrl, s_full = NULL) {
  # s_full: the signature score precomputed on the full-cohort z (subset rows
  # of which are taken here); when NULL the score is computed within e
  s <- if (is.null(s_full)) sig(e) else s_full
  p4 <- one(e, "PDK4"); p2 <- one(e, "PDK2")
  m4v <- med(e, "PDK4", yy); m2v <- med(e, "PDK2", yy)
  # orient every score to "cases high" by the observed medians, then build all
  # three roc objects with one fixed direction = "<" (no auto-flip, no DeLong
  # direction warning); all AUCs and DeLong P values are unchanged
  so <- s * ifelse(median(s[yy == 1]) < median(s[yy == 0]), -1, 1)
  p4o <- p4 * ifelse(m4v[1] < m4v[2], -1, 1)
  p2o <- p2 * ifelse(m2v[1] < m2v[2], -1, 1)
  r_s <- roc(yy, so, quiet = TRUE, direction = "<")
  r4 <- roc(yy, p4o, quiet = TRUE, direction = "<")
  r2 <- roc(yy, p2o, quiet = TRUE, direction = "<")
  dl <- tryCatch(roc.test(r_s, r4, method = "delong")$p.value, error = function(e) NA)
  dl2 <- tryCatch(roc.test(r_s, r2, method = "delong")$p.value, error = function(e) NA)
  i <<- i + 1
  row_out[[i]] <<- data.frame(
    cohort = label, n_case = n_case, n_ctrl = n_ctrl,
    AUC_signature = round(as.numeric(auc(r_s)), 3),
    AUC_PDK4 = round(as.numeric(auc(r4)), 3), PDK4_dir = ifelse(m4v[1] < m4v[2], "down", "up"),
    AUC_PDK2 = round(as.numeric(auc(r2)), 3), PDK2_dir = ifelse(m2v[1] < m2v[2], "down", "up"),
    DeLong_sig_vs_PDK4 = ifelse(is.na(dl), NA, signif(dl, 3)),
    DeLong_sig_vs_PDK2 = ifelse(is.na(dl2), NA, signif(dl2, 3)),
    PDK4_median_case = round(m4v[1], 2), PDK4_median_ctrl = round(m4v[2], 2),
    PDK2_median_case = round(m2v[1], 2), PDK2_median_ctrl = round(m2v[2], 2))
}
y <- as.integer(train_ph$group == "DN")
addrow("GSE96804_train", train_expr, y, sum(y), sum(1 - y))
for (acc in c("GSE30528", "GSE30529")) {
  e <- readRDS(paste0("data/", acc, "_expr_symbol.rds"))
  p <- read.csv(paste0("data/", acc, "_pheno.csv"), stringsAsFactors = FALSE)
  keep <- p$group %in% c("DKD", "Control")
  yy <- as.integer(p$group[keep] == "DKD")
  addrow(acc, e[, keep, drop = FALSE], yy, sum(yy), sum(1 - yy))
}
e14 <- readRDS("data/GSE142025_expr.rds")
ml <- readLines("data/GSE142025_meta.txt", warn = FALSE)
cl <- function(l) trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", l), "\t", fixed = TRUE)[[1]]))
p14 <- data.frame(gsm = cl(ml[grepl("^!Sample_geo_accession", ml)][1]),
                  group = sub("^group:\\s*", "", cl(ml[grepl("^!Sample_characteristics_ch1", ml)][1])))
colnames(e14) <- p14$gsm[match(sub("_.*$", "", colnames(e14)), p14$gsm)]
rownames(e14) <- toupper(rownames(e14))
k3 <- p14$group %in% c("Advanced_DN", "Early_DN", "Control"
)
k4 <- p14$group %in% c("Early_DN", "Control"); k5 <- p14$group %in% c("Advanced_DN", "Control")
# All 36 samples are scored once on full-cohort z; stage subgroups are row
# subsets of that score (single-gene vectors are rank-based and unchanged).
s14_all <- sig(e14[, k3, drop = FALSE])
addrow("GSE142025_all", e14[, k3, drop = FALSE], as.integer(p14$group[k3] != "Control"), sum(p14$group[k3] != "Control"), sum(p14$group[k3] == "Control"))
addrow("GSE142025_early", e14[, k4, drop = FALSE], as.integer(p14$group[k4] == "Early_DN"), sum(p14$group[k4] == "Early_DN"), sum(p14$group[k4] == "Control"), s_full = s14_all[k4[k3]])
addrow("GSE142025_advanced", e14[, k5, drop = FALSE], as.integer(p14$group[k5] == "Advanced_DN"), sum(p14$group[k5] == "Advanced_DN"), sum(p14$group[k5] == "Control"), s_full = s14_all[k5[k3]])
e10 <- readRDS("data/GSE104948_expr_symbol.rds")
p10 <- read.csv("data/GSE104948_pheno.csv", stringsAsFactors = FALSE)
k6 <- p10$group %in% c("DN", "Control")
addrow("GSE104948", e10[, k6, drop = FALSE], as.integer(p10$group[k6] == "DN"), sum(p10$group[k6] == "DN"), sum(p10$group[k6] == "Control"))

# GSE273763 (FFPE): log2(CPM+1) caliber of the raw-count matrix M, scoring
# as 09_validation.R; single genes oriented by their observed medians in addrow
M273 <- read.table(gzfile("data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz"),
                   sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
colnames(M273) <- gsub("\\s+", "", colnames(M273))
M273 <- as.matrix(M273); storage.mode(M273) <- "numeric"
stopifnot(ncol(M273) == 63)
y273 <- as.integer(grepl("DKD", colnames(M273)))
stopifnot(sum(y273 == 1) == 50, sum(y273 == 0) == 13)
M273_cpm <- log2(t(t(M273) / colSums(M273)) * 1e6 + 1)
e273 <- M273_cpm[c("PDK2", "PDK4"), , drop = FALSE]
rownames(e273) <- c("PDK2", "PDK4")
addrow("GSE273763", e273, y273, sum(y273), sum(1 - y273))
m2 <- rbindlist(row_out)
fwrite(m2, "results/aux/single_vs_signature.csv")
file.copy("results/aux/single_vs_signature.csv",
          "results/supplement/TableS9_single_vs_signature.csv", overwrite = TRUE)
print(m2)

# Exact binomial CIs for Table S29: the Youden-optimal cutoff and its
# sensitivity/specificity are re-derived here from the same scores as the
# Table S9 AUCs (the GSE142025 stage rows use the full-cohort z-standardized
# scores, as in Table 2), so the point estimates and CIs always agree.
youd <- data.frame(cohort = c("GSE96804_train", "GSE30528", "GSE30529", "GSE142025_all",
                              "GSE142025_early", "GSE142025_advanced", "GSE104948"),
                   stringsAsFactors = FALSE)
out <- list()
for (j in seq_len(nrow(youd))) {
  lab <- youd$cohort[j]
  if (lab == "GSE96804_train") { yy <- as.integer(train_ph$group == "DN"); e <- train_expr; nc <- sum(yy); nk <- sum(1 - yy); s <- sig(e) }
  else if (lab %in% c("GSE30528", "GSE30529")) {
    e <- readRDS(paste0("data/", lab, "_expr_symbol.rds"))
    p <- read.csv(paste0("data/", lab, "_pheno.csv"), stringsAsFactors = FALSE)
    keep <- p$group %in% c("DKD", "Control"); e <- e[, keep, drop = FALSE]
    yy <- as.integer(p$group[keep] == "DKD"); nc <- sum(yy); nk <- sum(1 - yy); s <- sig(e)
  } else if (lab == "GSE142025_all") { yy <- as.integer(p14$group[k3] != "Control"); e <- e14[, k3, drop = FALSE]; nc <- sum(yy); nk <- sum(1 - yy); s <- s14_all }
  else if (lab == "GSE142025_early") { yy <- as.integer(p14$group[k4] == "Early_DN"); e <- e14[, k4, drop = FALSE]; nc <- sum(yy); nk <- sum(1 - yy); s <- s14_all[k4[k3]] }
  else if (lab == "GSE142025_advanced") { yy <- as.integer(p14$group[k5] == "Advanced_DN"); e <- e14[, k5, drop = FALSE]; nc <- sum(yy); nk <- sum(1 - yy); s <- s14_all[k5[k3]] }
  else { yy <- as.integer(p10$group[k6] == "DN"); e <- e10[, k6, drop = FALSE]; nc <- sum(yy); nk <- sum(1 - yy); s <- sig(e) }
  r <- roc(yy, s, quiet = TRUE)
  ci <- coords(r, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden")
  ns <- round(ci$sensitivity * nc)
  bs <- binom.test(ns, nc); bn <- binom.test(round(ci$specificity * nk), nk)
  out[[j]] <- data.frame(cohort = lab, cutoff = unname(ci$threshold),
    sens = unname(ci$sensitivity),
    sens_CI = sprintf("%.2f-%.2f", bs$conf.int[1], bs$conf.int[2]),
    spec = unname(ci$specificity),
    spec_CI = sprintf("%.2f-%.2f", bn$conf.int[1], bn$conf.int[2]))
}
m4 <- rbindlist(out)
fwrite(m4, "results/aux/youden_ci.csv")
print(m4)

# Mean |rho| per cell type
ic <- read.csv("results/immune_gene_corr.csv", stringsAsFactors = FALSE, check.names = FALSE)
cm <- as.matrix(ic[, setdiff(colnames(ic), c("gene", "Normal_mucosa"))])
ar <- sort(round(colMeans(abs(cm)), 3), decreasing = TRUE)
cat("\nMean |rho| by cell:\n"); print(head(ar, 6))
cat("\nS9_SINGLE_VS_SIGNATURE_DONE\n")
