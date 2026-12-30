# 18b_single_vs_signature_astrained.R ----
# Companion to 18_single_vs_signature.R: DeLong tests of the frozen signature
# against each single gene computed on AS-TRAINED score vectors (no per-cohort
# direction flip of PDK2/PDK4), so the comparison convention matches the
# as-trained AUC column of Table S18 (ESM_25) instead of the cohort-oriented
# convention of Table S9. AUCs here are the raw (unoriented) values.
# Run from the project root. Output: results/aux/single_vs_signature_astrained.csv
suppressWarnings(suppressMessages({ library(data.table); library(pROC) }))
set.seed(42)

hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bh <- setNames(fm$canonical_deviance, fm$term)
zrows <- function(m) t(apply(m, 1, function(r) (r - mean(r)) / sd(r)))
sig  <- function(e) { hg <- intersect(hub, rownames(e)); Xv <- t(zrows(e[hg, , drop = FALSE]))
                      as.vector(Xv %*% bh[hg] + bh[["(Intercept)"]]) }
one  <- function(e, g) as.numeric(zrows(as.matrix(e[g, , drop = FALSE]))[1, ])

auc_raw <- function(y, s) { # Mann-Whitney AUC, no orientation
  y <- as.integer(y)
  wilcox.test(s[y == 1], s[y == 0], exact = FALSE)$statistic / (sum(y == 1) * sum(y == 0))
}

addrow <- function(label, e, yy, n_case, n_ctrl, s_full = NULL) {
  # s_full: signature score precomputed on the full-cohort z (subset rows are
  # taken here); when NULL the score is computed within e
  s <- if (is.null(s_full)) sig(e) else s_full
  # as-trained orientation: both PDK2 and PDK4 have negative training
  # coefficients (down in DN), so the as-trained single-gene vector is -expr
  # (z-standardization is monotonic and does not change ranks)
  p4 <- -one(e, "PDK4"); p2 <- -one(e, "PDK2")
  # as-trained orientation: all three vectors (s, p4, p2) are built so that
  # higher = case-like under the training direction, so one fixed
  # direction = "<" makes every roc() object carry its raw (unoriented)
  # AUC, matching the AUC columns below
  r_s <- roc(yy, s, quiet = TRUE, direction = "<")
  r4 <- roc(yy, p4, quiet = TRUE, direction = "<")
  r2 <- roc(yy, p2, quiet = TRUE, direction = "<")
  dl4 <- tryCatch(roc.test(r_s, r4, method = "delong")$p.value, error = function(e) NA)
  dl2 <- tryCatch(roc.test(r_s, r2, method = "delong")$p.value, error = function(e) NA)
  data.frame(cohort = label, n_case = n_case, n_ctrl = n_ctrl,
             AUC_signature = round(auc_raw(yy, s), 3),
             AUC_PDK4_as_trained = round(auc_raw(yy, p4), 3),
             AUC_PDK2_as_trained = round(auc_raw(yy, p2), 3),
             DeLong_sig_vs_PDK4_ast = ifelse(is.na(dl4), NA, signif(dl4, 3)),
             DeLong_sig_vs_PDK2_ast = ifelse(is.na(dl2), NA, signif(dl2, 3)),
             stringsAsFactors = FALSE)
}

rows <- list(); i <- 0
te <- readRDS("data/GSE96804_expr_symbol.rds")
tph <- read.csv("data/GSE96804_pheno.csv", stringsAsFactors = FALSE)
y <- as.integer(tph$group == "DN")
i <- i + 1; rows[[i]] <- addrow("GSE96804_train", te, y, sum(y), sum(1 - y))
for (acc in c("GSE30528", "GSE30529")) {
  e <- readRDS(paste0("data/", acc, "_expr_symbol.rds"))
  p <- read.csv(paste0("data/", acc, "_pheno.csv"), stringsAsFactors = FALSE)
  keep <- p$group %in% c("DKD", "Control")
  yy <- as.integer(p$group[keep] == "DKD")
  i <- i + 1; rows[[i]] <- addrow(acc, e[, keep, drop = FALSE], yy, sum(yy), sum(1 - yy))
}
e14 <- readRDS("data/GSE142025_expr.rds")
ml <- readLines("data/GSE142025_meta.txt", warn = FALSE)
cl <- function(l) trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", l), "\t", fixed = TRUE)[[1]]))
p14 <- data.frame(gsm = cl(ml[grepl("^!Sample_geo_accession", ml)][1]),
                  group = sub("^group:\\s*", "", cl(ml[grepl("^!Sample_characteristics_ch1", ml)][1])))
colnames(e14) <- p14$gsm[match(sub("_.*$", "", colnames(e14)), p14$gsm)]
rownames(e14) <- toupper(rownames(e14))
k3 <- p14$group %in% c("Advanced_DN", "Early_DN", "Control")
k4 <- p14$group %in% c("Early_DN", "Control"); k5 <- p14$group %in% c("Advanced_DN", "Control")
# All 36 samples are scored once on full-cohort z; stage subgroups are row
# subsets of that score (single-gene vectors are rank-based and unchanged).
s14_all <- sig(e14[, k3, drop = FALSE])
i <- i + 1; rows[[i]] <- addrow("GSE142025_all", e14[, k3, drop = FALSE], as.integer(p14$group[k3] != "Control"), sum(p14$group[k3] != "Control"), sum(p14$group[k3] == "Control"))
i <- i + 1; rows[[i]] <- addrow("GSE142025_early", e14[, k4, drop = FALSE], as.integer(p14$group[k4] == "Early_DN"), sum(p14$group[k4] == "Early_DN"), sum(p14$group[k4] == "Control"), s_full = s14_all[k4[k3]])
i <- i + 1; rows[[i]] <- addrow("GSE142025_advanced", e14[, k5, drop = FALSE], as.integer(p14$group[k5] == "Advanced_DN"), sum(p14$group[k5] == "Advanced_DN"), sum(p14$group[k5] == "Control"), s_full = s14_all[k5[k3]])
e10 <- readRDS("data/GSE104948_expr_symbol.rds")
p10 <- read.csv("data/GSE104948_pheno.csv", stringsAsFactors = FALSE)
k6 <- p10$group %in% c("DN", "Control")
i <- i + 1; rows[[i]] <- addrow("GSE104948", e10[, k6, drop = FALSE], as.integer(p10$group[k6] == "DN"), sum(p10$group[k6] == "DN"), sum(p10$group[k6] == "Control"))

# GSE273763 (FFPE): log2(CPM+1) caliber of the raw-count matrix M, as in 13_figures.R
M <- read.table(gzfile("data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz"),
                sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
colnames(M) <- gsub("\\s+", "", colnames(M))
M <- as.matrix(M); storage.mode(M) <- "numeric"
stopifnot(ncol(M) == 63)
y273 <- as.integer(grepl("DKD", colnames(M)))
M_cpm <- log2(t(t(M) / colSums(M)) * 1e6 + 1)
e273 <- M_cpm[c("PDK2", "PDK4"), , drop = FALSE]
rownames(e273) <- c("PDK2", "PDK4")
i <- i + 1; rows[[i]] <- addrow("GSE273763", e273, y273, 50, 13)

m2 <- rbindlist(rows)
fwrite(m2, "results/aux/single_vs_signature_astrained.csv")
print(m2)
# grounding: as-trained values must match ESM_25 (Table S18)
stopifnot(abs(m2$AUC_signature[m2$cohort == "GSE30528"] - 0.094) < 0.0015)
stopifnot(abs(m2$AUC_PDK2_as_trained[m2$cohort == "GSE30528"] - 0.188) < 0.0015)
stopifnot(abs(m2$AUC_PDK4_as_trained[m2$cohort == "GSE273763"] - 0.295) < 0.0015)
stopifnot(abs(m2$AUC_signature[m2$cohort == "GSE273763"] - 0.669) < 0.0015)
cat("\nS9_ASTRAINED_DONE\n")
