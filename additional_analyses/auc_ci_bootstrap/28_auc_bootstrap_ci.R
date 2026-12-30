# 28_auc_bootstrap_ci.R ----
# Uniform bootstrap 95% CIs for the frozen two-gene AUC in every Table 2 and
# Table S10 (control-source) context, including the complete-separation cases
# where a DeLong CI is not estimable. One convention across all rows
# (percentile bootstrap, B = 4000, seed 42); DeLong CIs are reported alongside
# wherever they exist. Scoring and sample selection reproduce the shipped
# numbers exactly (asserted), so the CI columns can be attached to Table 2 /
# Table S10 without recomputing the point estimates.
# Run from the project root. Output: results/aux/auc_bootstrap_ci.csv
suppressWarnings(suppressMessages({ library(data.table); library(pROC) }))

hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bhf <- setNames(fm$canonical_deviance, fm$term)
zrows <- function(m) t(apply(m, 1, function(r) (r - mean(r)) / sd(r)))
sig_of <- function(e) {
  hg <- intersect(hub, rownames(e))
  Xv <- t(zrows(e[hg, , drop = FALSE]))
  as.vector(Xv %*% bhf[hg] + bhf[["(Intercept)"]])
}

B <- 4000
ci_row <- function(label, y, s, note, direction = "auto") {
  y <- as.integer(y); r <- roc(y, s, quiet = TRUE, direction = direction)
  set.seed(42)
  cb <- tryCatch(ci.auc(r, method = "bootstrap", boot.n = B, progress = "none"),
                 error = function(e) rep(NA_real_, 3))
  cd <- tryCatch(ci.auc(r, method = "delong"), error = function(e) rep(NA_real_, 3))
  data.frame(context = label, n_case = sum(y == 1), n_ctrl = sum(y == 0),
             AUC = round(as.numeric(auc(r)), 3),
             boot_lo = round(cb[1], 3), boot_hi = round(cb[3], 3),
             delong_lo = round(cd[1], 3), delong_hi = round(cd[3], 3),
             note = note, stringsAsFactors = FALSE)
}

out <- list(); i <- 0
add <- function(df) { i <<- i + 1; out[[i]] <<- df }

# ---- Table 2 rows ----
te <- as.matrix(readRDS("data/GSE96804_expr_symbol.rds"))
ph <- read.csv("data/GSE96804_pheno.csv", stringsAsFactors = FALSE)
y <- as.integer(ph$group == "DN")
add(ci_row("GSE96804_train", y, sig_of(te), "Table 2; complete separation expected"))
for (acc in c("GSE30528", "GSE30529")) {
  e <- as.matrix(readRDS(paste0("data/", acc, "_expr_symbol.rds")))
  p <- read.csv(paste0("data/", acc, "_pheno.csv"), stringsAsFactors = FALSE)
  keep <- p$group %in% c("DKD", "Control")
  yy <- as.integer(p$group[keep] == "DKD")
  lab <- ifelse(acc == "GSE30528", "GSE30528_glomeruli", "GSE30529_tubules")
  # Table 2 main cells are as-trained; GSE30528's as-trained ROC is pinned to
  # the training direction (auto would flip it to the direction-invariant 0.906)
  add(ci_row(lab, yy, sig_of(e[, keep, drop = FALSE]), "Table 2",
             direction = ifelse(acc == "GSE30528", "<", "auto")))
}
e14 <- readRDS("data/GSE142025_expr.rds")
ml <- readLines("data/GSE142025_meta.txt", warn = FALSE)
cl <- function(l) trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", l), "\t", fixed = TRUE)[[1]]))
p14 <- data.frame(gsm = cl(ml[grepl("^!Sample_geo_accession", ml)][1]),
                  group = sub("^group:\\s*", "", cl(ml[grepl("^!Sample_characteristics_ch1", ml)][1])),
                  stringsAsFactors = FALSE)
colnames(e14) <- p14$gsm[match(sub("_.*$", "", colnames(e14)), p14$gsm)]
rownames(e14) <- toupper(rownames(e14))
k3 <- p14$group %in% c("Advanced_DN", "Early_DN", "Control")
k4 <- p14$group %in% c("Early_DN", "Control")
k5 <- p14$group %in% c("Advanced_DN", "Control")
# All 36 samples are scored once on full-cohort z; the stage subgroups are row
# subsets of that score, so the 9 controls carry identical scores.
s14_all <- sig_of(as.matrix(e14[, k3, drop = FALSE]))
add(ci_row("GSE142025_allDN", as.integer(p14$group[k3] != "Control"), s14_all, "Table 2"))
add(ci_row("GSE142025_early", as.integer(p14$group[k4] == "Early_DN"), s14_all[k4[k3]], "Table 2"))
add(ci_row("GSE142025_advanced", as.integer(p14$group[k5] == "Advanced_DN"), s14_all[k5[k3]], "Table 2; complete separation expected"))
e10 <- as.matrix(readRDS("data/GSE104948_expr_symbol.rds"))
p10 <- read.csv("data/GSE104948_pheno.csv", stringsAsFactors = FALSE)
k6 <- p10$group %in% c("DN", "Control")
add(ci_row("GSE104948_pooled", as.integer(p10$group[k6] == "DN"), sig_of(e10[, k6, drop = FALSE]), "Table 2; complete separation expected"))

# ---- GSE104948 platform / control-source rows ----
grp_from_title <- function(p) {
  ml <- readLines(paste0("data/GSE104948-", p, "_meta.txt"), warn = FALSE)
  gsm <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_geo_accession", ml)][1]), "\t", fixed = TRUE)[[1]]))
  ttl <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_title", ml)][1]), "\t", fixed = TRUE)[[1]]))
  data.frame(gsm = gsm, grp = sub("^[A-Z][0-9]+-Glom-", "", sub("[0-9]+$", "", ttl)), stringsAsFactors = FALSE)
}
sc_plat <- list(); e_plat <- list(); grp_plat <- list()
for (plat in c("GPL22945", "GPL24120")) {
  g <- grp_from_title(plat)
  e <- as.matrix(readRDS(paste0("data/GSE104948-", plat, "_expr_symbol.rds")))
  stopifnot(all(colnames(e) == g$gsm))
  e_plat[[plat]] <- e
  sc_plat[[plat]] <- sig_of(e)          # per-platform z over the full platform (pooled-LD convention)
  grp_plat[[plat]] <- g$grp
}
# Table 2 platform rows: the pooled 17-sample scores (one z-standardization) split by platform
kk <- which(k6); s_pool <- sig_of(e10[, kk, drop = FALSE])
for (plat in c("GPL22945", "GPL24120")) {
  g <- grp_from_title(plat)
  in_pool <- kk[match(g$gsm[g$gsm %in% colnames(e10)], colnames(e10)[kk])]
  add(ci_row(paste0("GSE104948_", plat, "_pooledsplit"), as.integer(p10$group[in_pool] == "DN"),
             s_pool[match(in_pool, kk)],
             "Table 2 platform row (pooled 17-sample z, split by platform); complete separation expected"))
}
ix <- function(plat, gps) unlist(lapply(gps, function(gp) which(grp_plat[[plat]] == gp)))
# per-platform DN_vs_X rows (Table S10) use within-subset z-standardization
# (the separately standardized platform convention tabulated in Table S28;
# the Table 2 platform rows are pooled-split), so the point estimates
# reproduce the shipped 1.000 / 0.600 / 0.680 exactly
for (plat in c("GPL22945", "GPL24120")) {
  for (cmp in list(c("DN_vs_TN", "DN", "TN"), c("DN_vs_LD", "DN", "LD_"), c("DN_vs_HT", "DN", "HT"))) {
    ii <- ix(plat, cmp[2:3])
    yy <- as.integer(grp_plat[[plat]][ii] == cmp[2])
    if (length(unique(yy)) == 2) {
      add(ci_row(paste0(cmp[1], "_", plat), yy, sig_of(e_plat[[plat]][, ii, drop = FALSE]),
                 "Table S10/S28 platform row (z within comparison subset)"))
    }
  }
}
# pooled living-donor contrast: per-platform scores pooled (Table S10 convention)
ld_pool <- c(sc_plat[["GPL22945"]][ix("GPL22945", c("DN", "LD_"))],
             sc_plat[["GPL24120"]][ix("GPL24120", c("DN", "LD_"))])
y_ld <- c(rep(1, length(ix("GPL22945", "DN"))), rep(0, length(ix("GPL22945", "LD_"))),
          rep(1, length(ix("GPL24120", "DN"))), rep(0, length(ix("GPL24120", "LD_"))))
add(ci_row("DN_vs_LD_pooled", y_ld, ld_pool, "Table S10; per-platform z, pooled"))

# subset-z HT row (ESM_13 convention) kept for cross-check
g24 <- grp_plat[["GPL24120"]]; e24 <- as.matrix(readRDS("data/GSE104948-GPL24120_expr_symbol.rds"))
ii <- c(which(g24 == "DN"), which(g24 == "HT"))
yy <- as.integer(g24[ii] == "DN")
add(ci_row("DN_vs_HT_GPL24120_subsetz", yy, sig_of(e24[, ii, drop = FALSE]),
           "Table S10 ESM_13 row; z within comparison subset"))

# ---- GSE273763 (log2CPM caliber of the raw-count FFPE matrix) ----
M <- read.table(gzfile("data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz"),
                sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
colnames(M) <- gsub("\\s+", "", colnames(M))
M <- as.matrix(M); storage.mode(M) <- "numeric"
stopifnot(ncol(M) == 63)
y273 <- as.integer(grepl("DKD", colnames(M)))
zrow <- function(v) (v - mean(v)) / sd(v)
M_cpm <- log2(t(t(M) / colSums(M)) * 1e6 + 1)
s273 <- bhf[["(Intercept)"]] + bhf[["PDK2"]] * zrow(M_cpm["PDK2", ]) +
        bhf[["PDK4"]] * zrow(M_cpm["PDK4", ])
add(ci_row("GSE273763_FFPE", y273, s273, "Table 2"))

res <- rbindlist(out)
fwrite(res, "results/aux/auc_bootstrap_ci.csv")
print(res)

# grounding: point estimates must reproduce the shipped values
chk <- function(lab, v) {
  a <- res$AUC[res$context == lab]
  stopifnot(length(a) == 1, abs(a - v) < 0.0015)
}
chk("GSE30528_glomeruli", 0.094); chk("GSE30529_tubules", 0.65)
chk("GSE142025_allDN", 0.992); chk("GSE142025_early", 0.963); chk("GSE142025_advanced", 1)
chk("GSE104948_pooled", 1); chk("GSE273763_FFPE", 0.669)
chk("DN_vs_HT_GPL24120_subsetz", 0.68)
chk("DN_vs_TN_GPL24120", 0.6)
cat("\nBOOTCI_DONE\n")
