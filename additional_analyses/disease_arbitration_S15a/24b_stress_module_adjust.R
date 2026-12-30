# 24b_stress_module_adjust.R ----
# Does the frozen readout (and its member genes) survive adjustment for an
# immediate-early / RNA-handling stress module? The training and RNA-seq
# cohorts' top DEGs are dominated by FOS / DUSP1 / ZFP36 / HSPA1A/B, a pattern
# compatible with procedural and ischemia-related differences; PDK genes are
# hypoxia-sensitive, so a confounded stress axis is a plausible alternative
# explanation. This script builds a stress score (mean z of the module genes),
# then reports (i) the group association of the frozen signature score from a
# logistic regression before and after stress adjustment, and (ii) the
# PDK2/PDK4-macrophage Spearman correlation before and after the same
# adjustment (partial Spearman), in the training cohort and GSE142025.
# Run from the project root. Output: results/aux/stress_adjusted.csv
suppressWarnings(suppressMessages({
  library(data.table); library(pROC); library(GSVA)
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
STRESS <- c("FOS", "DUSP1", "ZFP36", "HSPA1A", "HSPA1B")
stress_of <- function(e) { # mean z of present module genes (z within cohort)
  g <- intersect(STRESS, rownames(e))
  z <- zrows(as.matrix(e[g, , drop = FALSE]))
  as.numeric(colMeans(z))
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
PN <- "; P from t approximation, df = %d"

out <- list(); i <- 0
add <- function(df) { i <<- i + 1; out[[i]] <<- df }

# ---------- training ----------
te <- as.matrix(readRDS("data/GSE96804_expr_symbol.rds"))
ph <- read.csv("data/GSE96804_pheno.csv", stringsAsFactors = FALSE)
stopifnot(nrow(ph) == ncol(te))
y_tr <- as.integer(ph$group == "DN")
sc_tr <- sig_of(te); st_tr <- stress_of(te)
g_tr <- paste(intersect(STRESS, rownames(te)), collapse = "+")

# ssGSEA macrophages (same convention as 24_disease_arbitration.R)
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
  ss <- gsva(par, verbose = FALSE)
  ss
}
ss_tr <- ss_of(te)
mac_tr <- as.numeric(ss_tr["Macrophages", ])
p2_tr <- as.numeric(te["PDK2", ]); p4_tr <- as.numeric(te["PDK4", ])

logit_or <- function(y, x, cov = NULL) {
  d <- data.frame(y = y, x = scale(x)[, 1])
  if (is.null(cov)) {
    m <- glm(y ~ x, family = binomial()); s <- summary(m)
    return(c(s$coefficients[2, 1], s$coefficients[2, 4]))
  }
  d2 <- data.frame(d, cov)
  m <- glm(y ~ ., family = binomial(), data = d2); s <- summary(m)
  c(s$coefficients[2, 1], s$coefficients[2, 4])
}
g1 <- suppressWarnings(cor(sc_tr, y_tr, method = "spearman"))
g1p <- suppressWarnings(cor.test(sc_tr, y_tr, method = "spearman")$p.value)
g2 <- partial_spearman(sc_tr, y_tr, stress = rank(st_tr))
add(data.frame(cohort = "GSE96804_train", analysis = "signature_group_rho",
               raw = round(g1, 3), raw_p = signif(g1p, 3),
               adjusted = round(g2$rho, 3), adjusted_p = signif(g2$p, 3),
               n = 61, note = paste0("Spearman with group; stress genes: ", g_tr, sprintf(PN, g2$df)), stringsAsFactors = FALSE))
r2a <- suppressWarnings(cor(p2_tr, mac_tr, method = "spearman"))
r2b <- partial_spearman(p2_tr, mac_tr, stress = rank(st_tr))
add(data.frame(cohort = "GSE96804_train", analysis = "PDK2_macro_rho",
               raw = round(r2a, 3), raw_p = NA, adjusted = round(r2b$rho, 3), adjusted_p = signif(r2b$p, 3),
               n = 61, note = paste0("partial Spearman controlling stress score", sprintf(PN, r2b$df)), stringsAsFactors = FALSE))
r4a <- suppressWarnings(cor(p4_tr, mac_tr, method = "spearman"))
r4b <- partial_spearman(p4_tr, mac_tr, stress = rank(st_tr))
add(data.frame(cohort = "GSE96804_train", analysis = "PDK4_macro_rho",
               raw = round(r4a, 3), raw_p = NA, adjusted = round(r4b$rho, 3), adjusted_p = signif(r4b$p, 3),
               n = 61, note = paste0("partial Spearman controlling stress score", sprintf(PN, r4b$df)), stringsAsFactors = FALSE))

# ---------- GSE142025 ----------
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
y14 <- as.integer(p14$group[k3] != "Control")
sc14 <- sig_of(e14k); st14 <- stress_of(e14k)
g14g <- paste(intersect(STRESS, rownames(e14k)), collapse = "+")
ss14 <- ss_of(e14k)
mac14 <- as.numeric(ss14["Macrophages", ])
p214 <- as.numeric(e14k["PDK2", ]); p414 <- as.numeric(e14k["PDK4", ])
h1 <- suppressWarnings(cor(sc14, y14, method = "spearman"))
h1p <- suppressWarnings(cor.test(sc14, y14, method = "spearman")$p.value)
h2 <- partial_spearman(sc14, y14, stress = rank(st14))
add(data.frame(cohort = "GSE142025", analysis = "signature_group_rho",
               raw = round(h1, 3), raw_p = signif(h1p, 3),
               adjusted = round(h2$rho, 3), adjusted_p = signif(h2$p, 3),
               n = sum(k3), note = paste0("Spearman with group; stress genes: ", g14g, sprintf(PN, h2$df)), stringsAsFactors = FALSE))
q2a <- suppressWarnings(cor(p214, mac14, method = "spearman"))
q2b <- partial_spearman(p214, mac14, stress = rank(st14))
add(data.frame(cohort = "GSE142025", analysis = "PDK2_macro_rho",
               raw = round(q2a, 3), raw_p = NA, adjusted = round(q2b$rho, 3), adjusted_p = signif(q2b$p, 3),
               n = sum(k3), note = paste0("partial Spearman controlling stress score", sprintf(PN, q2b$df)), stringsAsFactors = FALSE))
q4a <- suppressWarnings(cor(p414, mac14, method = "spearman"))
q4b <- partial_spearman(p414, mac14, stress = rank(st14))
add(data.frame(cohort = "GSE142025", analysis = "PDK4_macro_rho",
               raw = round(q4a, 3), raw_p = NA, adjusted = round(q4b$rho, 3), adjusted_p = signif(q4b$p, 3),
               n = sum(k3), note = paste0("partial Spearman controlling stress score", sprintf(PN, q4b$df)), stringsAsFactors = FALSE))

res <- rbindlist(out, fill = TRUE)
fwrite(res, "results/aux/stress_adjusted.csv")
print(res)
cat(sprintf("\ntraining PDK2~macro raw=%.3f (shipped -0.585); GSE142025 raw=%.3f (shipped -0.84)\n", r2a, q2a))
cat("\nSTRESS_ADJ_DONE\n")