# 19f_train_z_subsets.R ----
# Completes the training-anchored z sensitivity (19c/19d) for the remaining
# Table 2 contexts: GSE142025 early/advanced and the two GSE104948
# platform-stratified rows, so the training-z column covers every external
# Table 2 row. Frozen canonical coefficients; anchors from 19e.
# Run from the project root. Output: results/aux/train_z_subsets.csv
# AUC as trained (pROC direction = "<", the Table 2 convention); none of these
# subsets reverses the score direction, so the values equal the auto-oriented ones.
suppressWarnings(suppressMessages({ library(data.table); library(pROC) }))

hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bhf <- setNames(fm$canonical_deviance, fm$term)
# training-set z anchors for every hub gene (as in 19c; the platform matrices
# may not contain all hub genes, so anchors are computed, not hardcoded)
train_expr <- as.matrix(readRDS("data/GSE96804_expr_symbol.rds"))
hg0 <- hub[hub %in% rownames(train_expr)]
mu_tr <- apply(train_expr[hg0, , drop = FALSE], 1, mean)
sd_tr <- apply(train_expr[hg0, , drop = FALSE], 1, sd)
zrows <- function(m) t(apply(m, 1, function(r) (r - mean(r)) / sd(r)))
sig_trainz <- function(e) {
  hg <- intersect(hub, rownames(e))
  Z <- (e[hg, , drop = FALSE] - mu_tr[hg]) / sd_tr[hg]
  as.vector(t(Z) %*% bhf[hg] + bhf[["(Intercept)"]])
}
row1 <- function(label, y, e) {
  y <- as.integer(y); s <- sig_trainz(e)
  r1 <- roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE)
  data.frame(context = label, n_case = sum(y == 1), n_ctrl = sum(y == 0),
             AUC_training_z = round(as.numeric(auc(r1)), 3), stringsAsFactors = FALSE)
}

out <- list(); i <- 0
e14 <- readRDS("data/GSE142025_expr.rds")
ml <- readLines("data/GSE142025_meta.txt", warn = FALSE)
cl <- function(l) trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", l), "\t", fixed = TRUE)[[1]]))
p14 <- data.frame(gsm = cl(ml[grepl("^!Sample_geo_accession", ml)][1]),
                  group = sub("^group:\\s*", "", cl(ml[grepl("^!Sample_characteristics_ch1", ml)][1])),
                  stringsAsFactors = FALSE)
colnames(e14) <- p14$gsm[match(sub("_.*$", "", colnames(e14)), p14$gsm)]
rownames(e14) <- toupper(rownames(e14))
k4 <- p14$group %in% c("Early_DN", "Control")
k5 <- p14$group %in% c("Advanced_DN", "Control")
i <- i + 1; out[[i]] <- row1("GSE142025_early", as.integer(p14$group[k4] == "Early_DN"), as.matrix(e14[, k4, drop = FALSE]))
i <- i + 1; out[[i]] <- row1("GSE142025_advanced", as.integer(p14$group[k5] == "Advanced_DN"), as.matrix(e14[, k5, drop = FALSE]))

grp_from_title <- function(p) {
  ml <- readLines(paste0("data/GSE104948-", p, "_meta.txt"), warn = FALSE)
  gsm <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_geo_accession", ml)][1]), "\t", fixed = TRUE)[[1]]))
  ttl <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_title", ml)][1]), "\t", fixed = TRUE)[[1]]))
  data.frame(gsm = gsm, grp = sub("^[A-Z][0-9]+-Glom-", "", sub("[0-9]+$", "", ttl)), stringsAsFactors = FALSE)
}
for (plat in c("GPL22945", "GPL24120")) {
  g <- grp_from_title(plat)
  e <- as.matrix(readRDS(paste0("data/GSE104948-", plat, "_expr_symbol.rds")))
  ii <- c(which(g$grp == "DN"), which(g$grp == "TN"))
  yy <- as.integer(g$grp[ii] == "DN")
  i <- i + 1; out[[i]] <- row1(paste0("GSE104948_", plat, "_DNvsTN"), yy, e[, ii, drop = FALSE])
}

res <- rbindlist(out)
fwrite(res, "results/aux/train_z_subsets.csv")
print(res)
cat("\nTRAINZ_SUBSETS_DONE\n")
