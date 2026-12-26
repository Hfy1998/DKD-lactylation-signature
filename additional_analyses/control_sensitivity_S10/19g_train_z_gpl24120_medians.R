# 19g_train_z_gpl24120_medians.R ----
# Group medians of the frozen two-gene score within the GPL24120 platform under
# a SINGLE fixed z anchor (training-set PDK2/PDK4 mean/SD), replacing the
# per-comparison-subset z used previously. One anchor = one scale, so medians
# are comparable across the DN / HT / LD / TN groups of the platform;
# descriptive only (no test), as before.
# Run from the project root. Output: results/aux/train_z_gpl24120_medians.csv
suppressWarnings(suppressMessages({ library(data.table) }))

hub <- readLines("results/hub_genes.txt")
fm <- fread("results/frozen/final_model_coefficients.csv")
bhf <- setNames(fm$canonical_deviance, fm$term)
# training-set z anchors for every hub gene (as in 19c), because the platform
# matrix may not contain all hub genes; intersect below keeps only present ones
train_expr <- as.matrix(readRDS("data/GSE96804_expr_symbol.rds"))
hg0 <- hub[hub %in% rownames(train_expr)]
mu_tr <- apply(train_expr[hg0, , drop = FALSE], 1, mean)
sd_tr <- apply(train_expr[hg0, , drop = FALSE], 1, sd)

ml <- readLines("data/GSE104948-GPL24120_meta.txt", warn = FALSE)
gsm <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_geo_accession", ml)][1]), "\t", fixed = TRUE)[[1]]))
ttl <- trimws(gsub('^"|"$', "", strsplit(sub("^[^\t]*\t", "", ml[grepl("^!Sample_title", ml)][1]), "\t", fixed = TRUE)[[1]]))
grp <- sub("^[A-Z][0-9]+-Glom-", "", sub("[0-9]+$", "", ttl))
e <- as.matrix(readRDS("data/GSE104948-GPL24120_expr_symbol.rds"))
stopifnot(all(colnames(e) == gsm))
hg <- intersect(hub, rownames(e))

Z <- (e[hg, , drop = FALSE] - mu_tr[hg]) / sd_tr[hg]
sc <- as.vector(t(Z) %*% bhf[hg] + bhf[["(Intercept)"]])

out <- data.frame(
  group = c("DN", "HT", "LD", "TN"),
  n = as.integer(table(factor(grp, levels = c("DN", "HT", "LD_", "TN")))),
  median_score_training_z = round(c(median(sc[grp == "DN"]), median(sc[grp == "HT"]),
                                    median(sc[grp == "LD_"]), median(sc[grp == "TN"])), 3),
  note = "frozen signature; single training-set z anchor across the GPL24120 platform; descriptive summary (no test)",
  stringsAsFactors = FALSE)
fwrite(out, "results/aux/train_z_gpl24120_medians.csv")
print(out)
# sanity: the four group sizes must match the platform census
# (the platform file holds 125 samples across many disease groups; the
# primary analysis uses only these four glomerular groups)
stopifnot(out$n[1] == 5, out$n[2] == 15, out$n[3] == 3, out$n[4] == 2)
cat("\nTRAINZ_MEDIANS_DONE\n")
