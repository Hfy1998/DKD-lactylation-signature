# step1_immune_gse273763.R ----
# Immune replication extended to GSE273763
#   ssGSEA + Bindea 18 cell types (as in the main pipeline), two calibers
#   computed from the raw-count matrix M: log2(CPM+1) (primary) and DESeq2
#   median-of-ratios (sensitivity). The legacy submitter-normalized reading
#   and the separate quant matrix C are not used.
#   Summary criteria: macrophage DN-up with BH < 0.05 (family of 18) and all-sample PDK2 x macrophage rho < 0, p < 0.05
#   Column-name cleaning: remove all whitespace (including internal), assert 63 samples
#   Also exports the marker subset needed for the NNLS B-cell proxy (same gene set as the 2_cross_deconv reference)
suppressWarnings(suppressMessages({ library(GSVA); library(data.table) }))
set.seed(42)
OUT <- "results/aux/4_new_cohort"

clean_cols <- function(m) { colnames(m) <- gsub("\\s+", "", colnames(m)); m }

# the raw-count matrix M (gene-symbol rows); two calibers derived from it
M <- read.table(gzfile(file.path(OUT, "GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz")),
                sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
M <- clean_cols(M)
stopifnot(ncol(M) == 63)
grp <- ifelse(grepl("^DKD", colnames(M)) | grepl("_DKD$", colnames(M)), "DKD", "Donor")
stopifnot(sum(grp == "DKD") == 50, sum(grp == "Donor") == 13)
norm_mor <- function(m) {
  g <- m[rowSums(m > 0) == ncol(m), , drop = FALSE]
  ref <- exp(rowMeans(log(g)))
  size <- apply(sweep(g, 1, ref, "/"), 2, median)
  log2(sweep(m, 2, size, "/") + 1)
}
M <- as.matrix(M); storage.mode(M) <- "numeric"
cpm <- log2(t(t(M) / colSums(M)) * 1e6 + 1)
mor <- norm_mor(M)
cpm <- as.matrix(cpm); storage.mode(cpm) <- "numeric"
mor <- as.matrix(mor); storage.mode(mor) <- "numeric"

# Bindea 18 signatures (as in 21_immune_replication.R)
e <- new.env(); load("data/signature_collection.rda", envir = e)
sc <- get("signature_collection", envir = e)
cn <- grep("_Bindea_et_al$", names(sc), value = TRUE)
cn <- setdiff(cn, c("SW480_cancer_cells_Bindea_et_al"))
gsets <- sc[cn]; names(gsets) <- sub("_Bindea_et_al$", "", cn)
bindea_cells <- c("B_cells","T_cells","T_helper_cells","Tcm","Tem","Th1_cells","Th2_cells","TFH",
  "CD8_T_cells","Cytotoxic_cells","NK_cells","NK_CD56dim_cells","DC","iDC","Eosinophils",
  "Macrophages","Mast_cells","Neutrophils")
sig18 <- gsets[intersect(bindea_cells, names(gsets))]
sig18 <- lapply(sig18, function(g) unique(toupper(g)))
stopifnot(length(sig18) == 18)

run_ssgsea <- function(expr, tag) {
  rn <- toupper(rownames(expr)); rownames(expr) <- rn
  n_in <- length(rn)
  expr <- expr[!duplicated(rn), ]
  # GSVA version + constant-row filter accounting (supplementary-methods note)
  writeLines(c(sprintf("GSVA version: %s", as.character(packageVersion("GSVA"))),
               sprintf("rows in: %d; duplicate-symbol rows removed: %d; constant rows (sd = 0): %d",
                       n_in, n_in - nrow(expr), sum(apply(expr, 1, sd) == 0))),
             file.path(OUT, paste0("gse273763_ssgsea_filter_log_", tag, ".txt")))
  par <- ssgseaParam(exprData = expr, geneSets = sig18, normalize = TRUE)
  ss <- gsva(par, verbose = FALSE)
  ss <- as.data.frame(t(ss)); ss$group <- grp; ss$sample <- colnames(expr)
  fwrite(ss, file.path(OUT, paste0("gse273763_ssgsea_", tag, ".csv")))
  # group tests for the 18 cell types (Wilcoxon + BH18), as in the main pipeline
  is_dn <- grp != "Donor"
  res <- do.call(rbind, lapply(bindea_cells, function(cc) {
    x <- ss[[cc]]
    data.frame(cell = cc, median_DN = median(x[is_dn]), median_Ctrl = median(x[!is_dn]),
               p = wilcox.test(x[is_dn], x[!is_dn])$p.value)
  }))
  res$p.adj_BH18 <- p.adjust(res$p, "BH")
  res$direction <- ifelse(res$median_DN > res$median_Ctrl, "up", "down")
  setorder(as.data.table(res), p.adj_BH18)
  fwrite(res, file.path(OUT, paste0("gse273763_immune_tests_", tag, ".csv")))
  cat("\n== ", tag, " 18-cell DN vs Donor (BH18) ==\n"); print(res)
  # PDK2/PDK4 x all cell-type scores, Spearman (all-sample + within DN)
  for (g in c("PDK2", "PDK4")) {
    ge <- as.numeric(expr[g, ])
    cr <- do.call(rbind, lapply(bindea_cells, function(cc)
      data.frame(gene = g, cell = cc,
                 rho_all = suppressWarnings(cor(ge, ss[[cc]], method = "spearman")),
                 rho_DN = suppressWarnings(cor(ge[is_dn], ss[[cc]][is_dn], method = "spearman")))))
    fwrite(cr, file.path(OUT, paste0("gse273763_pdk_corr_", tag, "_", g, ".csv")))
    cat("\n== ", tag, g, " x cells (rho_all / rho_DN) ==\n"); print(cr)
  }
}
run_ssgsea(cpm, "log2CPM")
run_ssgsea(mor, "medianRatio")

# Export the NNLS B-cell-proxy subset (marker genes + PDK genes, both calibers)
# Note: step1b_immune_nnls_gate.py performs the equivalent computation in memory (422-marker reference results/aux/2_cross_deconv/
#     ref_signature_marker_linear.csv); the combined marker list exported here is the one in 2x_myeloid_ref.
markers <- read.csv("results/aux/2x_myeloid_ref/ref_marker_list_combined.csv", stringsAsFactors = FALSE)
mk <- unique(markers$gene)
for (mobj in list(list(nm = "log2CPM", m = cpm), list(nm = "medianRatio", m = mor))) {
  hit <- intersect(union(mk, c("PDK2", "PDK4")), rownames(mobj$m))
  df <- as.data.frame(mobj$m[hit, ]); df$gene <- rownames(df)
  fwrite(df, file.path(OUT, paste0("gse273763_bulk_subset_", mobj$nm, ".csv")))
  cat(sprintf("[%s NNLS subset] %d genes x %d samples\n", mobj$nm, length(hit), ncol(mobj$m)))
}
cat("\nSTEP1_IMMUNE_DONE\n")
