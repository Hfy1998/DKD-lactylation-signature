# map_gse273763_symbols.R ----
# ENSG -> SYMBOL mapping and export of the symbolised matrix C (GSE273763):
# archived staging step for 46_gse273763_score.py. Matrix C is not used by
# the paper (see 46's header; 09_validation.R, GSE273763 block).
suppressWarnings(suppressMessages({ library(org.Hs.eg.db) }))
OUT <- "results/aux/4_new_cohort"
cm <- read.table(gzfile(file.path(OUT, "GSE273763_countsmatrix.txt.gz")), sep = "\t",
                 header = TRUE, row.names = 1, check.names = FALSE)
cat("raw:", dim(cm), "\n")
sym <- unname(mapIds(org.Hs.eg.db, keys = rownames(cm), column = "SYMBOL", keytype = "ENSEMBL"))
keep <- !is.na(sym) & sym != ""
cm <- cm[keep, ]; sym <- sym[keep]
cat("mapped:", nrow(cm), "\n")
if (anyDuplicated(sym)) {
  libsum <- rowSums(cm)
  kp <- tapply(seq_along(sym), sym, function(i) i[which.max(libsum[i])])
  cm <- cm[as.integer(kp), ]; sym <- sym[as.integer(kp)]
  cat("dedup:", nrow(cm), "\n")
}
rownames(cm) <- sym
for (g in c("PDK2", "PDK4", "PTGS2", "NFE2L2", "LRP2", "CUBN", "COL1A1", "COL3A1")) {
  cat(g, ":", g %in% rownames(cm), "\n")
}
gz <- gzfile(file.path(OUT, "GSE273763_counts_symbol.csv.gz"), "wt")
write.csv(cm, gz); close(gz)
cat("MAP_DONE\n")
