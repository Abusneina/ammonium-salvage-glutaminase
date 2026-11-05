# Run on your own computer in R. Reduces CCLE_scRNAseq_CPM.RDS to lung, breast and pancreas cell lines,
# keeping the genes in stageB_genes.txt. Output: stageB_subset.csv.gz (log2(CPM/10+1), rounded to 2 decimals).
# Usage (from the folder that holds this script and stageB_genes.txt):
#   Rscript stageB_subset.R "path\to\CCLE_heterogeneity_Rfiles\CCLE_scRNAseq_CPM.RDS"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Give the path to CCLE_scRNAseq_CPM.RDS")
cat("Reading", args[1], "(can take a few minutes and several GB of memory)\n"); flush.console()
x <- readRDS(args[1])
cat("Class:", class(x)[1], "| elements:", length(x), "\n")
cat("First element names:", head(names(x), 5), "\n"); flush.console()
genes <- trimws(readLines("stageB_genes.txt")); genes <- genes[nzchar(genes)]
keep <- grep("LUNG|BREAST|PANCREAS", names(x), value = TRUE, ignore.case = TRUE)
cat("Cell lines kept:", length(keep), "\n"); print(keep); flush.console()
if (length(keep) == 0) stop("No cell line names contain LUNG, BREAST or PANCREAS. Paste the printout.")
parts <- list(); tab <- data.frame()
for (n in keep) {
  m <- x[[n]]
  g <- intersect(rownames(m), genes)
  m2 <- as.matrix(m[g, , drop = FALSE])
  m2 <- round(log2(m2 / 10 + 1), 2)
  colnames(m2) <- paste0(n, "|", colnames(m2))
  parts[[n]] <- m2
  tab <- rbind(tab, data.frame(line = n, cells = ncol(m2), genes = nrow(m2)))
}
common <- Reduce(intersect, lapply(parts, rownames))
out <- do.call(cbind, lapply(parts, function(p) p[common, , drop = FALSE]))
cat("Cells:", ncol(out), "| genes:", nrow(out), "\n"); print(tab)
con <- gzfile("stageB_subset.csv.gz", "w"); write.csv(out, con, quote = FALSE); close(con)
cat("Wrote stageB_subset.csv.gz\n")
