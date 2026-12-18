# Run from the repository root with R only. Python is not required.
suppressPackageStartupMessages({library(edgeR); library(limma)})
out <- "outputs/methods"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
path <- "input/GSE52778_counts.tsv.gz"
fingerprint <- "8f5d0adafcb5d943338e196b99aa87dd8ca2515927450627b7443328a3956603"
if (!file.exists(path)) {
  url <- paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE52778",
                "&format=file&file=GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz")
  temporary <- paste0(path, ".part")
  options(timeout = max(getOption("timeout"), 90L))
  download.file(url, temporary, mode = "wb", quiet = TRUE)
  stopifnot(unname(tools::sha256sum(temporary)) == fingerprint, file.rename(temporary, path))
}
stopifnot(unname(tools::sha256sum(path)) == fingerprint)
raw <- read.delim(gzfile(path), check.names = FALSE, colClasses = c(GeneID = "character"))
meta <- read.csv("input/samples.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(raw$GeneID), !anyDuplicated(meta$sample), nrow(meta) == 8L,
          length(unique(meta$donor)) == 4L, all(table(meta$donor, meta$condition) == 1L))
x <- as.matrix(raw[, meta$sample])
rownames(x) <- raw$GeneID
stopifnot(!anyNA(x), all(x >= 0), all(x == floor(x)))
x <- x[rowSums(x >= 10L) >= 4L, , drop = FALSE]
stopifnot(nrow(x) == 16802L, !anyDuplicated(rownames(x)))
meta$donor <- factor(meta$donor)
meta$condition <- factor(meta$condition, levels = c("Control", "Dex"))
design <- model.matrix(~ donor + condition, data = meta)
stopifnot(qr(design)$rank == 5L, ncol(design) == 5L)
coef <- match("conditionDex", colnames(design))
stopifnot(!is.na(coef))
y <- normLibSizes(DGEList(counts = x), method = "TMM")
# The classic, dispersion-estimation + quasi-likelihood pipeline is used on purpose.
edge_test <- function(y, design) {
  which_coef <- match("conditionDex", colnames(design))
  stopifnot(qr(design)$rank == ncol(design), !is.na(which_coef))
  edge <- glmQLFit(estimateDisp(y, design), design, robust = FALSE, legacy = TRUE)
  glmQLFTest(edge, coef = which_coef)$table
}
et <- edge_test(y, design)
eu <- edge_test(y, model.matrix(~ condition, data = meta))
# No extra filtering between the two R methods. The design and TMM factors match.
v <- voom(y, design, plot = FALSE)
lim <- eBayes(lmFit(v, design))
stopifnot(identical(rownames(et), rownames(x)), identical(rownames(lim$coefficients), rownames(x)))
p1 <- et$PValue
p2 <- lim$p.value[, coef]
stopifnot(all(is.finite(p1) & p1 >= 0 & p1 <= 1), all(is.finite(p2) & p2 >= 0 & p2 <= 1))
con <- gzfile(file.path(out, "r_gene_results.csv.gz"), "w")
write.csv(data.frame(GeneID = rownames(x), edger_lfc = et$logFC, edger_p = p1,
                     edger_q = p.adjust(p1, method = "BH"), voom_lfc = lim$coefficients[,coef],
                     voom_p = p2, voom_q = p.adjust(p2, method = "BH")), con, row.names = FALSE)
close(con)
write.csv(data.frame(sample=meta$sample, raw_reads_filtered=y$samples$lib.size,
                     tmm=y$samples$norm.factors), file.path(out,"r_library_factors.csv"), row.names = FALSE)
writeLines(c(R.version.string, paste("edgeR", packageVersion("edgeR")),
             paste("limma", packageVersion("limma"))), file.path(out,"r_versions.txt"))

stopifnot(identical(rownames(eu), rownames(x)))
sig <- function(q) !is.na(q) & q < .05
q_pair <- p.adjust(et$PValue, "BH")
q_unpair <- p.adjust(eu$PValue, "BH")
q_voom <- p.adjust(p2, "BH")
full <- sig(q_pair)
unpaired <- sig(q_unpair)
v_sig <- sig(q_voom)
phase1 <- data.frame(GeneID = rownames(x), paired_lfc = et$logFC,
                     paired_q = q_pair, unpaired_lfc = eu$logFC, unpaired_q = q_unpair)
folds <- list()
hits <- integer(nrow(x))
stable <- full
for (d in levels(meta$donor)) {
  keep <- meta$donor != d
  m <- droplevels(meta[keep, , drop = FALSE])
  z <- x[, keep, drop = FALSE]
  z <- z[rowSums(z) > 0L, , drop = FALSE]
  y_fold <- normLibSizes(DGEList(counts = z), method = "TMM")
  design_fold <- model.matrix(~ donor + condition, data = m)
  stopifnot(nrow(m) == 6L, ncol(design_fold) == 4L, all(table(m$donor,m$condition) == 1L))
  fit <- edge_test(y_fold, design_fold)
  ix <- match(rownames(x), rownames(fit))
  lf <- fit$logFC[ix]
  q <- p.adjust(fit$PValue, "BH")[ix]
  good <- sig(q)
  same <- !is.na(lf) & sign(lf) == sign(et$logFC)
  hits <- hits + as.integer(good & same)
  stable <- stable & good & same
  folds[[d]] <- data.frame(donor = d, genes_tested = sum(!is.na(q)),
    hits = sum(good), shared = sum(full & good), shared_same_direction = sum(full & good & same))
  phase1[[paste0(d,"_lfc")]] <- lf
  phase1[[paste0(d,"_q")]] <- q
}
stopifnot(identical(stable, full & hits == 4L))
phase1$same_direction_folds <- hits
phase1$r_stable <- stable
zout <- gzfile(file.path(out,"r_pairing_and_folds.csv.gz"), "w")
write.csv(phase1, zout, row.names = FALSE)
close(zout)
write.csv(do.call(rbind, folds), file.path(out,"r_fold_summary.csv"), row.names = FALSE)
v_dir <- sign(et$logFC) == sign(lim$coefficients[,coef])
rc <- full & v_sig & v_dir
numbers <- c(genes=nrow(x), paired_edger=sum(full), unpaired_edger=sum(unpaired),
  shared_paired_unpaired=sum(full & unpaired), stable_edger_all_four=sum(stable),
  paired_voom=sum(v_sig), r_methods_same_direction=sum(rc), r_methods_plus_r_stability=sum(rc & stable))
write.csv(data.frame(metric=names(numbers), value=as.integer(numbers)),file.path(out,"r_summary.csv"),row.names=FALSE)
cat("R-only PASS: four paired omissions, three full fits, BH summaries.\n")
print(numbers)
