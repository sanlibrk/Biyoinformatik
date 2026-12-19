# Run from repo root: Rscript src/external_r.R [download-cache] [output-dir]
args <- commandArgs(TRUE)
cache <- if (length(args)) args[1] else file.path(tempdir(), "GSE94335")
out <- if (length(args) >= 2L) args[2] else "outputs/external"
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(timeout = 240)
get_input <- function(name, url, md5) {
  path <- file.path(cache, name)
  if (!file.exists(path)) {
    partial <- paste0(path, ".part")
    on.exit(unlink(partial))
    stopifnot(download.file(url, partial, mode = "wb", quiet = TRUE) == 0L,
              identical(unname(tools::md5sum(partial)), md5),
              file.rename(partial, path))
  }
  stopifnot(identical(unname(tools::md5sum(path)), md5))
  path
}
base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94335/"
tpm_path <- get_input("tpm.gz", paste0(base, "suppl/GSE94335_PostQC_all_sample_TPM.txt.gz"),
                      "29c7d8b47fb23a0640cce50c898dc233")
meta_path <- get_input("meta.gz", paste0(base, "soft/GSE94335_family.soft.gz"), "287b888df19d8d4c7bcc221ef190b1ab")

panel <- subset(read.csv("outputs/methods/r_pairing_and_folds.csv.gz", colClasses = c(GeneID = "character")), r_stable)
refs <- read.csv("outputs/reference_genes.csv", colClasses = c(GeneID = "character"))
effects <- read.csv("outputs/methods/r_gene_results.csv.gz", colClasses = c(GeneID = "character"))
stopifnot(!anyDuplicated(panel$GeneID), nrow(panel) == 2964L, !anyDuplicated(effects$GeneID))
map <- read.csv("input/external_crosswalk.csv", colClasses = "character")
stopifnot(!anyDuplicated(map$GeneID), !anyDuplicated(map$ensembl), all(refs$GeneID %in% map$GeneID))

con <- gzfile(meta_path, "rt")
soft <- readLines(con); close(con)
indices <- grep("^\\^SAMPLE = GSM", soft)
parse_block <- function(i) {
  j <- if (i < length(indices)) indices[i + 1L] - 1L else length(soft)
  block <- soft[indices[i]:j]
  field <- function(key) {
    x <- grep(paste0("^", key), block, value = TRUE)
    stopifnot(length(x) == 1L)
    sub(paste0("^", key), "", x)
  }
  c(gsm = field("\\^SAMPLE = "), sample_id = field("!Sample_title = "),
    disease = field("!Sample_characteristics_ch1 = disease state: "),
    condition = field("!Sample_characteristics_ch1 = treatment: "))
}
metadata <- as.data.frame(t(vapply(seq_along(indices), parse_block, character(4))))
stopifnot(nrow(metadata) == 34L, all(grepl("^GSM[0-9]+$", metadata$gsm)),
          !anyDuplicated(metadata$sample_id), !anyDuplicated(metadata$gsm))
metadata$tpm_sample <- paste(metadata$disease,
  ifelse(metadata$condition == "budesonide", "BUD", "control"),
  metadata$sample_id, sep = "_")
non_asthma <- subset(metadata, disease == "non_asthma")
stopifnot(nrow(non_asthma) == 16L, all(table(non_asthma$condition) == 8L))
write.csv(non_asthma, file.path(out, "samples.csv"), row.names = FALSE)

# Accumulate isoform TPM within each sample, before taking logarithms.
# Never supply TPM or estimated counts to a count-based model in this comparison.
m <- matrix(0, nrow(map), nrow(non_asthma), dimnames = list(map$ensembl, non_asthma$tpm_sample))
present <- matrix(FALSE, nrow(m), ncol(m))
con <- gzfile(tpm_path, "rt")
stopifnot(identical(readLines(con, n = 1L),
  "target_id sample est_counts tpm eff_len len condition ens_gene ext_gene"))
repeat {
  lines <- readLines(con, n = 100000L)
  if (!length(lines)) break
  cols <- strsplit(lines[startsWith(sub("^[^ ]+ ", "", lines), "non_asthma_")], " ", fixed = TRUE)
  if (!length(cols)) next
  g <- match(vapply(cols, `[`, character(1), 8L), map$ensembl)
  keep <- !is.na(g)
  if (!any(keep)) next
  cols <- cols[keep]
  s <- match(vapply(cols, `[`, character(1), 2L), non_asthma$tpm_sample)
  values <- as.numeric(vapply(cols, `[`, character(1), 4L))
  stopifnot(!anyNA(s), all(is.finite(values) & values >= 0))
  index <- g[keep] + (s - 1L) * nrow(m)
  summed <- rowsum(values, index, reorder = FALSE)
  target <- as.integer(rownames(summed))
  m[target] <- m[target] + summed[, 1L]
  present[target] <- TRUE
}
close(con)
complete <- rowSums(present) == ncol(m)
above_one <- rowMeans(m) >= 1
usable <- complete & above_one
logm <- log2(m + 1)
external <- rowMeans(logm[, non_asthma$condition == "budesonide", drop = FALSE]) -
  rowMeans(logm[, non_asthma$condition == "vehicle", drop = FALSE])
external[!usable] <- NA_real_
rows <- data.frame(map, in_panel = map$GeneID %in% panel$GeneID,
  first_edger_log2fc = effects$edger_lfc[match(map$GeneID, effects$GeneID)],
  second_log2_tpm1_difference = external, mean_tpm = rowMeans(m),
  all_16_samples = complete)
rows$same_direction <- with(rows, sign(first_edger_log2fc) == sign(second_log2_tpm1_difference))
rows$same_direction[!is.na(external) & external == 0] <- NA
benchmark <- rows[match(refs$GeneID, rows$GeneID), ]
stopifnot(all(benchmark$all_16_samples), all(is.finite(benchmark$second_log2_tpm1_difference)))
included <- with(rows, in_panel & !is.na(same_direction))
sensitivity <- included & abs(external) >= .25
metric <- c(panel_total = nrow(panel), mapped_one_to_one = sum(rows$in_panel),
  measured_all_16 = sum(rows$in_panel & complete),
  eligible_nonzero = sum(included), same_direction = sum(rows$same_direction[included]),
  eligible_abs_ge_025 = sum(sensitivity),
  same_direction_abs_ge_025 = sum(rows$same_direction[sensitivity]),
  spearman = cor(rows$first_edger_log2fc[included], external[included], method = "spearman"))
stopifnot(sum(included) > 0L, !anyNA(metric), all(is.finite(metric)))
write.csv(rows, file.path(out, "gene_directions.csv"), row.names = FALSE, na = "")
write.csv(benchmark, file.path(out, "reference_genes.csv"), row.names = FALSE)
write.csv(data.frame(metric = names(metric), value = unname(metric)),
  file.path(out, "summary.csv"), row.names = FALSE)
print(metric)
print(benchmark[, c("Symbol", "first_edger_log2fc", "second_log2_tpm1_difference", "same_direction")])
