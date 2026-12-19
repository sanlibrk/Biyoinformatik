# Regenerate the frozen crosswalk from the documented NCBI Gene snapshot.
# Rscript src/external_crosswalk.R /path/to/Homo_sapiens.gene_info.gz
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
x <- read.delim(args[1], quote = "", comment.char = "", colClasses = "character")
panel <- subset(read.csv("outputs/methods/r_pairing_and_folds.csv.gz", colClasses = c(GeneID = "character")), r_stable)
refs <- read.csv("outputs/reference_genes.csv", colClasses = c(GeneID = "character"))
has_ens <- grepl("Ensembl:ENSG[0-9]+", x$dbXrefs)
x <- x[has_ens, ]
hits <- regmatches(x$dbXrefs, gregexpr("Ensembl:ENSG[0-9]+", x$dbXrefs))
mapping <- data.frame(GeneID = rep(x$GeneID, lengths(hits)),
                      Symbol = rep(x$Symbol, lengths(hits)),
                      ensembl = sub("Ensembl:", "", unlist(hits)))
mapping <- unique(mapping)
unique_both <- function(v) !(duplicated(v) | duplicated(v, fromLast = TRUE))
mapping <- mapping[unique_both(mapping$GeneID) & unique_both(mapping$ensembl), ]
mapping <- mapping[mapping$GeneID %in% union(panel$GeneID, refs$GeneID), ]
write.csv(mapping[order(as.integer(mapping$GeneID)), ], "input/external_crosswalk.csv", row.names = FALSE)
