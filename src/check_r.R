# R-only checks and a small guided analysis. Run after src/compare_r.R.
p <- "outputs/methods/"
a <- read.csv(gzfile(paste0(p, "r_pairing_and_folds.csv.gz")), colClasses=c(GeneID="character"))
b <- read.csv(gzfile(paste0(p, "r_gene_results.csv.gz")), colClasses=c(GeneID="character"))
c <- read.csv(paste0(p, "r_summary.csv"))
meta <- read.csv("input/samples.csv")
folds <- read.csv(paste0(p, "r_fold_summary.csv"))
s <- setNames(c$value, c$metric)
stopifnot(nrow(a) == 16802L, identical(a$GeneID,b$GeneID), !anyDuplicated(a$GeneID),
          identical(sort(folds$donor),sort(unique(meta$donor))))
stopifnot(isTRUE(all.equal(a$paired_lfc,b$edger_lfc)),
          isTRUE(all.equal(a$paired_q,b$edger_q)))
check_bh <- function(p,q) {
  expected <- p.adjust(p, "BH")
  stopifnot(all(abs(q-expected) <= abs(expected)*1e-12 + .Machine$double.xmin))
}
check_bh(b$edger_p,b$edger_q)
check_bh(b$voom_p,b$voom_q)
sig <- function(q) !is.na(q) & q < .05
hits <- integer(nrow(a))
full <- sig(a$paired_q)
for (d in folds$donor) {
  lf <- a[[paste0(d,"_lfc")]]
  q <- a[[paste0(d,"_q")]]
  good <- sig(q)
  same <- !is.na(lf) & sign(lf)==sign(a$paired_lfc)
  row <- folds[folds$donor==d,]
  stopifnot(row$hits==sum(good),row$genes_tested==sum(!is.na(q)),
            row$shared==sum(full & good),row$shared_same_direction==sum(full & good & same))
  hits <- hits + as.integer(good & same)
}
rs <- full & hits==4L
r_pair <- full & sig(b$voom_q) & sign(b$edger_lfc)==sign(b$voom_lfc)
stopifnot(all(hits==a$same_direction_folds), identical(rs,a$r_stable),
          s[["paired_edger"]]==sum(full), s[["unpaired_edger"]]==sum(sig(a$unpaired_q)),
          s[["shared_paired_unpaired"]]==sum(full & sig(a$unpaired_q)),
          s[["stable_edger_all_four"]]==sum(rs), s[["paired_voom"]]==sum(sig(b$voom_q)),
          s[["r_methods_same_direction"]]==sum(r_pair), s[["r_methods_plus_r_stability"]]==sum(r_pair & rs))
print(s)
cat("PASS (yalnız R): örnek hatları, GeneID sırası, BH ve üç aşama özeti.\n")
