"""Leave one complete donor pair out; compare each refit against the full paired fit."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analyze import load, fit, ALPHA, GENES, OUT, SHA256

DEST = OUT / "sensitivity"
FORMULA = "~ donor + condition"

def main():
    DEST.mkdir(parents=True, exist_ok=True)
    counts, meta = load()
    counts = counts.loc[:, counts.ge(10).sum(axis=0).ge(4)]
    full = pd.read_csv(OUT / "paired_results.csv.gz", dtype={"GeneID": str}, index_col="GeneID")
    with (OUT / "summary.json").open() as h:
        baseline = json.load(h)
    if baseline["sha256"] != SHA256 or not full.index.equals(counts.columns):
        raise ValueError("Tam model ile GEO matrisi uyuşmuyor; önce src/analyze.py çalıştırın.")
    grid = full[["log2FoldChange", "padj"]].rename(columns={"log2FoldChange":"full_lfc","padj":"full_q"})
    full_sig = grid.full_q.lt(ALPHA)
    summary = []
    focus = []
    cols_q, cols_lfc = [], []
    for i, donor in enumerate(meta.donor.cat.categories, 1):
        tag = f"H{i}"
        keep = meta.donor.ne(donor)
        subset = counts.loc[keep]
        submeta = meta.loc[keep].copy()
        submeta["donor"] = submeta.donor.cat.remove_unused_categories()
        if len(submeta) != 6 or not pd.crosstab(submeta.donor, submeta.condition).eq(1).all().all():
            raise ValueError("Her tekrar üç eksiksiz hat içermeli.")
        observed = subset.sum(axis=0).gt(0)
        _, result, rank = fit(subset.loc[:, observed], submeta, FORMULA)
        lfc, q = f"{tag}_lfc", f"{tag}_q"
        cols_lfc.append(lfc); cols_q.append(q)
        grid[lfc], grid[q] = result.log2FoldChange, result.padj
        sig = grid[q].lt(ALPHA)
        both = grid.full_q.notna() & grid[q].notna()
        both_sig = sig & full_sig
        delta = (grid.loc[both, lfc] - grid.loc[both, "full_lfc"]).abs()
        summary.append(dict(removed_label=tag, removed_donor=str(donor), removed_samples=";".join(meta.index[~keep]),
            n_samples=len(submeta), design_rank=rank, residual_df=len(submeta)-rank,
            all_zero_in_subset=int((~observed).sum()), q_available=int(grid[q].notna().sum()),
            jointly_tested=int(both.sum()), fold_significant=int(sig.sum()),
            shared_significant=int(both_sig.sum()), full_only_testable=int((full_sig & ~sig & both).sum()),
            full_sig_missing_q=int((full_sig & grid[q].isna()).sum()),
            fold_only_testable=int((~full_sig & sig & both).sum()),
            fold_sig_missing_full_q=int((sig & grid.full_q.isna()).sum()),
            opposite_sign_shared=int((np.sign(grid[lfc]).ne(np.sign(grid.full_lfc)) & both_sig).sum()),
            full_hit_retention=float(both_sig.sum()/full_sig.sum()),
            jaccard=float(both_sig.sum()/(sig | full_sig).sum()),
            lfc_spearman=float(spearmanr(grid.loc[both,"full_lfc"],grid.loc[both,lfc]).statistic),
            median_abs_lfc_shift=float(delta.median()), p95_abs_lfc_shift=float(delta.quantile(.95))))
        for gene, symbol in GENES.items():
            focus.append(dict(GeneID=gene,symbol=symbol,removed_label=tag,full_lfc=grid.at[gene,"full_lfc"],
                fold_lfc=grid.at[gene,lfc],full_q=grid.at[gene,"full_q"],fold_q=grid.at[gene,q]))
    grid["n_folds_tested"] = grid[cols_q].notna().sum(axis=1)
    grid["n_folds_significant"] = grid[cols_q].lt(ALPHA).sum(axis=1)
    matching = grid[cols_lfc].apply(np.sign).eq(np.sign(grid.full_lfc), axis=0)
    grid["n_folds_significant_same_direction"] = (matching.to_numpy() & grid[cols_q].lt(ALPHA).to_numpy()).sum(axis=1)
    grid["stable_full_hit"] = full_sig & grid.n_folds_significant_same_direction.eq(len(cols_q))
    distribution = {str(k):int((full_sig & grid.n_folds_significant_same_direction.eq(k)).sum()) for k in range(5)}
    metrics = dict(dataset="GSE52778",source_sha256=SHA256,gene_universe=len(grid),alpha=ALPHA,
        full_hits=int(full_sig.sum()),stable_full_hits=int(grid.stable_full_hit.sum()),
        stable_fraction=float(grid.stable_full_hit.sum()/full_sig.sum()),full_hit_fold_distribution=distribution,folds=summary)
    (DEST / "summary.json").write_text(json.dumps(metrics,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(summary).to_csv(DEST / "folds.csv",index=False,float_format="%.12g")
    focus_df = pd.DataFrame(focus)
    focus_df.to_csv(DEST / "reference_genes.csv",index=False,float_format="%.12g")
    grid.to_csv(DEST / "gene_stability.csv.gz",float_format="%.12g",compression={"method":"gzip","mtime":0})
    plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False})
    fig, (ax, bx) = plt.subplots(1,2,figsize=(11,4.1), layout="constrained")
    ax.bar(distribution.keys(),distribution.values(),color=["#A7B0BC"]*4+["#087C70"])
    ax.set(xlabel="Aynı yönde q < 0,05 olan tekrar sayısı",ylabel="Tam modelde bulunan genler",title="A · 4.454 keşfin sağlamlığı")
    ax.bar_label(ax.containers[0],padding=3,fontsize=9); ax.margins(y=.14)
    tags = ["Tam",*[row["removed_label"]+" hariç" for row in summary]]
    for (symbol, group), color in zip(focus_df.groupby("symbol",sort=False),["#087C70","#5254A7","#AC4768"]):
        bx.plot(tags,[group.full_lfc.iloc[0],*group.fold_lfc],marker="o",label=symbol,color=color)
    bx.axhline(0,ls="--",color="#A7B0BC",lw=1)
    bx.set(ylabel="log₂ kat değişimi (Dex / kontrol)",title="B · Üç örnek genin etki büyüklüğü")
    bx.legend(frameon=False); bx.tick_params(axis="x",labelrotation=15)
    fig.savefig(DEST / "donor_sensitivity.png",dpi=145,facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    main()
