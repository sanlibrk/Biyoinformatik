"""Independently check the published fold summaries against gene-level tables."""
import json, math
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analyze import OUT, INP, SHA256, GENES, ALPHA

def main():
    loc = OUT / "sensitivity"
    report = json.loads((loc / "summary.json").read_text())
    data = pd.read_csv(loc / "gene_stability.csv.gz", dtype={"GeneID":str}, index_col="GeneID")
    original = pd.read_csv(OUT / "paired_results.csv.gz", dtype={"GeneID":str}, index_col="GeneID")
    meta = pd.read_csv(INP / "samples.csv")
    assert report["source_sha256"] == SHA256 and report["alpha"] == ALPHA
    assert data.index.equals(original.index) and data.index.is_unique and len(data) == report["gene_universe"]
    np.testing.assert_allclose(data.full_lfc,original.log2FoldChange,equal_nan=True)
    np.testing.assert_allclose(data.full_q,original.padj,equal_nan=True)
    assert len(report["folds"]) == 4 and {row["removed_donor"] for row in report["folds"]} == set(meta.donor)
    fs = data.full_q.lt(ALPHA)
    assert fs.sum() == report["full_hits"]
    support = np.zeros(len(data),dtype=int); significant = support.copy(); available = support.copy()
    for row in report["folds"]:
        tag = row["removed_label"]
        removed = meta.loc[meta.donor.eq(row["removed_donor"])]
        assert set(removed.condition) == {"Dex","Control"} and len(removed) == 2
        assert set(row["removed_samples"].split(";")) == set(removed["sample"])
        assert row["n_samples"] == 6 and row["design_rank"] == 4 and row["residual_df"] == 2
        q, lf = data[tag+"_q"], data[tag+"_lfc"]
        assert q.dropna().between(0,1).all()
        success = q.lt(ALPHA)
        same = np.sign(lf).eq(np.sign(data.full_lfc))
        both = q.notna() & data.full_q.notna()
        shared = fs & success
        assert row["q_available"] == q.notna().sum() and row["jointly_tested"] == both.sum()
        assert row["fold_significant"] == success.sum() and row["shared_significant"] == shared.sum()
        assert row["full_only_testable"] == (fs & ~success & both).sum()
        assert row["full_sig_missing_q"] == (fs & q.isna()).sum()
        assert row["fold_only_testable"] == (~fs & success & both).sum()
        assert row["fold_sig_missing_full_q"] == (success & data.full_q.isna()).sum()
        assert row["opposite_sign_shared"] == (shared & ~same).sum()
        assert math.isclose(row["full_hit_retention"], shared.sum()/fs.sum())
        assert math.isclose(row["jaccard"],shared.sum()/(fs | success).sum())
        # CSV serializes 12 significant digits, so tiny additional ties are possible.
        assert abs(row["lfc_spearman"]-spearmanr(lf[both],data.full_lfc[both]).statistic) < 1e-7
        support += (success & same).to_numpy()
        significant += success.to_numpy()
        available += q.notna().to_numpy()
    np.testing.assert_array_equal(data.n_folds_tested,available)
    np.testing.assert_array_equal(data.n_folds_significant,significant)
    np.testing.assert_array_equal(data.n_folds_significant_same_direction,support)
    stable = fs & (support==4)
    np.testing.assert_array_equal(data.stable_full_hit,stable)
    assert stable.sum()==report["stable_full_hits"]
    assert math.isclose(report["stable_fraction"],stable.sum()/fs.sum())
    assert {str(i):int((fs & (support==i)).sum()) for i in range(5)}==report["full_hit_fold_distribution"]
    focus = pd.read_csv(loc / "reference_genes.csv",dtype={"GeneID":str})
    assert len(focus)==12 and set(focus.GeneID)==set(GENES)
    for r in focus.itertuples():
        assert r.symbol==GENES[r.GeneID] and np.isclose(r.fold_lfc,data.at[r.GeneID,r.removed_label+"_lfc"])
    print(f"PASS: 4 çift-çıkarma tekrarı; {len(data)} gen; {stable.sum()}/{fs.sum()} kararlı keşif.")

if __name__ == "__main__":
    main()
