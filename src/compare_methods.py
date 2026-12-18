"""Compare paired fits by GeneID; carry forward the donor-sensitivity flag."""
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analyze import OUT, ALPHA, GENES, SHA256, get_counts, plt

M = OUT / "methods"
METHODS = {"python":"PyDESeq2", "edger":"edgeR QL", "voom":"limma-voom"}

def main():
    get_counts()  # verify the original compressed input fingerprint
    read = lambda path: pd.read_csv(path, dtype={"GeneID":str}, index_col="GeneID")
    base = read(OUT / "paired_results.csv.gz")
    r = read(M / "r_gene_results.csv.gz")
    sens = read(OUT / "sensitivity" / "gene_stability.csv.gz")
    assert base.index.is_unique and base.index.equals(r.index) and base.index.equals(sens.index)
    pairs = base[["log2FoldChange","padj"]].rename(columns={"log2FoldChange":"python_lfc","padj":"python_q"}).join(r)
    for method in ["edger","voom"]:
        p, q = pairs[method+"_p"], pairs[method+"_q"]
        assert p.between(0,1).all() and q.between(0,1).all()
        # Independent BH reconstruction; handle any ties by the reverse cumulative minimum.
        o = p.to_numpy().argsort(kind="stable")
        adjusted_sorted = np.minimum.accumulate((p.to_numpy()[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
        np.testing.assert_allclose(q.to_numpy()[o],adjusted_sorted,rtol=1e-11,atol=0)
    significant = {method:pairs[method+"_q"].lt(ALPHA) for method in METHODS}
    direction = {method:np.sign(pairs[method+"_lfc"]) for method in METHODS}
    agree = direction["python"].eq(direction["edger"]) & direction["python"].eq(direction["voom"])
    all_sig = significant["python"] & significant["edger"] & significant["voom"]
    consensus = all_sig & agree & direction["python"].ne(0)
    core = consensus & sens.stable_full_hit
    assert core.sum() <= min(sens.stable_full_hit.sum(),consensus.sum())
    method_stats = {m:{"tested":int(pairs[m+"_q"].notna().sum()),"hits":int(significant[m].sum()),
        "up":int((significant[m]&direction[m].gt(0)).sum()),
        "down":int((significant[m]&direction[m].lt(0)).sum())} for m in METHODS}
    comparisons = []
    matrix = np.eye(len(METHODS))
    for left,right in combinations(METHODS,2):
        both = pairs[left+"_q"].notna() & pairs[right+"_q"].notna()
        union = significant[left] | significant[right]
        shared = significant[left] & significant[right]
        j = float(shared.sum()/union.sum())
        signs = direction[left].eq(direction[right])
        rho = float(spearmanr(pairs.loc[both,left+"_lfc"],pairs.loc[both,right+"_lfc"]).statistic)
        comparisons.append(dict(left=left,right=right,jointly_tested=int(both.sum()),shared=int(shared.sum()),
            union=int(union.sum()),shared_same_direction=int((shared&signs).sum()),jaccard=j,spearman=rho))
        i,k=list(METHODS).index(left),list(METHODS).index(right)
        matrix[i,k]=matrix[k,i]=j
    pairs["stable_phase2"] = sens.stable_full_hit
    pairs["three_method_consensus"] = consensus
    pairs["agreement_and_robustness"] = core
    focus = {symbol:{m+"_lfc":float(pairs.at[gene,m+"_lfc"]) for m in METHODS}
        | {m+"_q":float(pairs.at[gene,m+"_q"]) for m in METHODS}
        | {"core":bool(core.at[gene])} for gene,symbol in GENES.items()}
    summary = dict(dataset="GSE52778",sha256=SHA256,genes=len(pairs),alpha=ALPHA,method_stats=method_stats,
        comparisons=comparisons,three_significant=int(all_sig.sum()),three_same_direction=int(consensus.sum()),
        stable_phase2=int(sens.stable_full_hit.sum()),agreement_and_robustness=int(core.sum()),
        reference_genes=focus,r_versions=(M/"r_versions.txt").read_text().splitlines())
    (M/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    pairs.loc[core].to_csv(M/"robust_gene_set.csv",float_format="%.12g")
    plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.4),layout="constrained",gridspec_kw={"width_ratios":[1,1.25]})
    ax.imshow(matrix,vmin=0,vmax=1,cmap="BuGn")
    labels=list(METHODS.values())
    ax.set(xticks=range(3),yticks=range(3),xticklabels=labels,yticklabels=labels,title="A · Anlamlı gen listelerinin benzerliği")
    for i in range(3):
        for j in range(3):
            ax.text(j,i,f"{matrix[i,j]:.2f}".replace(".",","),color="white" if matrix[i,j]>.8 else "#182644",ha="center",va="center")
    names=["PyDESeq2\ntam model","Üç yöntem\naynı yönde","Ek olarak dört\nhat testi de geçti"]
    values=[method_stats["python"]["hits"],int(consensus.sum()),int(core.sum())]
    bx.bar(names,values,color=["#8395AF","#4F8191","#087C70"])
    bx.bar_label(bx.containers[0],padding=3,fmt=lambda x:f"{x:,.0f}".replace(",",".")); bx.margins(y=.15)
    bx.set(ylabel="Gen sayısı",title="B · Kanıt koşulları eklendiğinde kalan küme")
    fig.savefig(M/"method_agreement.png",dpi=140,facecolor="white")
    plt.close(fig)
    print(f"PASS: {len(pairs)} aynı GeneID ve iki R modelinde BH; {int(core.sum())} ortak ve kararlı gen.")

if __name__=="__main__":
    main()
