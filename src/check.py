"""Cross-check results independently against input and BH calculation."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1]
out=root/'outputs'
s=json.loads((out/'summary.json').read_text())
source=root/'input/GSE52778_counts.tsv.gz'
assert hashlib.sha256(source.read_bytes()).hexdigest()==s['sha256']
raw=pd.read_csv(source,sep='\t',dtype={'GeneID':str},index_col=0)
meta=pd.read_csv(root/'input/samples.csv',index_col=0)
assert raw.shape==(s['genes_input'],16) and len(meta)==8 and meta.donor.nunique()==4
assert (pd.crosstab(meta.donor,meta.condition).values==1).all()
keep=raw[meta.index].ge(10).sum(axis=1).ge(4)
assert int(keep.sum())==s['genes_filtered']
sets=[]; res=[]
for name in ('paired','unpaired'):
    d=pd.read_csv(out/f'{name}_results.csv.gz',dtype={'GeneID':str},index_col=0)
    assert d.index.equals(raw.index[keep])
    pp=d[['pvalue','padj']].dropna().sort_values('pvalue')
    assert len(pp)==s['models'][name]['q_available'] and d.pvalue.isna().equals(d.padj.isna())
    p=pp.pvalue.to_numpy()
    manual=np.minimum(1,np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    assert np.allclose(manual,pp.padj,atol=1e-12,rtol=1e-9)
    hits=d[d.padj.lt(.05)]
    assert len(hits)==s['models'][name]['fdr']
    assert (hits.log2FoldChange>0).sum()==s['models'][name]['up']
    assert (hits.log2FoldChange<0).sum()==s['models'][name]['down']
    assert (hits.log2FoldChange.abs()>=1).sum()==s['models'][name]['fdr_and_abs_lfc_ge_1']
    sets.append(set(hits.index)); res.append(d)
a,b=sets
assert (len(a&b),len(a-b),len(b-a))==(s['overlap'],s['paired_only'],s['unpaired_only'])
assert np.isclose(len(a&b)/len(a|b),s['jaccard'])
c=res[0][['log2FoldChange','padj']].join(res[1][['log2FoldChange','padj']],rsuffix='_b').dropna()
assert len(c)==s['n_common_q'] and np.isclose(spearmanr(c.log2FoldChange,c.log2FoldChange_b).statistic,s['lfc_spearman'])
for name,f in s['reference_genes'].items():
    for df,side in zip(res,('a','b')):
        d=df.loc[f['gene_id']]
        assert d.symbol==name and np.isclose(d.log2FoldChange,f['lfc_'+side]) and np.isclose(d.padj,f['q_'+side],atol=0)
qc=pd.read_csv(out/'sample_qc.csv',index_col=0)
assert qc.index.equals(meta.index) and np.array_equal(qc.raw_library,raw[meta.index].sum())
assert (qc.size_factor>0).all() and len(pd.read_csv(out/'pca_scores.csv'))==8 and 0<sum(s['pc_percent'])<=100
print('PASS: kaynak özeti, örnek eşleri, filtre, BH, yönler, örtüşme, genler, PCA, QC.')
