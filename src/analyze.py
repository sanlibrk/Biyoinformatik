"""Reproduce the GSE52778 donor-blocking experiment from the NCBI count matrix."""
from pathlib import Path
import hashlib, importlib.metadata, json, platform, sys
from urllib.request import urlopen
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import spearmanr
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
INP, OUT = ROOT / 'input', ROOT / 'outputs'
URL = ('https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE52778'
       '&format=file&file=GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz')
SHA256 = '8f5d0adafcb5d943338e196b99aa87dd8ca2515927450627b7443328a3956603'
ALPHA = 0.05
GENES = {'83716':'CRISPLD2', '2289':'FKBP5', '1831':'TSC22D3'}
THEME = {'Control':'#5254A7', 'Dex':'#087C70'}

def get_counts():
    path = INP / 'GSE52778_counts.tsv.gz'
    if not path.exists():
        with urlopen(URL, timeout=90) as handle:
            data = handle.read()
        if hashlib.sha256(data).hexdigest() != SHA256:
            raise ValueError('NCBI dosyasının SHA-256 değeri değişmiş; kaynak sürümünü doğrulayın.')
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError('Yerel sayım matrisi doğrulanamadı.')
    return path

def load():
    raw = pd.read_csv(get_counts(), sep='\t', dtype={'GeneID':'str'}, index_col='GeneID')
    meta = pd.read_csv(INP / 'samples.csv', index_col='sample')
    if raw.shape[1] != 16 or not raw.index.is_unique or not meta.index.is_unique:
        raise ValueError('16 kaynak örnek ve benzersiz kimlikler bekleniyor.')
    if not pd.crosstab(meta.donor, meta.condition).eq(1).all().all() or meta.shape[0] != 8 or meta.donor.nunique() != 4:
        raise ValueError('Dört eksiksiz Dex/kontrol çifti gerekli.')
    counts = raw.loc[:, meta.index].T
    if counts.isna().any().any() or not counts.ge(0).all().all() or not all(np.issubdtype(t, np.integer) for t in counts.dtypes):
        raise ValueError('Negatif olmayan tam sayı sayımlar bekleniyor.')
    meta['condition'] = pd.Categorical(meta.condition, categories=['Control','Dex'])
    meta['donor'] = pd.Categorical(meta.donor)
    return counts, meta

def fit(counts, meta, formula):
    dds = DeseqDataSet(counts=counts, metadata=meta.copy(), design=formula,
                      refit_cooks=False, n_cpus=2, quiet=True)
    x = np.asarray(dds.obsm['design_matrix'])
    rank = int(np.linalg.matrix_rank(x))
    if rank != x.shape[1]:
        raise ValueError('Model matrisi tam sıralı değil.')
    dds.deseq2()
    stat = DeseqStats(dds, contrast=['condition','Dex','Control'], alpha=ALPHA,
                      cooks_filter=True, independent_filter=False, n_cpus=2, quiet=True)
    stat.summary()
    return dds, stat.results_df.rename_axis('GeneID'), rank

def table(df, file):
    df.to_csv(OUT / file, float_format='%.12g', compression={'method':'gzip','mtime':0} if file.endswith('.gz') else None)

def fig(name):
    plt.tight_layout()
    plt.savefig(OUT / name, dpi=145, facecolor='white')
    plt.close()

def plots(meta, counts, dds, paired, both):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':'#182644','axes.edgecolor':'#b3c4ce','axes.titleweight':'bold'})
    normal = pd.DataFrame(dds.layers['normed_counts'], index=counts.index, columns=dds.var_names)
    log = np.log2(normal + 1)
    features = log.var().sort_values(ascending=False, kind='stable').head(500).index
    m = PCA(n_components=2, svd_solver='full')
    coordinates = pd.DataFrame(m.fit_transform(log[features]), index=log.index, columns=['PC1','PC2']).join(meta)
    table(coordinates, 'pca_scores.csv')
    plt.figure(figsize=(8,4.6))
    for i, (_, pair) in enumerate(coordinates.groupby('donor', observed=True), 1):
        plt.plot(pair.PC1, pair.PC2, lw=1.3, color='#93a4b1', zorder=1)
        p = pair.loc[pair.condition.eq('Dex')].iloc[0]
        plt.annotate('H'+str(i), (p.PC1,p.PC2), xytext=(7,5), textcoords='offset points', fontsize=9)
    for kind, p in coordinates.groupby('condition', observed=True):
        plt.scatter(p.PC1,p.PC2,label=kind,c=THEME[kind],s=90,edgecolor='white',zorder=3)
    pc = list(100*m.explained_variance_ratio_)
    plt.margins(x=.12); plt.xlabel(f'PC1 · %{pc[0]:.1f}'); plt.ylabel(f'PC2 · %{pc[1]:.1f}')
    plt.title('Örnek profilleri: en değişken 500 gen',loc='left'); plt.legend(frameon=False)
    fig('01_pca.png')
    colors = np.where(paired.padj.lt(ALPHA), np.where(paired.log2FoldChange.gt(0),'#087C70','#AC4768'),'#A4ADB9')
    y = -np.log10(paired.padj.clip(lower=1e-300))
    plt.figure(figsize=(8,4.6)); plt.scatter(paired.log2FoldChange,y,c=colors,s=7,alpha=.62,linewidths=0)
    plt.axhline(-np.log10(ALPHA), color='#5254A7',ls='--',lw=1)
    for g,name in GENES.items():
        if g in paired.index and np.isfinite(y[g]):
            plt.annotate(name,(paired.loc[g,'log2FoldChange'],y[g]),xytext=(5,6),textcoords='offset points',fontsize=8)
    plt.xlabel('log₂ kat değişimi (Dex / kontrol)'); plt.ylabel('−log₁₀ düzeltilmiş p')
    plt.title('Eşleşmeli model: etki ve istatistiksel kanıt',loc='left'); fig('02_volcano.png')
    plt.figure(figsize=(8,4.6))
    plt.scatter(both.log2fc_unpaired,both.log2fc_paired,s=8,c='#087C70',alpha=.22,linewidths=0)
    low, high = both[['log2fc_unpaired','log2fc_paired']].min().min(), both[['log2fc_unpaired','log2fc_paired']].max().max()
    plt.plot([low,high],[low,high],ls='--',color='#5254A7',lw=1)
    plt.xlabel('Model B · eşleşmesiz log₂FC'); plt.ylabel('Model A · eşleşmeli log₂FC')
    plt.title('Aynı gen için model tahmini karşılaştırması',loc='left'); fig('03_model_compare.png')
    plt.figure(figsize=(8,4.6)); ax=plt.gca()
    for i,(donor, pair) in enumerate(meta.groupby('donor', observed=True),1):
        vals=list(normal.loc[pair.sort_values('condition').index,'83716'])
        ax.plot([0,1],vals,marker='o',label=f'H{i} · {donor}',lw=1.5)
    ax.set_xticks([0,1],['Kontrol','Dex']); plt.ylabel('Normalize sayım (CRISPLD2)')
    plt.title('CRISPLD2: her hattın kendi kontrolüyle karşılaştırılması',loc='left')
    plt.legend(frameon=False); fig('04_crispld2.png')
    return pc, normal

def main():
    OUT.mkdir(exist_ok=True)
    counts, meta = load()
    keep = counts.ge(10).sum(axis=0).ge(4)
    filtered = counts.loc[:,keep]
    model_a, paired, rank_a = fit(filtered,meta,'~ donor + condition')
    model_b, unpaired, rank_b = fit(filtered,meta,'~ condition')
    for result in (paired, unpaired):
        result.insert(0,'symbol', result.index.map(GENES).fillna(''))
    table(paired, 'paired_results.csv.gz')
    table(unpaired, 'unpaired_results.csv.gz')
    pa, pb = set(paired.index[paired.padj.lt(ALPHA)]), set(unpaired.index[unpaired.padj.lt(ALPHA)])
    compare = paired[['log2FoldChange','padj']].rename(columns={'log2FoldChange':'log2fc_paired','padj':'q_paired'}).join(
        unpaired[['log2FoldChange','padj']].rename(columns={'log2FoldChange':'log2fc_unpaired','padj':'q_unpaired'}))
    common_stats = compare.dropna()
    pc, normal = plots(meta,counts,model_a,paired,common_stats)
    qc = meta.assign(raw_library=counts.sum(axis=1), detected_genes=counts.gt(0).sum(axis=1),
                     size_factor=model_a.obs['size_factors'].to_numpy())
    table(qc, 'sample_qc.csv')
    table(paired.loc[list(GENES)],'reference_genes.csv')
    table(paired.sort_values(['padj','pvalue']).head(30),'top30_paired.csv')
    focus = {}
    for g,symbol in GENES.items():
        value=paired.loc[g]
        b=unpaired.loc[g]
        focus[symbol]={'gene_id':g,'lfc_a':float(value.log2FoldChange),'q_a':float(value.padj),
                       'lfc_b':float(b.log2FoldChange),'q_b':float(b.padj),
                       'positive_pairs':int(sum(normal.loc[pair.sort_values('condition').index[1],g] >
                                                 normal.loc[pair.sort_values('condition').index[0],g]
                                                 for _,pair in meta.groupby('donor',observed=True)))}
    summary = {'dataset':'GSE52778','sha256':SHA256,'n_geo_samples':16,'n_samples':len(meta),'n_donors':meta.donor.nunique(),
        'genes_input':counts.shape[1], 'genes_filtered':int(keep.sum()), 'alpha':ALPHA, 'pc_percent':pc,
        'min_reads':int(qc.raw_library.min()), 'max_reads':int(qc.raw_library.max()),
        'models':{key:{'rank':rank,'residual_df':len(meta)-rank,'q_available':int(res.padj.notna().sum()),
                        'fdr':len(ids),'up':int((res.padj.lt(ALPHA)&res.log2FoldChange.gt(0)).sum()),
                        'down':int((res.padj.lt(ALPHA)&res.log2FoldChange.lt(0)).sum()),
                        'fdr_and_abs_lfc_ge_1':int((res.padj.lt(ALPHA)&res.log2FoldChange.abs().ge(1)).sum())}
                  for key,res,rank,ids in [('paired',paired,rank_a,pa),('unpaired',unpaired,rank_b,pb)]},
        'overlap':len(pa & pb), 'paired_only':len(pa-pb), 'unpaired_only':len(pb-pa),
        'jaccard':len(pa&pb)/len(pa|pb), 'lfc_spearman':float(spearmanr(common_stats.log2fc_paired,common_stats.log2fc_unpaired).statistic),
        'n_common_q':len(common_stats),'reference_genes':focus,
        'versions':{p:importlib.metadata.version(p) for p in ('pydeseq2','pandas','numpy','scipy','scikit-learn','matplotlib','formulaic','anndata')},'python':platform.python_version()}
    (OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__ == '__main__':
    main()
