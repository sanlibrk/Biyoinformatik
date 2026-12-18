# Kaynaklar ve veri kökeni

1. [NCBI GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778): çalışma tasarımı ve GSM kimlikleri. [NCBI ham sayım matrisi](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE52778&format=file&file=GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz) (GRCh38.p13). [NCBI sayım ürünü açıklaması](https://www.ncbi.nlm.nih.gov/geo/info/faq.html). Özgün GEO FPKM dosyası bu girdi değildir.
2. Himes BE ve ark. (2014). RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells. PLOS ONE 9:e99625. [DOI](https://doi.org/10.1371/journal.pone.0099625). Özgün çalışmanın işleme hattı ve genom referansı farklıdır.
3. Love MI, Huber W, Anders S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. [DOI](https://doi.org/10.1186/s13059-014-0550-8).
4. Muzellec B, Teleńczuk M, Cabeli V, Andreux M. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics 39:btad547. [DOI](https://doi.org/10.1093/bioinformatics/btad547).
5. Benjamini Y, Hochberg Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. JRSS B 57:289–300. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
6. GeneID: [CRISPLD2](https://www.ncbi.nlm.nih.gov/gene/83716), [FKBP5](https://www.ncbi.nlm.nih.gov/gene/2289), [TSC22D3](https://www.ncbi.nlm.nih.gov/gene/1831). Diğer genler NCBI GeneID ile raporlanır.

Kaynak dosya SHA-256: **8f5d0adafcb5d943338e196b99aa87dd8ca2515927450627b7443328a3956603**. NCBI’nin 16 örnekli sayım matrisinden dört Dex ve dört kontrol örneği seçildi. Ham FASTQ indirilmedi; hizalama, izoform analizi, yolak zenginleştirmesi ve bağımsız klinik doğrulama yapılmadı.
