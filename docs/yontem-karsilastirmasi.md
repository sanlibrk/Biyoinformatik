# Aşama 3 · Aynı RNA-seq deneyi, üç analiz yöntemi

[Çalışmanın ana sayfası](../README.md) · [← Aşama 2](hat-duyarlilik-analizi.md) · [Aşama 4 →](dis-veri-karsilastirmasi.md)

## Soru

Bir hücre hattını çıkarmanın etkisini ölçtük. Şimdi hücre hatlarını **sabit tutup yöntemi değiştiriyoruz**: Genlerin etki yönleri ve keşif listeleri ne kadar benzer? Bu bir doğruluk yarışı değil. Üç yöntem de aynı dört hattı ve sekiz örneği kullanıyor; bağımsız veriyle doğrulama yapmıyoruz.

## Sabit olan ve değişen parçalar

Sabit: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) NCBI gen sayımları, GeneID sırası, 16.802 genlik ön filtre, `~ donor + condition` tasarımı, Dex/kontrol karşıtlığı ve yöntem başına BH q < 0,05. Yöntemlerin normalizasyonu ve istatistiksel testi farklı; dolayısıyla farkın tek başına hangi bileşenden kaynaklandığını bu deney ayırmaz. İki R yöntemi birbirleriyle **aynı TMM faktörlerini** kullanır.

| Yöntem | Genetikçi için neyi ölçer? | Mühendis için algoritma farkı |
| --- | --- | --- |
| PyDESeq2 | Aynı hattın Dex ve kontrol örnekleri arasındaki RNA ifade farkı | Medyan oranı ölçekleme; negatif binom model; Wald testi. Bu, Aşama 1’deki A modelidir. |
| edgeR QL | Aynı biyolojik karşıtlık | TMM ölçekleme; negatif binom modele quasi-likelihood katmanı ve F testi. Klasik `estimateDisp → glmQLFit → glmQLFTest` akışı kullanıldı. |
| limma-voom | Aynı biyolojik karşıtlık | TMM → log₂ sayım/milyon ve hassasiyet ağırlıkları → ağırlıklı doğrusal model ve ampirik Bayes ile dengelenmiş t-testi. |

**Kod mimarisi:** [compare_r.R](../src/compare_r.R) sayım matrisini ve tasarımı iki R analizinde ortak kullanır ve p/q değerlerini dışa aktarır. [compare_methods.py](../src/compare_methods.py) Python, R ve hat-çıkarma sonuçlarını GeneID üzerinden karşılaştırır, iki R yönteminin BH hesabını ayrı hesapla doğrular ve sonuçları raporlar.

## Sonuçlar

| Yöntem | q hesaplanan | q < 0,05 | Artan / azalan |
| --- | ---: | ---: | ---: |
| PyDESeq2 | 16.802 | 4.454 | 2.413 / 2.041 |
| edgeR QL | 16.802 | 5.559 | 2.853 / 2.706 |
| limma-voom | 16.802 | 5.602 | 2.877 / 2.725 |

| Yöntem çifti | Ortak keşif | Ortak ve aynı yön | Jaccard¹ | Etki sırası uyumu² |
| --- | ---: | ---: | ---: | ---: |
| PyDESeq2 / edgeR QL | 4.334 | 4.334 | 0,763 | 0,998 |
| PyDESeq2 / limma-voom | 4.341 | 4.341 | 0,760 | 0,998 |
| edgeR QL / limma-voom | 5.504 | 5.504 | 0,973 | 0,999 |

¹ Ortak keşif sayısı / en az bir yöntemde keşfedilen gen sayısı.  
² Her iki yöntemde q hesaplanan genlerin log₂FC değerleri arasındaki Spearman sıra korelasyonu.

**4.323 gen**, üç yöntemde de aynı yönde istatistiksel olarak anlamlıydı. Bu kümenin **2.417 geni** ayrıca Aşama 2’de dört hat-çıkarma tekrarının tamamında aynı yönde ve anlamlı kaldı. Bu bir **tarama önceliği listesi**; yeni bir birleşik q değeri üretmez ve biyolojik doğrulama yerine geçmez.

| Örnek gen | PyDESeq2 log₂FC | edgeR log₂FC | limma-voom log₂FC | Üç yöntem + dört hat testi |
| --- | ---: | ---: | ---: | --- |
| CRISPLD2 | 2,63 | 2,62 | 2,62 | Evet |
| FKBP5 | 4,03 | 4,00 | 3,99 | Evet |
| TSC22D3 | 3,21 | 3,21 | 3,24 | Evet |

![Yöntemler arası benzerlik ve ortak tarama kümesi](../outputs/methods/method_agreement.png)

## Uygulama ve savunma soruları

1. **Koda dokunmadan:** `summary.json` dosyasından iki yöntemin ortak ve birleşim sayısını bul; Jaccard’ı elle hesapla. Yüksek Spearman ile daha düşük Jaccard çelişir mi? Hayır: biri genlerin etki sırasını, diğeri bir q eşiğiyle oluşan listenin örtüşmesini ölçer.
2. **Eşiği değiştir:** Çıktı tablolarında q < 0,01 ve q < 0,05 için ortak genleri karşılaştır. Etki büyüklüğü aynı kalırken liste değişebilir. Analiz varsayımını değiştirirsen yeni sonucu ana sonucun yerine sessizce yazma.
3. **Hocaya bir cümle:** “Hem hücre hattı seçimine hem analiz yöntemine daha az duyarlı genleri ayırdım; aynı veriyi kullandığım için bunu bağımsız doğrulama diye sunmuyorum.”
4. **Bir sonraki araştırma becerisi:** Bağımsız bir veri seti kullanmadan önce doku, koşul, örnekleme ve karşıtlığı uyumlu seç; aday listesini ve başarı kriterini dış sonuçları görmeden belirle.

## Yalnız R ile üç aşama

edgeR eşleşmeli modelde **5.559**, eşleşmesiz modelde **2.292** gen buldu; 2.292’si ortaktı. Dört hat-çıkarma tekrarında, tam eşleşmeli modeldeki genlerin **2.964’ü** aynı yönde anlamlı kalmayı sürdürdü. edgeR ve limma-voom arasında **5.504** gen ortak ve aynı yönlüydü. Bunların **2.964’ü**, edgeR hat-çıkarma ölçütünü de geçti. Bu rakamlar, Python’daki hat-çıkarma sonuçlarından ayrı tutulur.

[Yalnız R özet tablosu](../outputs/methods/r_summary.csv) · [Tekrar özeti](../outputs/methods/r_fold_summary.csv) · [Gen düzeyinde eşleşme ve tekrarlar](../outputs/methods/r_pairing_and_folds.csv.gz) · [Uygulamalı atölye](r-atolyesi.md)

## Çalıştırma

Repoda sağlanan [R ortam tanımı](../environment-r.yml) ile edgeR ve limma kur. Proje kökünde şu iki komut yeterli:

```bash
Rscript src/compare_r.R
Rscript src/check_r.R
```

PyDESeq2’yi de karşılaştırmaya eklemek için ilk iki Python aşamasını tamamla ve `python src/compare_methods.py` çalıştır.

Doğrulanan ortam: R version 4.5.3 (2026-03-11); edgeR 4.10.7; limma 3.68.5.

[Sayısal özet](../outputs/methods/summary.json) · [Her gen için R çıktıları](../outputs/methods/r_gene_results.csv.gz) · [Ortak ve kararlı adaylar (CSV)](../outputs/methods/robust_gene_set.csv)

**Yöntem kaynakları:** [Love ve ark. · DESeq2](https://doi.org/10.1186/s13059-014-0550-8) · [Chen ve ark. · edgeR QL](https://pubmed.ncbi.nlm.nih.gov/27508061/) · [Law ve ark. · voom](https://doi.org/10.1186/gb-2014-15-2-r29) · [Robinson ve Oshlack · TMM](https://doi.org/10.1186/gb-2010-11-3-r25).
