# Biyoinformatik | RNA-seq ve eşleşmeli deney tasarımı

**Araştırma sorusu:** Aynı hücre hattını kendi kontrolüyle karşılaştırmak, deksametazon yanıtında farklı ifade edilen genlerin listesini nasıl değiştiriyor?

Çalışma dört adımda ilerliyor: önce model tasarımı, sonra sağlamlık, yöntem uyumu ve son olarak ayrı bir deneyle karşılaştırma.

## Çalışmanın bilimsel akışı

| Aşama | Araştırma sorusu | İnceleme |
| --- | --- | --- |
| **1 · Deney tasarımı** | Hücre hattı eşleşmesini hesaba katmak neyi değiştiriyor? | [Model, algoritma ve kod mimarisi](docs/analiz-tasarimi.md) |
| **2 · Sağlamlık** | Sonucu tek bir hücre hattı mı taşıyor? | [Dört hat-çıkarma tekrarı](docs/hat-duyarlilik-analizi.md) |
| **3 · Yöntem uyumu** | Aynı örneklerde edgeR, limma-voom ve PyDESeq2 ne kadar uyuşuyor? | [Üç yöntemin karşılaştırması](docs/yontem-karsilastirmasi.md) |
| **4 · Dış veri** | Deksametazonda görülen değişim yönü budesonid deneyinde de görülüyor mu? | [Dış veri karşılaştırması](docs/dis-veri-karsilastirmasi.md) |

## Aşama 1 · Eşleşmeli ve eşleşmesiz deney tasarımı

[NCBI GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) serisinden sekiz RNA-seq kütüphanesi seçildi: dört hattın her birinde bir Dex, bir kontrol. NCBI’nin GRCh38.p13 gen sayımları kullanıldı. 16.802 gen ortak düşük sayım ön filtresini geçti.

| PyDESeq2 modeli | Karşılaştırma | BH q < 0,05 |
| --- | --- | ---: |
| **A** · hat + koşul | Aynı hat içinde Dex/kontrol | **4.454** |
| **B** · yalnız koşul | Hat terimi olmadan Dex/kontrol | **3.202** |

Eşleşmeyi modele eklemek keşif listesini değiştirdi. Daha uzun liste, yöntemin doğruluğunu veya gerçek biyolojik pozitif sayısını tek başına ölçmez. CRISPLD2 için A modelinde log₂FC **+2,63**; bu RNA düzeyindeki bir yeniden analizdir, bağımsız doğrulama değildir.

![PCA: kontrol ve Dex örnekleri, hücre hatlarına göre birleştirilmiş](outputs/01_pca.png)

## Aşama 2 · Tek bir hücre hattı sonucu taşıyor mu?

Her seferinde bir hattın **hem Dex hem kontrol** örneğini çıkardık ve eşleşmeli modeli kalan üç çiftle yeniden kurduk. Birinci aşamadaki ana sonuçları değiştirmeden, etki yönlerinin ve istatistiksel keşif listesinin bu değişikliğe ne kadar duyarlı olduğunu ölçtük.

[Sağlamlık raporu ve sunum eki](docs/hat-duyarlilik-analizi.md) · [Dört tekrarın özeti](outputs/sensitivity/folds.csv) · [Gen bazında tam sonuç](outputs/sensitivity/gene_stability.csv.gz)

![Dört tekrar boyunca keşif listesinin ve örnek genlerin davranışı](outputs/sensitivity/donor_sensitivity.png)

## Aşama 3 · Aynı sonuçlar farklı yazılımla da çıkıyor mu?

PyDESeq2, edgeR QL ve limma-voom aynı sekiz örnekte ve aynı eşleşmeli tasarımda karşılaştırıldı. Hem üç yöntemin ortak bulgularını hem de bunlardan dört hat-çıkarma tekrarına dayananları ayrı raporladık. Bu karşılaştırma bağımsız biyolojik doğrulama değildir.

[Yöntem karşılaştırması ve alıştırmalar](docs/yontem-karsilastirmasi.md) · [Tam R sonuçları](outputs/methods/r_gene_results.csv.gz) · [Ortak ve kararlı genler](outputs/methods/robust_gene_set.csv)

![Üç yöntemin bulguları ve aynı yönde desteklenen genler](outputs/methods/method_agreement.png)

## Aşama 4 · Değişim yönü başka bir steroid deneyinde de görülüyor mu?

[Açıklamalı dış veri karşılaştırması](docs/dis-veri-karsilastirmasi.md) · [Sonuç özeti](outputs/external/summary.csv) · [CRISPLD2, FKBP5, TSC22D3](outputs/external/reference_genes.csv)

GSE94335 ile R’de değişim yönünü karşılaştırdık. Hücre tipi aynı; ilaç, doz ve süre farklı. Karşılaştırılabilen 2.477 genin 2.153’ü (%86,9) aynı yönde değişti. Bu, ikinci deneyde istatistiksel anlamlılığın veya birebir biyolojik doğrulamanın kanıtı değil.

## Rapor, sunum ve öğrenme rehberi

| İçerik | Ne için? |
| --- | --- |
| [Akademik rapor (PDF)](docs/akademik-rapor.pdf) | Araştırma sorusu, model, bulgular ve sınırlılıklar |
| [16 slaytlık ders sunumu (PDF)](docs/sunum.pdf) · [Konuşma notları](docs/konusma-notlari.md) | Ders sunumu ve sözlü anlatım |
| [Görselli öğrenme rehberi (PDF)](docs/ogrenme-rehberi.pdf) | Biyolojik mantık, kod, mini alıştırmalar ve savunma soruları |
| [Analiz tasarımı](docs/analiz-tasarimi.md) · [Kaynaklar](docs/kaynaklar.md) | Kararların gerekçesi ve veri kökeni |

## R ile baştan sona çalıştır

[Açıklamalı R atölyesi](docs/r-atolyesi.md) · [Yalnız R sonuç özeti](outputs/methods/r_summary.csv) · [Dört tekrarın R özeti](outputs/methods/r_fold_summary.csv)

**Dört aşamanın tamamı için Python gerekmez.** Doğrulanan R paket sürümleri [ortam tanımında](environment-r.yml). Windows’ta edgeR ve limma, R ve BiocManager ile kurulabilir; aynı paket sürümleri Windows’ta doğrulanmadı.

    Rscript src/compare_r.R
    Rscript src/check_r.R
    Rscript src/external_r.R

İlk çalıştırmada R, NCBI sayımlarını indirir ve SHA-256 ile doğrular. İlk iki komut Aşama 1–3’ü çalıştırıp denetler; üçüncü komut Aşama 4’ün dış veri karşılaştırmasını üretir.

## İsteğe bağlı · Python ile önceki analizi yeniden üret

Python 3.12 ve internet erişimi gerekir. Girdi ilk çalıştırmada NCBI’den alınır ve SHA-256 doğrulanır. Windows’ta ikinci satırdan itibaren Python komutları için sanal ortamın .venv/Scripts/python.exe yolunu kullan.

    python -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python src/analyze.py
    .venv/bin/python src/check.py
    .venv/bin/python src/sensitivity.py
    .venv/bin/python src/check_sensitivity.py

R ve Python yöntemlerini aynı tabloda karşılaştırmak için önce Aşama 1–3 için verilen R komutlarını, ardından aynı Python ortamında `python src/compare_methods.py` çalıştır.

PDF’leri üretmek için aynı ortamda requirements-docs.txt paketlerini kur ve python src/render.py çalıştır. DejaVu Sans yazı tipleri farklı bir konumdaysa BIO_FONT_DIR değişkenini ayarla. Belgeler, analizde üretilen özet ve grafikleri kullanır.

## Çıktıları denetle

- [Örnek çizelgesi](input/samples.csv) · [Örnek kalite kontrolü](outputs/sample_qc.csv) · [Tam sayısal özet](outputs/summary.json)
- Tam sonuç: [A (CSV.gz)](outputs/paired_results.csv.gz) · [B (CSV.gz)](outputs/unpaired_results.csv.gz) · [İlk 30 (CSV)](outputs/top30_paired.csv) · [Üç referans gen (CSV)](outputs/reference_genes.csv)
- [PCA koordinatları](outputs/pca_scores.csv) · [Volkan grafiği](outputs/02_volcano.png) · [A/B etki uyumu](outputs/03_model_compare.png) · [CRISPLD2 çift grafiği](outputs/04_crispld2.png)

Tam sonuçlarda GeneID, ortalama normalize sayım, log₂FC, standart hata, Wald istatistiği, p ve BH düzeltilmiş p bulunur. Eksik q, o modelde gen için geçerli düzeltilmiş sonuç bulunmadığını gösterir.

**Kapsam:** FASTQ’dan hizalama, protein ölçümü veya bağımsız klinik doğrulama yapılmadı. Dört hatlı bu yeniden analizden hasta düzeyinde sonuç çıkarılmaz.
