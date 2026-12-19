# Aşama 2 · RNA-seq sonuçları tek bir hücre hattına mı bağlı?

[Çalışmanın ana sayfası](../README.md) · [← Aşama 1](analiz-tasarimi.md) · [Aşama 3 →](yontem-karsilastirmasi.md)

## Araştırma sorusu

İlk aşamada aynı hücre hattını kendi kontrolüyle eşleştirmek, anlamlı bulunan genlerin listesini değiştirdi. İkinci aşamada başka bir soru sorduk: **Kalan üç hücre hattı, tam modeldeki bulguları ne kadar destekliyor?** Bu çalışma yeni bir deney değil; [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) verisinin iç sağlamlık analizidir.

## Deney tasarımı

- Tam model: sekiz kütüphane, dört hücre hattı, her hatta bir Dex ve bir kontrol. Model: `~ donor + condition`; karşıtlık: Dex / kontrol.
- Dört tekrarın her birinde bir hattın **iki örneğini birlikte** çıkardık. Bir örneği tek başına çıkarmak eşleşmeyi bozardı.
- Tam verideki **16.802 genlik ön filtreyi** sabit tuttuk. Her tekrar kalan altı kütüphaneyle boyut faktörlerini, saçılımı ve model katsayılarını yeniden tahmin etti. Kalan altı örnekte tamamı sıfır olan genler fit edilmez; geçerli q yoksa gen 'anlamsız' değil 'test edilemedi' olarak ayrı sayılır.
- Wald testi ve her tekrarda kendi geçerli p değerleri için Benjamini–Hochberg düzeltmesi. `q < 0,05` koşulunu tam modelde ve dört tekrarın hepsinde sağlayan, ayrıca **log₂FC yönü değişmeyen** genleri 'kararlı' olarak tanımladık.
- Bu kural **bir p değeri birleştirme yöntemi veya bağımsız doğrulama değildir**. Tekrarların örnekleri örtüşür. Ön filtre karşılaştırılabilirlik için tam veriden geldiği için bu bir tahmin/çapraz doğrulama deneyi değildir.

## Ölçülen sonuçlar

Tam modeldeki **4.454 keşfin 2.417’i (%54,3)** dört tekrarın hepsinde hem anlamlı kaldı hem de yönünü korudu.

| Çıkarılan hat | q hesaplanan | Tekrarda keşif | Tam modelle ortak | Tam keşiflerin korunan payı¹ | Log₂FC sıra uyumu² | Medyan mutlak etki farkı² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H1 · N052611 | 16.802 | 3.114 | 3.048 | %68,4 | 0,965 | 0,048 |
| H2 · N061011 | 16.802 | 2.733 | 2.707 | %60,8 | 0,978 | 0,039 |
| H3 · N080611 | 16.802 | 4.031 | 3.701 | %83,1 | 0,968 | 0,051 |
| H4 · N61311 | 16.802 | 3.329 | 3.247 | %72,9 | 0,976 | 0,041 |

¹ Ortak keşif / tam modeldeki 4.454 keşif; bu sütun tek başına yön koşulu içermez.  
² Tam model ve ilgili tekrarda geçerli q olan ortak genler üzerinden. Sıra uyumu Spearman ρ, mutlak fark log₂FC birimindedir.

**Tam modelde bulunan genlerin aynı yönde anlamlı kaldığı tekrar sayısı:** 0/4: 338 · 1/4: 766 · 2/4: 530 · 3/4: 403 · 4/4: 2.417.

| Örnek gen | Tam log₂FC | Dört tekrarın log₂FC aralığı | Aynı yönde anlamlı tekrar |
| --- | ---: | ---: | ---: |
| CRISPLD2 | 2,63 | 2,48–2,88 | 4/4 |
| FKBP5 | 4,03 | 3,83–4,39 | 4/4 |
| TSC22D3 | 3,21 | 3,04–3,54 | 4/4 |

![Sol: genlerin tekrarlar boyunca korunumu. Sağ: örnek genlerin log₂FC değişimi.](../outputs/sensitivity/donor_sensitivity.png)

## Sonucu nasıl savunmalı?

Tekrarlar log₂FC sıralamasını büyük ölçüde korurken, istatistiksel eşiği geçen listenin boyutu değişebilir. Bir genin bir tekrarda eşik dışına çıkması, biyolojik etkinin yok olduğu anlamına gelmez. Dört çiftten üçe düşüldüğünde güç de azalır. Her tekrarda **iki artık serbestlik derecesi** kaldı; PyDESeq2 saçılım önseli için düşük serbestlik derecesi uyarısı verdi. Bu nedenle bir hattı 'aykırı' veya sonucu 'kanıtlanmış' diye etiketlemiyoruz.

## Bir slaytta anlat

**Başlık:** Bir hücre hattı çıkarıldığında hangi bulgular ayakta kalıyor?  
**Görsel:** Solda dört tekrardaki kalıcılık dağılımı, sağda üç örnek genin etki büyüklüğü.  
**Konuşma notu:** “Her seferinde bir hattın hem ilaç hem kontrol örneğini çıkardım. Tam modelde anlamlı olan 4.454 genden 2.417’i her tekrarda aynı yönde ve anlamlı kaldı. Geri kalanlar yanlış demiyorum: üç çiftle testin gücü de değişiyor ve tekrarlar bağımsız değil.”

## Yeniden çalıştır ve denetle

İlk aşamanın sayım matrisi ve tam modeli hazırsa proje kökünde `python src/sensitivity.py`, ardından `python src/check_sensitivity.py` çalıştır. [Özet JSON](../outputs/sensitivity/summary.json) · [Dört tekrar (CSV)](../outputs/sensitivity/folds.csv) · [Örnek genler (CSV)](../outputs/sensitivity/reference_genes.csv) · [16.802 genin tam sonuçları (CSV.gz)](../outputs/sensitivity/gene_stability.csv.gz).

**Yöntem kaynakları:** [Himes ve ark. · veri seti](https://doi.org/10.1371/journal.pone.0099625) · [Love ve ark. · DESeq2](https://doi.org/10.1186/s13059-014-0550-8) · [Muzellec ve ark. · PyDESeq2](https://doi.org/10.1093/bioinformatics/btad547).
