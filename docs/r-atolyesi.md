# R ile biyoinformatik atölyesi | Veriden savunmaya

Bu atölyenin hedefi, yalnızca komut çalıştırmak değil, **hangi biyolojik soruyu hangi modelle cevapladığını açıklamak**. İlk çalışma RNA-seq üzerine. Girdi NCBI gen sayımlarıdır; FASTQ hizalama bu atölyenin parçası değildir.

## 1. Eşleşmeyi gözünle gör

Proje kökünde:

```r
meta <- read.csv("input/samples.csv")
meta$condition <- factor(meta$condition, levels = c("Control", "Dex"))
table(meta$donor, meta$condition)
design <- model.matrix(~ donor + condition, meta)
dim(design)
qr(design)$rank
```

**Alıştırma:** Bir hattı iki örneğiyle çıkar ve tasarımı tekrar kur. Niçin tek satır değil, iki satır?  
**Kontrol:** Tam tasarım 8 × 5 ve sıra 5; bir çift çıkarılınca 6 × 4 ve sıra 4. Hatların başlangıç düzeyini koşul etkisinden ayırıyoruz; 8 kütüphane 8 bağımsız donör değil.

## 2. İşaret, etki ve kanıtı ayır

```r
r <- read.csv(gzfile("outputs/methods/r_gene_results.csv.gz"))
cris <- r[r$GeneID == 83716, ]
cris[c("edger_lfc", "voom_lfc", "edger_q", "voom_q")]
2 ^ cris$edger_lfc
```

**Alıştırma:** CRISPLD2’nin edgeR tahminini doğal ölçeğe çevir ve bir cümleyle yaz.  
**Kontrol:** log₂FC yaklaşık +2,62; modelin tahmin ettiği göreli RNA ifadesi yaklaşık 6,17 kat. “Protein 6,17 kat arttı” demek yanlış. q değeri ise etki büyüklüğü değil, çoklu test düzeltmesinden sonraki istatistiksel kanıt ölçüsüdür.

## 3. Eşik ile yöntem farkını ayır

```r
e05 <- r$edger_q < 0.05
v05 <- r$voom_q < 0.05
sum(e05 & v05) / sum(e05 | v05)
sum(r$edger_q < 0.01 & r$voom_q < 0.01)
cor(r$edger_lfc, r$voom_lfc, method = "spearman")
```

**Alıştırma:** 0,05 ve 0,01 eşiklerinde ortak listeyi karşılaştır. Etkilerin sırası benzerken liste uzunluğu neden değişebilir?  
**Kontrol:** İlk Jaccard yaklaşık 0,973. İkinci eşik, her gen için tahmin edilen etkiyi değiştirmez; sadece hangi bulgulara “eşik altında” dediğimizi değiştirir.

## 4. Beş dakikalık sözlü prova

- **1 dk · Biyoloji:** “Dört hattın Dex ve kontrol örneklerine baktım. Ölçüm RNA ifadesi; protein veya klinik etki değil.”
- **2 dk · Algoritma:** “Eş yapısını önce tasarım matrisine yazdım; TMM ile kütüphane ölçeğini hesaba kattım. edgeR ve voom aynı soruyu farklı istatistiksel modellerle sınadı.”
- **1 dk · Sağlamlık:** “Her seferinde bir hattı iki örneğiyle çıkardım. Üç hat kalınca bazı p/q değerlerinin değişmesi, ilgili etkinin biyolojik olarak yok olduğunu göstermez.”
- **1 dk · Sınırlılık:** “Yöntemler aynı veriye bakıyor. Ortak genler başka veriyle doğrulamak için öncelik; bağımsız doğrulama değil.”

**Kendi çalışmanı savunabildiğini nasıl anlarsın?** Yukarıdaki kodda bir eşiği değiştirip sonucu hesapla; sonra bunun veri, model, yoksa karar kuralı üzerinde bir değişiklik olduğunu doğru adlandır.

## Buradan sonra

Bir sonraki deney, uyumlu **bağımsız bir açık veri setinde** önceden belirlenmiş genlerin etki yönünü sınamak. Sonra farklı bir açık veriyle örnek kalite kontrolü ve fonksiyonel zenginleştirme üzerinde ayrı çalışmalar yapılabilir. Bunlar çalışma başlıkları; bu depoda tamamlanmış sonuç olarak sunulmuyor.

[Genetikçi/mühendis anlatımı](analiz-tasarimi.md) · [Yöntem karşılaştırması](yontem-karsilastirmasi.md) · [Hat duyarlılığı](hat-duyarlilik-analizi.md)
