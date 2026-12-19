# Aşama 4 · Deksametazon yanıtı budesonid verisine taşınıyor mu?

[Çalışmanın ana sayfası](../README.md) · [← Aşama 3](yontem-karsilastirmasi.md)

## Biyolojik soru

Aynı hücre tipi (insan hava yolu düz kası), farklı bir glukokortikoid: ilk deneyde 18 saat 1 µM deksametazon; ikinci deneyde 24 saat 100 nM budesonid ve taşıyıcı kontrolü. [Himes ve ark., GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) · [Kan ve ark., GSE94335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94335) · [İkinci deneyin makalesi](https://pubmed.ncbi.nlm.nih.gov/30694689/).

Bu çalışma **aynı deneyin tekrarı değil**. Doku aynı olsa da ilaç, doz, süre, kütüphane hazırlığı ve kullanılan analiz farklı. GEO örnekleri ayrı serilere ait, fakat **en az bir hücre hattı tekrar kullanılmış görünüyor**. [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) kontrol/deksametazon örneklerini `N61311` olarak adlandırıyor; [GenomeSpace örnek tablosunda](https://recipes.genomespace.org/page/cegs-2017/) aynı çalışmanın `SRR1039508` ve `SRR1039509` kayıtları `N061311` olarak geçiyor. [Kan ve ark., Ek Tablo E1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6604213/#app1) de budesonid `28766` ve taşıyıcı kontrol `28771` için `N061311` kodunu veriyor. Bu örtüşme çıkarımı, tüm donörlerin eşleştiği anlamına gelmez. Aşağıdaki sonuçlar mevcut 16 örneğin betimleyici karşılaştırmasıdır; donör düzeyinde bağımsız doğrulama değildir. Bu çift çıkarılarak henüz yeniden hesaplama yapılmadı. Sonuç bir klinik etki tahmini veya protein düzeyinde doğrulama değildir.

## Bilgisayar tarafı: neyi, nasıl ölçtük?

1. **Paneli ikinci veriye bakmadan tanımla.** İlk deneydeki edgeR analizinde dört hat-çıkarma tekrarında da anlamlı ve aynı yönde kalan 2.964 gen. CRISPLD2, FKBP5 ve TSC22D3 ayrıca önceki raporda belirtilmiş örnek genler.
2. **Kimlikleri güvenli eşleştir.** Bir tarafta NCBI Gene ID, diğer tarafta Ensembl ID. [NCBI Gene tablosundaki](https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/) açık, iki yönde tekil bağlantıları kullan; belirsiz eşleşmeleri ele. Sadece gen sembolü benzerliğine güvenme.
3. **Numuneleri seç.** GEO SOFT ile yayımlanan TPM tablosunu numune kodundan birleştir. Astım olmayan 16 örnek: sekiz budesonid, sekiz taşıyıcı kontrolü. Yayımlanan tablodaki numune etiketleri tekil örnek kodları; aynı donöre ait iki örneğin doğrulanmış bağlantısı bu akışta kullanılmıyor. Bu yüzden dış kısım **eşleştirilmiş istatistiksel model değil**, betimleyici grup karşılaştırması.
4. **Transkriptleri gene topla.** Her numune ve gen için izoform TPM’lerini topla; sonra log₂(TPM + 1) al. İki grubun log değer ortalamalarını çıkar. On altı örneği de bulunan ve ortalama gen TPM’si en az 1 olan genleri tut. TPM'yi ham sayım yerine edgeR'a verme.
5. **İşaretleri karşılaştır.** İlk çalışmanın eşli edgeR log₂ kat değişimi ile ikinci deneyin ortalama log₂(TPM + 1) farkı farklı ölçülerdir; ana karşılaştırma yalnız işarettir. Sıfır farkı yön paydasından çıkar. Küçük farkların etkisini görmek için ayrıca mutlak ikinci farkı en az 0,25 olanları raporla. Bu eşik biyolojik anlamlılık veya istatistiksel anlamlılık eşiği değildir. Spearman katsayısını betimleyici ver; genleri bağımsız tekrar gibi sayma.

## Bulgular

| Adım | Gen |
| --- | ---: |
| İlk deneyde sabitlenen panel | 2.964 |
| Tekil NCBI–Ensembl eşleşmesi | 2.789 |
| İkinci deneyin 16 örneğinde de bulunan | 2.645 |
| Ortalama TPM ≥ 1 ve sıfır olmayan fark | 2.477 |
| Değişim yönü aynı | 2.153 / 2.477 (%86,9) |
| Mutlak fark ≥ 0,25 alt kümesinde yönü aynı | 1.662 / 1.751 (%94,9) |

| Gen | İlk deney: edgeR log₂ kat değişimi | İkinci deney: ortalama log₂(TPM + 1) farkı |
| --- | ---: | ---: |
| CRISPLD2 | +2,62 | +3,55 |
| FKBP5 | +4,00 | +4,52 |
| TSC22D3 | +3,21 | +4,44 |

Yön uyumu seçilmiş ve ölçülebilmiş panelle sınırlıdır; 2.153 genin ikinci deneyde istatistiksel olarak anlamlı olduğunu söylemez. Öte yandan dış deneyde ölçülen farkların sıralaması da ilk deneyle benzer: Spearman ρ = 0,818 (betimleyici). Eşleşmeyen veya filtrelenen genler “ters yönde” sayılmadı. İkinci aşamanın aynı yön bulgusu düz kas hücrelerindeki steroid yanıtının farklı bir deneye kısmen taşınabildiğini düşündürür; klinik etkinliği ya da etki büyüklüğünün aynılığını göstermez.

## Yeniden çalıştır

Repo kökünde (R 4.5.3 ile doğrulandı; bu aşama ilave R paketi gerektirmez):

```sh
Rscript src/external_r.R
```

İlk çalışmada NCBI’den yaklaşık 116 MiB veri iner. İsteğe bağlı olarak ilk argüman indirme önbelleği, ikinci argüman çıktı dizinidir. İndirilen GEO dosyaları sabit özetlerle kontrol edilir. Donmuş kimlik dönüşümü repoda saklıdır; kaynağı `Homo_sapiens.gene_info.gz`, alınan kopyanın SHA-256 değeri `2fbd54440bd990977a345038290a632dcdc84514a785dd6f95d8994719162047`. Aynı kopyayla `Rscript src/external_crosswalk.R /dosya/Homo_sapiens.gene_info.gz` bağlantı tablosunu yeniden üretir.

[Örnek listesi](../outputs/external/samples.csv) · [Sonuç özeti](../outputs/external/summary.csv) · [Örnek genler](../outputs/external/reference_genes.csv) · [Tüm eşleşen genler](../outputs/external/gene_directions.csv).

## Kendin kontrol et

`reference_genes.csv` dosyasını R’de aç. CRISPLD2’nin ikinci sütun grubundaki fark işaretini ilk deneyinkiyle karşılaştır. Sonra kendine sor: **Neden ikinci deneyde pozitif fark bulmak, iki ilacın aynı büyüklükte etki ettiğini göstermez?** Bir sonraki bilimsel adım, donör eşlerini örnek notlarından güvenilir biçimde çözmek ve aynı sayım/ölçüm yöntemiyle eşli bir karşılaştırma kurmaktır.
