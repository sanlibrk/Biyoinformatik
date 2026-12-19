# Aşama 1 · Deney tasarımı ve kararlar

[Çalışmanın ana sayfası](../README.md) · [Aşama 2 →](hat-duyarlilik-analizi.md)

**Soru:** Dört insan hava yolu düz kas hücre hattında, her hattın kendi kontrolünü hesaba katmak, deksametazonla ilişkili diferansiyel ifade listesini değiştiriyor mu?

## Karşılaştırma sözleşmesi

| Karar | Uygulama |
| --- | --- |
| Ölçüm | NCBI tarafından yeniden işlenmiş, GeneID düzeyinde tam sayı sayımları |
| Birim | Dört hücre hattı; her birinde bir kontrol ve bir Dex kütüphanesi |
| Ortak ön filtre | En az 4 örnekte ≥10 sayım; A ve B için aynı genler |
| A / ana model | ~ donor + condition, hat farkını hesaba katar |
| B / duyarlılık | ~ condition, hat farkını ayrı bir terim olarak kullanmaz |
| Karşıtlık | Dex / Control; log₂FC>0, Dex koşulunda daha yüksek ifade |
| Çıkarım | Wald; Benjamini–Hochberg düzeltilmiş p <0,05 |
| Ek betimleme | q<0,05 ve mutlak log₂FC≥1; ayrı bir eşik testi değil |
| Diğer ayarlar | Aşırı etkili gözlemler için Cook süzgeci açık; Cook yeniden uyumu ve bağımsız filtreleme kapalı; LFC daraltma yok |
| Çıktılar | Tüm filtreyi geçen genler, q eksikleri, A/B örtüşmesi, normalizasyon ve PCA denetimi |

## Veri ve kodun ayrımı

Kaynak matrisi gen × örnektir. Kod kimlikleri doğrular, sekiz örneği seçer ve örnek × gen yönüne çevirir. Ardından tek filtreyi uygulayıp iki model fit eder. Modelden gelen normalizasyon, ilk 500 değişken genin keşifsel PCA’sında kullanılır. Modelin Wald testinde PCA veya log dönüşümü kullanılmaz.

## Biyolog ve mühendis aynı tabloyu nasıl okur?

* **Biyolog:** Önce ölçülen şeyin mRNA düzeyinde göreli ifade olduğunu, sonra etkinin yönünü ve dört çift arasındaki tutarlılığı değerlendir.
* **Mühendis:** Girdinin hash’ini, tasarım matrisinin sırasını, büyük çıktıların satır kimliklerini ve BH hesabını doğrula. Sütun eşleştirme hatası istatistiksel model farkı gibi görünebilir.
* **Yöntem tercihi:** Negatif binom, tam sayı ve aşırı saçılımı birlikte işler. Basit t-testi bu sayım yapısına doğrudan uygun olmaz. R DESeq2 veya edgeR alternatif uygulamalardır. Burada ayrı bir alternatif yazılım karşılaştırması yapılmadı.
* **Sınır:** Aynı veriyi yeniden analiz etmek yeni deney, dış biyolojik doğrulama veya klinik sonuç değildir.


## Çekirdek mantık: Genetikçi ve bilgisayar mühendisi gözüyle

**Genetikçi için:** Her hattın başlangıçtaki ifade düzeyi farklı olabilir. Sorulan soru, «hangi hat daha çok RNA üretiyor?» değil, «aynı hat Dex koşuluna geçtiğinde bu genin göreli ifadesi hangi yönde değişiyor?» sorusudur. Bu yüzden aynı hattın kontrolü karşılaştırmayı anlamlı kılar. Model A, dört ayrı etki tahmini ortalaması değil, hatların başlangıç farkını ayırıp **ortak bir Dex etkisi** tahmin eden bir modeldir; hat–tedavi etkileşimi bu çalışmada modellenmedi. Pozitif log₂FC RNA ifadesinin Dex koşulunda daha yüksek olduğunu söyler. Protein artışını, doğrudan gen düzenlemesini veya hasta düzeyinde etkiyi göstermez.

**Mühendis için:** Sayım tablosunu iki farklı tasarım matrisiyle işliyoruz. Model A’nın sütunları sabit terim, referans dışındaki üç hat göstergesi ve Dex göstergesidir (8 × 5; sıra 5). B’de yalnızca sabit terim ve Dex vardır (8 × 2; sıra 2). Aynı örnekler, aynı gen filtresi ve aynı Dex/kontrol karşıtlığı kullanılır; planlı fark hat terimidir. Aynı hattın iki satırında hat göstergeleri değişmez, Dex göstergesi 0’dan 1’e çıkar. Böylece A’da koşul katsayısı hatların başlangıç farkından ayrılır. Bir hattı çıkardığımızda iki satırı birlikte çıkarırız; kalan tasarım 6 × 4 (sıra 4, artık serbestlik derecesi 2) olur.

## Algoritma: Sayımdan gen listesine

1. **Girdi sözleşmesi:** NCBI dosyasını SHA-256 ile doğrula. GeneID ve örnek kimliklerini eşleştir; sekiz örneğin dört eksiksiz çift olduğunu kontrol et. Tabloyu gen × örnekten örnek × gene çevir.
2. **Ortak ön filtre:** 8 örneğin en az 4’ünde ≥10 okuması olan genleri tut. Bu deneyde 39.376 genden 16.802’si kaldı. Bu adım tek başına diferansiyel ifade kararı vermez.
3. **Normalizasyon ve model:** PyDESeq2, kütüphane ölçeği için medyan oranı yaklaşımını kullanır. Gen başına negatif binom modelinde ortalama sayım, örneğin boyut faktörü ile modelin tahmini ifade düzeyinin çarpımıdır. Varyans ortalamaya ek olarak genin saçılımına bağlıdır (Var = μ + α·μ²). Ölçek, ham sayımların modele girişini engellemez; modelin içinde hesaba katılır.
4. **Hipotez ve düzeltme:** Wald testi, Dex etkisinin sıfır olup olmadığını, tahmini katsayıyı standart hatasına göre değerlendirerek sınar. Geçerli p değerleri sıralanır ve Benjamini–Hochberg ile çoklu test için düzeltilir. Karar q < 0,05’tir. Etkinin büyüklüğü ayrı sütunda (log₂FC), kanıtı ayrı sütunda (q) okunur. Bu, “her sonucun doğru olma ihtimali %95” demek değildir.
5. **Sağlamlık turu:** Her tekrarda bir hattın iki örneğini çıkar; tam veride seçilmiş gen evrenini sabit tut ama normalizasyonu, saçılımı, katsayıları ve q değerlerini kalan altı örnekte yeniden hesapla. Tam modelle aynı yön + dört tekrarda q < 0,05 koşulunu karşılayanları “kararlı” olarak işaretle. Tekrarlar örnek paylaştığından bu dış doğrulama değildir.

Burada BFS, DFS veya genler arasında yol araması yok. Gen başına istatistiksel parametre tahmini, ardından genler arasında **p değeri sıralaması ve düzeltmesi** var. Negatif binom modelinin sayısal tahminini kütüphane yapar; proje veriyi doğrular, deney tasarımını belirler, modelleri karşılaştırır ve sonuçları denetler. [Yöntem: Love ve ark.](https://doi.org/10.1186/s13059-014-0550-8) · [Uygulama: Muzellec ve ark.](https://doi.org/10.1093/bioinformatics/btad547)

## Kod mimarisi: Hangi dosya neyi yapıyor?

| Katman | Dosya / çıkış | Sorumluluk |
| --- | --- | --- |
| Veri sözleşmesi | [samples.csv](../input/samples.csv), [analyze.py](../src/analyze.py) içindeki `get_counts` ve `load` | Kaynağı ve çiftleri doğrular; modeli ham tam sayı sayımlarıyla besler. |
| Temel analiz | [analyze.py](../src/analyze.py) içindeki `fit` ve `main` | Model A/B, tam sonuçlar, keşifsel PCA ve kalite kontrolü. PCA, Wald testinin girdisi değildir. |
| Sağlamlık | [sensitivity.py](../src/sensitivity.py) | Aynı model işlevini dört alt kümede çağırır; sonuçları GeneID ile birleştirir. |
| Doğrulama | [check.py](../src/check.py), [check_sensitivity.py](../src/check_sensitivity.py) | Yayımlanan tablolarla örnek eşlerini, keşif sayılarını, yönleri ve özetleri tutarlılık açısından denetler. Yeni bir biyolojik deney değildir. |
| Sunum | [render.py](../src/render.py), [Aşama 2 raporu](hat-duyarlilik-analizi.md) | Ölçülmüş sonuçları grafik, rapor ve ders anlatımına taşır; model kararlarını değiştirmez. |

**Hocanın sorabileceği kısa savunma:** “A ve B aynı veriyi kullanıyor; neden liste farklı?” Çünkü A, hücre hatları arasındaki temel farkı ayrı bir terimle temsil ediyor. Bu, Dex etkisinin ve standart hatasının nasıl tahmin edildiğini değiştirebilir. Daha çok gen bulmak tek başına daha doğru olmak değildir.

[Tam kaynak listesi](kaynaklar.md) · [Konuşma notları](konusma-notlari.md)
