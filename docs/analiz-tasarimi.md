# Deney tasarımı ve kararlar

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

[Tam kaynak listesi](kaynaklar.md) · [Konuşma notları](konusma-notlari.md)
