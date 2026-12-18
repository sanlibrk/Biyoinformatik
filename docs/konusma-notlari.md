# Sunum konuşma notları

## 1. Deksametazon, transkriptom ve eşleşme

Bu çalışma yeni örnek toplamıyor; kamuya açık bir deneyin yeniden analizi. Soruyu “Dex farklı mı?” ile sınırlamıyoruz, örneklerin eşleşmesini modele yazınca ne olduğunu da ölçüyoruz.

## 2. Sekiz kütüphane, dört eşleşme

GEO ana serisi on altı kütüphaneden oluşuyor. Dört hatta ait Dex ve kontrol örneklerini aldık. Biyolojik tekrar sayısını sekiz değil dört düşünmek gerekiyor.

## 3. Ölçülen şey gen ifadesi

Bir genin daha çok RNA’sını görmek, proteinin de aynı oranda arttığını göstermez. Sonucu transkript düzeyindeki gözlem olarak anlatıyorum.

## 4. Her hücre hattı kendi kontrolü

GSM numaraları GEO örnek kimlikleridir; kutularda kısa son eklerini gösteriyorum. Ok, bir hattın kontrolünden Dex örneğine giden karşılaştırmayı gösteriyor.

## 5. Sayım matrisi nasıl hazırlandı?

SHA-256 dosyanın aynı kopyası olduğunu sınar, biyolojik kaliteyi ölçmez. Düşük sayımları çıkarmak kararsız sınamaları azaltır; iki modele de aynı genleri verdik.

## 6. PCA: örnekler arasındaki yapı

PCA bir hipotez testi değildir. Aynı hattı bağlayan çizgiler eşleşmeyi görmemi sağlar. Açıklanan varyans yalnız seçili genlerin dönüştürülmüş değerlerine aittir.

## 7. Negatif binom model neden uygun?

Poisson modelinde ortalama ile varyans birbirine bağlıdır; RNA-seq verisinde fazladan değişkenlik olabilir. Negatif binom bunu bir saçılım parametresiyle ifade eder. BH binlerce testin sonuçlarını beraber değerlendirir.

## 8. A ve B arasında tek planlı fark

A’nın koşul katsayısı hat etkisi sabitlenmişken Dex farkıdır. B karşı örnek olarak çalıştırıldı, eşleşmeli tasarımın yerine önerilmiyor.

## 9. Eşleşmeyi hesaba katınca liste değişti

Burada “daha iyi” demiyorum: gerçek pozitifleri bütünüyle bildiğimiz bir veri yok. Gösterebildiğim şey tasarım tercihinin raporlanan listeye etkisi.

## 10. Volkan grafiği nasıl okunur?

X ekseninde sıfır etki yok hipotezini temsil eder. Noktanın yukarıda olması etki büyüklüğü değil, düzeltilmiş p değerinin küçük olmasıdır.

## 11. Kat değişimleri benzer olabilir, liste yine değişir

Noktalar köşegene yakın olduğunda iki model benzer etki yönleri tahmin eder. Liste farkı yalnız log₂FC’den değil, belirsizlik ve düzeltilmiş p değerinden de kaynaklanır.

## 12. CRISPLD2: modelden örneğe geri dön

CRISPLD2, özgün makalede ele alındığı için baştan örnek gen olarak seçildi. Ayrı bir dış veri doğrulaması yapmadığımızı özellikle belirtiyorum.

## 13. Bir sonuç tablosunu nasıl savunuruz?

İki kat eşiğini ana hipotez testi olarak kullanmadık. Tabloda hem etki büyüklüğünü hem düzeltilmiş p değerini ayrı ayrı okuyabiliyorum.

## 14. Bu sonuç neyi kanıtlamaz?

Bir sonraki adım bağımsız bir veri setinde yön ve etki tutarlılığına bakmak olabilir. Bu sonuç, hasta veya tedavi kararı için kullanılmaz.

## 15. Veriden şekle tek komut

Kod önce veriyi kontrol eder, sonra ortak filtreyi uygular ve iki modeli çalıştırır. Özet JSON grafiklerde ve dokümanlarda kullanılan sayıların dayanağıdır.

## 16. Eşleşme istatistiksel bir ayrıntı değil

Sonuç, daha karmaşık modelin koşulsuz üstünlüğü değil. Bu veri eşleşmeli toplandığı için ana modelin eşleşmeyi yansıtması yöntemsel tercihtir.

