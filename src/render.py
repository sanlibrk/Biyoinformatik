"""Create three Turkish PDF deliverables from verified analysis outputs."""
from pathlib import Path
from html import escape
import json, os
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.utils import ImageReader
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT=Path(__file__).resolve().parents[1]
OUT, DOC=ROOT/'outputs', ROOT/'docs'
DOC.mkdir(exist_ok=True)
font=Path(os.environ.get('BIO_FONT_DIR','/usr/share/fonts/truetype/dejavu'))
for a,b in [('R','DejaVuSans.ttf'),('B','DejaVuSans-Bold.ttf')]:
    pdfmetrics.registerFont(TTFont(a,str(font/b)))
m=json.loads((OUT/'summary.json').read_text()); A=m['models']['paired']; B=m['models']['unpaired']; F=m['reference_genes']; CR=F['CRISPLD2']
navy='#14293B'; ink='#193444'; muted='#4B6370'; teal='#087D70'; sea='#CDEDE6'; paper='#F5F8F6'; white='#FFFFFF'; plum='#834958'; amber='#F3D9A4'
def n(x): return f'{x:,}'.replace(',','.')
def y(x): return f'{x:.2f}'.replace('.',',')
def sci(x): return f'{x:.2e}'.replace('.',',')
def box(c,x,y,w,h,color,r=0):
    c.setFillColor(colors.HexColor(color))
    if r: c.roundRect(x,y,w,h,r,stroke=0,fill=1)
    else: c.rect(x,y,w,h,stroke=0,fill=1)
def tx(c,s,x,y,size=14,color=ink,font='R'):
    c.setFillColor(colors.HexColor(color)); c.setFont(font,size); c.drawString(x,y,str(s))
def para(c,s,x,t,w,size=13,line=19,color=ink,font='R'):
    p=Paragraph(escape(s),ParagraphStyle('p',fontName=font,fontSize=size,leading=line,textColor=colors.HexColor(color),splitLongWords=False,spaceAfter=0))
    _,h=p.wrap(w,1500); p.drawOn(c,x,t-h); return t-h
def img(c,file,x,y,w,h):
    image=ImageReader(str(OUT/file)); iw,ih=image.getSize(); scale=min(w/iw,h/ih)
    c.drawImage(image,x+(w-iw*scale)/2,y+(h-ih*scale)/2,iw*scale,ih*scale,mask='auto')
def frame(c,ww,hh,name,index,tag,dark=False):
    box(c,0,0,ww,hh,navy if dark else paper)
    box(c,0,hh-9,ww,9,teal)
    tx(c,'BİYOİNFORMATİK  /  GSE52778',39,hh-39,10,sea if dark else teal,'B')
    tx(c,name,39,28,9,sea if dark else muted)
    tx(c,f'{index:02d}  /  {tag}',ww-133,28,9,sea if dark else muted,'B')
def chip(c,x,y,w,label,value,sub):
    box(c,x,y,w,115,white,12)
    tx(c,label,x+16,y+89,11,teal,'B')
    tx(c,value,x+16,y+49,31,navy,'B')
    para(c,sub,x+16,y+33,w-32,10,12,muted)

slides=[
 ('01 · Araştırma sorusu','Deksametazon, transkriptom ve eşleşme',
  'Aynı hücre hattındaki Dex–kontrol farkına bakmak, sonuç listesini değiştiriyor mu?',
  [('VERİ','GSE52778'),('BİYOLOJİK BİRİM','4 hat'),('MODEL','A / B')],None),
 ('02 · Özet','Sekiz kütüphane, dört eşleşme',
  'İnsan hava yolu düz kas hücrelerinden alınan kamuya açık RNA-seq sayımları. İşlem gören ve görmeyen örnekler aynı hatlar içinde karşılaştırıldı.',
  [('KAYNAK SERİ','16 örnek'),('BU ANALİZ','8 örnek'),('HAT BAŞINA','2 koşul')],None),
 ('03 · Biyoloji','Ölçülen şey gen ifadesi',
  'RNA-seq sayımları, her örnekte bir gene atanan okumaları özetler. Bu analiz protein miktarını, bağlanmayı veya hastadaki ilaç etkisini doğrudan ölçmez.',
  [('GİRDİ','Okuma sayımları'),('SORU','Koşullar arası fark'),('SINIR','Hücre kültürü')],None),
 ('04 · Tasarım','Her hücre hattı kendi kontrolü',
  'GEO’daki dört deney kolundan yalnız kontrol ve Dex seçildi. Albuterol ve birleşik tedavi bu soruya dahil edilmedi.',
  [('N61311','5862 → 5863'),('N052611','5866 → 5867'),('N080611','5870 → 5871'),('N061011','5874 → 5875')],None),
 ('05 · Veri kalitesi','Sayım matrisi nasıl hazırlandı?',
  f'{n(m["genes_input"])} kayıttan, en az dört kütüphanede ≥10 okumaya ulaşan {n(m["genes_filtered"])} gen her iki modele ortak giriş oldu.',
  [('DOĞRULA','SHA-256 ve örnek kimliği'),('FİLTRELE','≥10 / ≥4 örnek'),('KORU','Negatif olmayan tam sayı')],None),
 ('06 · Keşif','PCA: örnekler arasındaki yapı',
  f'PC1 varyansın %{y(m["pc_percent"][0])}, PC2 %{y(m["pc_percent"][1])}’ini açıklıyor. Çizgiler aynı hücre hattının iki örneğini bağlıyor.',
  None,'01_pca.png'),
 ('07 · Yöntem','Negatif binom model neden uygun?',
  'RNA-seq sayımlarında varyans ortalamayı aşabilir. Model kütüphane ölçeğini hesaba katar, genler arası bilgiyi kullanarak saçılımı dengeler ve koşul farkını tahmin eder.',
  [('ÖLÇEK','Medyan oran'),('SAYIM','Negatif binom'),('ÇOKLU TEST','BH / FDR')],None),
 ('08 · Karşılaştırma','A ve B arasında tek planlı fark',
  'A, hatlar arasındaki başlangıç farklarını ayrı katsayılarla tutar. B, eşleşmeyi yok sayan karşılaştırmadır. Veri, filtre ve Dex/kontrol yönü aynıdır.',
  [('A · ANA MODEL','~ donor + condition'),('B · KARŞILAŞTIRMA','~ condition')],None),
 ('09 · Ana bulgu','Eşleşmeyi hesaba katınca liste değişti',
  f'BH düzeltilmiş p < 0,05: Model A’da {n(A["fdr"])}, B’de {n(B["fdr"])} gen. Daha fazla bulgu tek başına daha yüksek doğruluk anlamına gelmez.',
  [('MODEL A',n(A['fdr'])),('MODEL B',n(B['fdr'])),('ORTAK',n(m['overlap']))],None),
 ('10 · Etki ve kanıt','Volkan grafiği nasıl okunur?',
  f'Yatay yön değişimin işaretini, dikey eksen düzeltilmiş p değerini gösterir. A’da {n(A["up"])} artış, {n(A["down"])} azalış bulundu.',
  None,'02_volcano.png'),
 ('11 · Uyum','Kat değişimleri benzer olabilir, liste yine değişir',
  f'Ortak q değeri olan {n(m["n_common_q"])} gende Spearman ρ={y(m["lfc_spearman"])}. Anlamlı listelerin Jaccard benzerliği {y(m["jaccard"])}.',
  None,'03_model_compare.png'),
 ('12 · Örnek gen','CRISPLD2: modelden örneğe geri dön',
  f'Model A log₂FC {y(CR["lfc_a"])}; q={sci(CR["q_a"])}. Normalize sayım dört hattın {CR["positive_pairs"]}’ünde Dex ile daha yüksek.',
  None,'04_crispld2.png'),
 ('13 · Denetim','Bir sonuç tablosunu nasıl savunuruz?',
  f'A’da q bulunan {n(A["q_available"])} genin {n(A["fdr"])}’i eşiği geçti. Ayrıca {n(A["fdr_and_abs_lfc_ge_1"])} gen hem q<0,05 hem |log₂FC|≥1 koşulunu sağladı; ikincisi betimleyici bir süzgeçtir.',
  [('SAY','Pay ve payda'),('AYIR','Etki ≠ anlamlılık'),('KONTROL ET','Cook ve eksik q')],None),
 ('14 · Sınırlılıklar','Bu sonuç neyi kanıtlamaz?',
  'Dört hat, bağımsız ikinci bir deney değildir. NCBI sayım işleme hattı özgün makaleden farklıdır. İstatistiksel ilişki klinik yarar, protein değişimi veya nedensellik değildir.',
  [('ÖRNEKLEM','4 hat'),('YENİDEN ANALİZ','Aynı deney'),('TAKİP','Bağımsız doğrulama')],None),
 ('15 · Tekrar üretim','Veriden şekle tek komut',
  'Örnek tablosu, doğrulanan kaynak adresi, model ayarları, tam gen sonuçları ve şekiller GitHub’da. Kod ve tablolar aynı deneyin çıktısıdır.',
  [('GİRDİ','input/samples.csv'),('ÇALIŞTIR','python src/analyze.py'),('DENETLE','outputs/summary.json')],None),
 ('16 · Kapanış','Eşleşme istatistiksel bir ayrıntı değil',
  'Bu deneyde aynı sayımlardan farklı keşif listeleri çıktı. Sonucu savunmanın en iyi yolu modeli, örnekleri ve istatistiksel sınırları birlikte göstermektir.',
  [('DENEY','Himes vd. · 2014'),('MODEL','Love vd. · 2014'),('UYGULAMA','Muzellec vd. · 2023')],None),
]
notes=[
 'Bu çalışma yeni örnek toplamıyor; kamuya açık bir deneyin yeniden analizi. Soruyu “Dex farklı mı?” ile sınırlamıyoruz, örneklerin eşleşmesini modele yazınca ne olduğunu da ölçüyoruz.',
 'GEO ana serisi on altı kütüphaneden oluşuyor. Dört hatta ait Dex ve kontrol örneklerini aldık. Biyolojik tekrar sayısını sekiz değil dört düşünmek gerekiyor.',
 'Bir genin daha çok RNA’sını görmek, proteinin de aynı oranda arttığını göstermez. Sonucu transkript düzeyindeki gözlem olarak anlatıyorum.',
 'GSM numaraları GEO örnek kimlikleridir; kutularda kısa son eklerini gösteriyorum. Ok, bir hattın kontrolünden Dex örneğine giden karşılaştırmayı gösteriyor.',
 'SHA-256 dosyanın aynı kopyası olduğunu sınar, biyolojik kaliteyi ölçmez. Düşük sayımları çıkarmak kararsız sınamaları azaltır; iki modele de aynı genleri verdik.',
 'PCA bir hipotez testi değildir. Aynı hattı bağlayan çizgiler eşleşmeyi görmemi sağlar. Açıklanan varyans yalnız seçili genlerin dönüştürülmüş değerlerine aittir.',
 'Poisson modelinde ortalama ile varyans birbirine bağlıdır; RNA-seq verisinde fazladan değişkenlik olabilir. Negatif binom bunu bir saçılım parametresiyle ifade eder. BH binlerce testin sonuçlarını beraber değerlendirir.',
 'A’nın koşul katsayısı hat etkisi sabitlenmişken Dex farkıdır. B karşı örnek olarak çalıştırıldı, eşleşmeli tasarımın yerine önerilmiyor.',
 'Burada “daha iyi” demiyorum: gerçek pozitifleri bütünüyle bildiğimiz bir veri yok. Gösterebildiğim şey tasarım tercihinin raporlanan listeye etkisi.',
 'X ekseninde sıfır etki yok hipotezini temsil eder. Noktanın yukarıda olması etki büyüklüğü değil, düzeltilmiş p değerinin küçük olmasıdır.',
 'Noktalar köşegene yakın olduğunda iki model benzer etki yönleri tahmin eder. Liste farkı yalnız log₂FC’den değil, belirsizlik ve düzeltilmiş p değerinden de kaynaklanır.',
 'CRISPLD2, özgün makalede ele alındığı için baştan örnek gen olarak seçildi. Ayrı bir dış veri doğrulaması yapmadığımızı özellikle belirtiyorum.',
 'İki kat eşiğini ana hipotez testi olarak kullanmadık. Tabloda hem etki büyüklüğünü hem düzeltilmiş p değerini ayrı ayrı okuyabiliyorum.',
 'Bir sonraki adım bağımsız bir veri setinde yön ve etki tutarlılığına bakmak olabilir. Bu sonuç, hasta veya tedavi kararı için kullanılmaz.',
 'Kod önce veriyi kontrol eder, sonra ortak filtreyi uygular ve iki modeli çalıştırır. Özet JSON grafiklerde ve dokümanlarda kullanılan sayıların dayanağıdır.',
 'Sonuç, daha karmaşık modelin koşulsuz üstünlüğü değil. Bu veri eşleşmeli toplandığı için ana modelin eşleşmeyi yansıtması yöntemsel tercihtir.'
]

def slide_deck():
    c=canvas.Canvas(str(DOC/'sunum.pdf'),pagesize=(960,540), pageCompression=1)
    c.setTitle('RNA-seq: Eşleşme sonucu değiştirir mi?')
    for i,(topic,title,body,cards,figure) in enumerate(slides,1):
        dark=i in (1,9,16)
        frame(c,960,540,'Öznur Hoca · Biyoinformatik dersi',i,'16',dark)
        tx(c,topic.upper(),46,466,13,sea if dark else teal,'B')
        if figure:
            p=para(c,title,45,438,352,32,38,navy,'B')
            para(c,body,45,p-29,345,15,23,muted)
            box(c,414,79,505,364,white,13); img(c,figure,426,90,480,334)
            tx(c,'Kaynak: bu analizin çıktısı',435,92,9,muted)
        else:
            p=para(c,title,45,432,860,38,46,white if dark else navy,'B')
            para(c,body,47,p-22,792,16,24,sea if dark else muted)
            w=(864-14*(len(cards)-1))/len(cards)
            for j,(key,value) in enumerate(cards):
                x=47+j*(w+14); box(c,x,93,w,114,white,12)
                tx(c,key,x+16,173,11,teal,'B')
                para(c,value,x+16,151,w-32,23,28,navy,'B')
            if i==1: tx(c,'Burak Şanlı   /   Aralık 2026',48,74,10,sea)
        c.showPage()
    c.save()
    (DOC/'konusma-notlari.md').write_text('# Sunum konuşma notları\n\n'+''.join(f'## {i}. {s[1]}\n\n{note}\n\n' for i,(s,note) in enumerate(zip(slides,notes),1)),encoding='utf-8')

sources=[
 ('Himes vd. (2014), PLOS ONE 9:e99625','https://doi.org/10.1371/journal.pone.0099625'),
 ('NCBI GEO · örnek kimlikleri ve tasarım','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778'),
 ('NCBI · önceden hesaplanan RNA-seq sayımları','https://www.ncbi.nlm.nih.gov/geo/info/faq.html'),
 ('Love, Huber ve Anders (2014) · DESeq2','https://doi.org/10.1186/s13059-014-0550-8'),
 ('Muzellec vd. (2023) · PyDESeq2','https://doi.org/10.1093/bioinformatics/btad547'),
 ('Benjamini ve Hochberg (1995) · FDR','https://doi.org/10.1111/j.2517-6161.1995.tb02031.x'),
]
def print_doc(filename, tag, pages):
    c=canvas.Canvas(str(DOC/filename),pagesize=(595.28,841.89),pageCompression=1)
    c.setTitle(tag+' | Biyoinformatik')
    for i,(section,title,lead,blocks,graph) in enumerate(pages,1):
        frame(c,595.28,841.89,'Burak Şanlı  ·  Öznur Hoca  ·  Aralık 2026',i,f'{len(pages):02d}')
        tx(c,f'{tag.upper()}  /  {section.upper()}',42,761,11,teal,'B')
        t=para(c,title,42,743,508,31,36,navy,'B')-17
        t=para(c,lead,42,t,505,13,19,muted)-25
        for label,body in blocks:
            box(c,42,t-10,4,11,teal,2)
            t=para(c,label,55,t+1,488,12,16,navy,'B')-5
            t=para(c,body,55,t,488,10.6,16,ink)-17
        if graph:
            h=min(270,t-66)
            if h<140: raise ValueError(f'Grafik alanı yetersiz: {title}')
            box(c,42,t-h,511,h,white,8); img(c,graph,51,t-h+5,493,h-10)
            t-=h+15
        if t<49: raise ValueError(f'Sayfa taşması: {title}: {t}')
        c.showPage()
    c.save()

report=[
 ('Öz','RNA-seq verisinde eşleşmenin etkisi','İnsan hava yolu düz kas hücrelerinde deksametazon yanıtı: GSE52778 yeniden analizi.',
  [('Araştırma sorusu','Aynı hücre hattının kontrol ve Dex örnekleri bir çift olarak ele alındığında diferansiyel ifade sonuçları değişiyor mu?'),
   ('Yöntem',f'Dört hattan sekiz RNA-seq kütüphanesi seçildi. Ortak düşük sayım filtresinden {n(m["genes_filtered"])} gen geçti. Aynı veride negatif binom temelli eşleşmeli ve eşleşmesiz iki PyDESeq2 modeli uygulandı.'),
   ('Bulgular',f'BH q<0,05 ile eşleşmeli modelde {n(A["fdr"])}, eşleşmesiz modelde {n(B["fdr"])} gen bulundu; {n(m["overlap"])} gen ortaktı. CRISPLD2 için eşleşmeli log₂FC {y(CR["lfc_a"])}, q={sci(CR["q_a"])}.'),
   ('Yorum','Model seçimi keşif listesini değiştirdi. Eşleşme bilinen deney tasarımını yansıtır; keşif sayısı tek başına doğruluk veya klinik anlam taşımaz.'),
   ('Anahtar sözcükler','RNA-seq, eşleşmeli tasarım, negatif binom, PyDESeq2, Benjamini–Hochberg, GSE52778.')],None),
 ('Veri','Dört hat, iki koşul','Deney birimi hücre hattıdır; sekiz kütüphane sekiz bağımsız donör değildir.',
  [('Kaynak ve kapsam','NCBI GEO GSE52778 insan hava yolu düz kas hücrelerini dört işlem kolunda içerir. Burada N61311, N052611, N080611 ve N061011 hatlarının kontrol ve Dex koşulları seçildi; albuterol kolları dışarıda bırakıldı.'),
   ('Kaynak matrisi','NCBI’nin GRCh38.p13 tabanlı gen sayımları kullanıldı. NCBI ürünü özgün makalenin hg19/Cuffdiff hattıyla aynı değildir. Arşivdeki FPKM tablosu kullanılmadı; FASTQ hizalaması yeniden yapılmadı.'),
   ('Kalite kontrolü',f'Girdi {n(m["genes_input"])} gen kaydı ve 16 örnek içeriyordu. Sekiz seçili kütüphanede gene atanmış sayımların toplamı {n(m["min_reads"])}–{n(m["max_reads"])} aralığındaydı. Bu toplam ham sekans okuma sayısı değildir.'),
   ('Ön filtre','En az dört örnekte en az 10 sayım görülen genler iki modele ortak girdi oldu. Bu eşik her koşuldaki genleri ayrı ayrı seçmez. Dosya SHA-256, benzersiz kimlikler, tam sayı sayım ve 4×2 düzeni kodda doğrulanır.')],None),
 ('Yöntem','İki model, aynı veri','Ana analiz eşleşmelidir; eşleşmesiz model tasarım duyarlılığı için karşılaştırmadır.',
  [('Olasılık modeli','Kij ~ NB(μij, αi), Var(Kij)=μij+αi·μij². Beklenen sayım, kütüphane ölçeği ve genin koşula bağlı ifadesinin çarpımıdır. Medyan oran yöntemi ölçeği düzeltir; saçılım genler arası eğilimden bilgi alır.'),
   ('Model A · ~ donor + condition',f'Hat etkisi sabitken Dex/kontrol karşıtlığı Wald testiyle sınandı. Tasarım sırası {A["rank"]}; sekiz gözlemde artık serbestlik derecesi {A["residual_df"]}. Hat ve işlem arasında etkileşim tahmin edilmedi.'),
   ('Model B · ~ condition',f'Aynı genler ve karşıtlık, donör değişkeni olmadan işlendi. Sıra {B["rank"]}, artık serbestlik derecesi {B["residual_df"]}. Eşleşmeyi bilerek yok sayan duyarlılık modelidir.'),
   ('Çoklu sınama','BH q<0,05 ana eşiktir. Cook süzgeci açık, outlier yeniden uyumu kapalı; iki modelin giriş filtresinden sonra bağımsız filtreleme kapalıdır. Eksik q değerleri “anlamsız” olarak yorumlanmadı. log₂FC daraltma yapılmadı.'),
   ('PCA','A’nın normalize sayımlarına log₂(x+1) uygulanıp varyansı en yüksek 500 gen örnekler üzerinde PCA’ya girdi. PCA keşifseldir; Wald testleri dönüştürülmüş veriye değil ham sayımlara dayanır.')],None),
 ('Bulgular','Keşif listeleri ne kadar farklı?',f'Model A: {n(A["fdr"])}/{n(A["q_available"])}. Model B: {n(B["fdr"])}/{n(B["q_available"])}. Payda, q hesaplanabilen genlerdir.',
  [('İşaret ve örtüşme',f'A’da {n(A["up"])} artış ve {n(A["down"])} azalış; B’de {n(B["up"])} artış ve {n(B["down"])} azalış. İki listede {n(m["overlap"])} ortak gen, yalnız A’da {n(m["paired_only"])} ve yalnız B’de {n(m["unpaired_only"])} gen var. Jaccard={y(m["jaccard"])}.'),
   ('Etki büyüklüğü',f'A’da q<0,05 ve |log₂FC|≥1 koşulunu birlikte sağlayan {n(A["fdr_and_abs_lfc_ge_1"])} gen var. Bu, iki kat eşiğini aşan etkilere yönelik ayrı bir hipotez testi değildir. Ortak q bulunan genlerde log₂FC Spearman ρ={y(m["lfc_spearman"])}.')],'02_volcano.png'),
 ('Biyolojik okuma','CRISPLD2 örneği','Özgün makalenin işaret ettiği bir gen üzerinden, özet istatistiği örnek düzeyine geri bağlıyoruz.',
  [('Koşul farkı',f'CRISPLD2 için A’da log₂FC={y(CR["lfc_a"])}; q={sci(CR["q_a"])}. B’de log₂FC={y(CR["lfc_b"])}; q={sci(CR["q_b"])}. Normalize sayım dört hattın {CR["positive_pairs"]}’ünde Dex koşulunda arttı.'),
   ('Sınır','İşaretin özgün çalışma ile uyumu, aynı deneyin yeniden analizidir; bağımsız biyolojik doğrulama değildir. Normalize sayımlar grafikte karşılaştırma içindir, protein ölçümü değildir.')],'04_crispld2.png'),
 ('Tartışma','Sonuç, sınırlar ve kaynaklar','Eşleşme, veri toplama biçimini istatistiksel modele taşıdı. Etki, belirsizlik ve keşif listesi birlikte değerlendirildi.',
  [('Sınırlılıklar','Dört hat nedeniyle hata kestirimleri ve aykırı gözlemler önemlidir. PyDESeq2, düşük artık serbestlik derecesi için saçılım öncülünün kestirimine uyarı verir. Sonuçlar örneklenen hücre hatlarıyla sınırlı; daha geniş genellenebilirlik, başka bir deney ve bağımsız örnekler gerektirir. İkinci model performans yarışması değildir.'),
   ('Tekrar üretim','input/samples.csv örnek şemasını, src/analyze.py analizi ve outputs/summary.json ölçümleri taşır. Tam sonuçlar CSV.gz olarak saklanır. Girdi indirme adresi ve SHA-256 değeri kodda kayıtlıdır.'),
   *sources],None),
]
guide=[
 ('Başlangıç','Bir RNA-seq tablosuna bakış','Biyoloji sorusu: Hücreler Dex sonrasında hangi genlerin RNA düzeyini değiştiriyor? Mühendislik sorusu: Bu çıkarımı hangi adımlarla tekrar üretebiliriz?',
  [('Tabloyu gözünde canlandır','Kaynakta satırlar GeneID, sütunlar GSM örnekleridir. PyDESeq2 girişinde bu yön tersine çevrilir: satır örnek, sütun gendir. Örnek tablosu bu satırlara hat ve koşul bilgisi ekler.'),
   ('Kontrol et','N61311 kontrolü GSM1275862, Dex karşılığı GSM1275863. İki örneğin donör etiketi aynı. Bu ilişkiyi kaybedersen model B’deki gibi eşleşmesiz bir soru sormuş olursun.'),
   ('İlk alıştırma','input/samples.csv dosyasında kaç satır var? Donör ve koşul birleşimine göre saydığında kaç eksiksiz çift çıkıyor? Beklenen: sekiz örnek, dört çift.'),
   ('Sık hata','FPKM veya TPM’yi tam sayı gibi yuvarlayıp bu analize verme. Kullanılan model gen okuma sayımlarını bekler; normalize değerler görselleştirme için ayrı üretilir.')],None),
 ('Algoritma','Sayım, ölçek ve saçılım','Ham sayılar doğrudan kıyaslanmaz; kütüphanelere göre okuma miktarı değişebilir.',
  [('Medyan oranı','Gen başına örnekler arası geometrik referans oluşturulur. Örnek/gen oranlarının medyanı ölçek faktörünü verir. Yarısı az, yarısı çok okunan tek bir kütüphane hesaplamayı bütünüyle sürüklemesin diye medyan kullanılır.'),
   ('Negatif binom','Poisson’da varyans ortalamaya eşittir. Negatif binom sayımların fazladan değişkenliğine izin verir. Bu nedenle bir log₂FC ile onun standart hatası farklı bilgi taşır.'),
   ('Wald ve BH','Wald testi, katsayının sıfırla uyumluluğunu standart hatasına göre tartar. BH düzeltilmiş p, çok sayıda geni birlikte taradığımız için kullanılır. q değeri, tek bir genin yanlış olma olasılığı değildir.'),
   ('Alternatif','R/Bioconductor DESeq2 ve edgeR aynı soruya farklı uygulamalarla yaklaşabilir. PyDESeq2 burada kullanılan uygulamadır; R ile bit düzeyinde aynı sonuç beklenmez. PCA keşif için; diferansiyel ifade yerine geçmez.')],None),
 ('Görsel okuma','Grafiğe bak, sonra soruyu sor','PCA grafiği örnek yapısını incelemek için ilk duraktır. Donör çizgisi takip edildiğinde eşleşme gözle görünür.',
  [('İki ekseni oku','Her nokta bir RNA-seq kütüphanesi. PC1 ve PC2 dönüştürülmüş 500 genin en çok varyans taşıyan iki bileşenidir. İşaretlerin yönü yazılım tercihine göre dönebilir; şeklin anlamı uzaklık ve yapıdır.'),
   ('Sınıfta sorulabilir','PCA’da ayrılma varsa diferansiyel ifade kesin midir? Hayır. PCA varsayım ve desenleri görmeye yarar; istatistiksel kanıt ayrı modelden gelir.')],'01_pca.png'),
 ('Uygulama','A ve B’yi kendin çalıştır','Çalışma klasöründe bağımlılıkları kur, komutu çalıştır ve aynı kaynak dosyasına ulaştığını doğrula.',
  [('Kurulum','Python 3.12 ortamı önerilir. python -m venv .venv ile ortam aç, etkinleştir, python -m pip install -r requirements.txt ile paketleri yükle.'),
   ('Çalıştır','python src/analyze.py komutu gerekli NCBI dosyasını indirir ve SHA-256 değerini doğrular. outputs/summary.json biçimindeki sayılar raporla aynı olmalı.'),
   ('Kontrol noktaları',f'{n(m["genes_filtered"])} ortak filtre girdisi, A’da {n(A["fdr"])} ve B’de {n(B["fdr"])} keşif. Örnek sayımı, PCA koordinatları, iki tam sonuç tablosu ve ilk 30 gen ayrı dosyalardır.'),
   ('Alıştırma','top30_paired.csv tablosunda baseMean, log2FoldChange, lfcSE, pvalue ve padj sütunlarını bul. Yüksek log₂FC her zaman en küçük q demek mi? Etki kadar standart hata ve çoklu sınama da sonucu değiştirir.')],None),
 ('Savunma','Hocanın sorabileceği dört soru','Cevapları sayı ezberlemek yerine deney tasarımı ve sınırlılıklara bağla.',
  [('A neden daha çok bulgu verebilir?','Hatların başlangıç farklarını ayrı tutunca koşul etkisinin belirsizliği değişebilir. Bu örnekte daha çok q eşiği geçildi; doğruluğu doğrudan ölçmedik.'),
   ('Dört hat neden sekiz tekrar değil?', 'Aynı hattın iki koşuldaki ölçümleri eşleşik. Kütüphane sayısı sekiz, biyolojik hat sayısı dört.'),
   ('CRISPLD2’nin rolü kanıtlandı mı?', 'Bu veri setinde RNA düzeyindeki değişim gözlendi. Protein, mekanizma ve klinik etki bu kodla ölçülmedi.'),
   ('Bağımsız doğrulama ne olur?', 'Farklı hatlar veya ayrı bir kohortta önceden seçilmiş etkinin yönünü ve büyüklüğünü sınamak. Aynı makalenin örneklerini yeniden analiz etmek dış doğrulama değildir.')],None),
]
slide_deck()
print_doc('akademik-rapor.pdf','Akademik rapor',report)
print_doc('ogrenme-rehberi.pdf','Öğrenme rehberi',guide)
