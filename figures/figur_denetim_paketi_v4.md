# Figür denetim paketi v4

**Tarih:** 1 Aralık 2026. **Kaynak:** Denetçinin v3 incelemesi ve `audit_fig_neg_v3.py`.

**Kod:** `analysis/figures_v9.py`. **Rapor:** `figures/figure_checks.txt`. Son koşu: 0 sorun, çıkış kodu 0.

## 1. Bulgu 1: görsel kodlamanın tamamı denetleniyor

v8 yalnız kenar rengini karşılaştırıyordu. Denetçinin önerisine uyuldu: anlam taşıyan bütün kodlamalar artık tek bir stil tablosundan ve noktanın anahtarından türetiliyor.

| Kodlama | Beklenen değerin kaynağı | Kapsam |
|---|---|---|
| İşaretçi şekli | Anahtardaki dinamik (`DMK`) ya da kural (`RULE_MK`) | Fig3, Fig4, Fig5, S1, S2, S6, S7b, S hedef: bütün işaretçiler |
| İşaretçi dolgusu | Anahtar. Fig3: $\bar\alpha$ = 0.85 boş, 0.70 dolu. Fig4a: dolu/boş kararı jsonl'daki `obs > q95`'ten. S7b: 75/175/250 dolu, eşit boyut boş. | Aynı |
| Çizgi tipi | Fig3d–f: 0.85 kesikli, 0.70 düz | Fig3 |
| Lejant | Her girdinin metni `LEGEND_STYLE` tablosunda bulunmalı. İşaretçi şekli, kenar ve dolgu rengi, çizgi rengi ya da yama dolgusu ve kenarı tabloyla aynı olmalı. Tabloda olmayan bir metin de hata. | Bütün lejantlar ve figür lejantları (24 girdi) |
| S7a çubukları | Denetimin kendi sayımı (jsonl'dan, figür kodunu kullanmadan). Her çubuğun konumu, yüksekliği, dolgusu ve kenarı. | 36 çubuğun hepsi (önce yalnız ilk 2 sıra) |
| Fig6 hücreleri | Denetimin kendi sayımı. Görüntü dizisi ve hücre içi yazıların hepsi. | 18 hücre (önce yalnız ilk 2 sıra) |
| S6 tavan halkaları | N4 tablosundaki telafisiz overlap ≥ 0.98. Halkalar tam bu noktalarda olmalı, başka yerde olmamalı. | 6 halka |

**Negatif testler (v9).** Her test kodun tek satırını bozuyor ve çökme ayrıca raporlanıyor.

| Test takımı | Ne sınıyor | Sonuç |
|---|---|---|
| `audit_fig_neg_v1.py` (denetçi) | konum, satır etiketi, renk, hata çubuğu | 4/4 yakalandı |
| `audit_fig_neg_v2.py` (biz) | panel başlığı, dinamik kayması, panel takası, sütun takası, kural rengi, ε kayması | 6/6 yakalandı |
| `audit_fig_neg_v3.py` (denetçi) | Fig4a dolgu, Fig3 aile dolgusu, S2 şekil, S1 lejant metni, S7a çubuk dolgusu, S7b işaretçi dolgusu | 6/6 yakalandı |
| `audit_fig_neg_v4.py` (biz) | S6 halka eşiği, Fig6 satır kayması, Fig4a lejant dolgusu | 3/3 yakalandı |

Toplam 19/19 yakalandı, hiçbir test çökmedi.

**Testlerden çıkan iki ders:**
1. **Denetçinin S7a testi ilk koşuda çalışmadı.** Bozulacak satır dosyada iki kez geçiyordu, çünkü denetim kodu figür kodundaki listeyi metin olarak aynen kopyalamıştı. Bu, paketteki "aynı tablo iki yerde" sınırının somut bir örneği. Denetimdeki tablo farklı biçimde yeniden yazıldı (`BAR_CONDS`), test tekrar koşuldu ve yakalandı.
2. **Halka eşiği testi ilk biçimiyle hiçbir şeyi değiştirmiyordu.** 0.98 yerine 0.90 eşiği kullanılmıştı, ama 0.90–0.98 aralığında hiç nokta yok. Yani bozulmuş kod da aynı figürü üretiyordu; bu bir denetim açığı değil, etkisiz bir testti. Eşik 0.50 yapılınca bir nokta eklendi ve hata yakalandı.

**Not:** v1 ve v2 testleri, `BAR_CONDS` düzenlemesinden önceki v9'da koşuldu. Bu düzenleme yalnız S7a çubuk denetimini değiştirdi; v1 ve v2 testleri o kısma dokunmuyor.

## 2. Bulgu 2: dosya adları

Testler repoda dört ayrı dosyada:
- `audit_fig_neg_v1.py` ve `audit_fig_neg_v3.py`: denetçinin
- `audit_fig_neg_v2.py` ve `audit_fig_neg_v4.py`: bizim

## 3. Kalan sınırlar (son durum)

- **Aynı yanlış iki yerde:** Beklenen geometri birkaç küçük sabit tabloya dayanıyor (dinamik kaymaları, Fig4 satır sırası, çubuk genişliği, stil tabloları). Bunlar figür kodunda ve denetimde ayrı ayrı yazılı. Aynı yanlış iki yerde birden yapılırsa denetim bunu yakalamaz.
- **Bağımsız olmayan kaynaklar:** Fig4a ve Fig4c'nin sayıları, figürün okuduğu dosyalardan geliyor. Fig4c'nin sign kısmını denetçi bağımsız olarak doğruladı; HB kısmı doğrulanmadı ve düşük öncelikli.
- **Denetlenmeyen öğeler:**
  - Fig3a–c'de e eksenindeki yatay hata çubukları
  - ε, TF, K/N, d* ve w değerlerini taşıyan x sabitleri
  - Fig1'in içeriği
- **Otomatik denetimin dışında kalan:** Estetik, okunabilirlik ve "figür, altyazıdaki iddiayı gösteriyor mu" sorusu. Bunlar için asıl güvence Teoman'ın PDF'leri %100 boyutta incelemesi ve figürlerin metinle birlikte okunması.

## 4. Hüküm önerisi

Denetçinin v3 hükmüne göre, bulgu 1 kapandıktan sonra otomatik denetimin işi bitiyor. Bulgu 1 kapandı. Figürler şu iki işten sonra kapatılacak:
- [ ] Teoman: PDF'leri %100 boyutta incelemek.
- [ ] Makale taslağı yazılınca: her figür ile altyazısını metinle birlikte okumak.
