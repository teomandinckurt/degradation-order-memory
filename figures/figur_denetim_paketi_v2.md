# Figür denetim paketi v2

**Tarih:** 1 Aralık 2026. **Kaynak:** Denetçinin v1 incelemesi (AUDIT fig v1, `audit_fig_pool.py`).

**Kod:** `analysis/figures_v7.py`. **Rapor:** `figures/figure_checks.txt`.
- Son koşuda 0 sorun, çıkış kodu 0.
- v1'in bütün içeriği (dergi kuralları, renk tablosu, figür kararları) geçerli; yalnız aşağıdaki değişiklikler var.

## 1. Bulgulara cevap

| # | Bulgu | Yapılan |
|---|---|---|
| 1 | Fig4'ün sayı denetimi işlevsiz; havuz testinde geçme oranı 0.53. Üyelik testi, dinamik takasını hiçbir figürde yakalamıyor. | **Anahtarlı denetime geçildi.** Detay ve negatif testler bölüm 2'de. |
| 2 | S7a lejantı yanlış okunuyor | Boyut koşulu artık dolgu ile ayrılıyor: dolu çubuk = 75/175/250, içi boş = eşit boyut; çubuk kenarı dinamik renginde. Bu, panel b'deki dolu/boş işaretçilerle tutarlı. Dinamik lejantı figürün üstünde ve iki panelde ortak. |
| 3 | Fig3'te hasarlı sabit α işaretçileri bir ölçüm gibi görünüyor | Hasarlı sabit α işaretçileri kaldırıldı; yalnız analitik kesikli çizgi kaldı (D1a). Seçici α = 0 ve ε = 0 noktaları duruyor, ama denetimde D1b ve D1c anahtarlarına bağlı. Altyazı metni bölüm 3'te. |
| 4 | Siyah iki anlam taşıyor (sign ve hasarlı kural) | Hasarlı kural artık koyu gri `#555555` (kontrast 7.5). Siyah bütün figürlerde yalnız sign. Fig5'in eğrisi de hasarlı kuralın faydası olduğu için koyu gri. |
| 5 | Fig4a'da hangi hücrenin gösterildiği yazmıyor | Altyazıya eklendi (bölüm 3). |
| 6 | Fig4c'deki α(d) notu yanlış satır hizasında | α(d) satırının hizasına (y = 1) taşındı. |
| 7 | Fig1c'deki not son kutuya değiyor | Not aşağı alındı. |
| 8 | Ölü kod | Silindi; eski sayı denetimi bloğu tamamen kaldırıldı. |
| — | S6 gerekçesi exp6 v3 ile uyumsuz | Doğru gerekçe şu: "dinamik içinde monoton, dinamik başına 3 nokta, keşifsel; metinde sayılarıyla anlatılacak." v1'deki "dinamikler arasında tutarsız" ifadesi geri çekildi. |

## 2. Anahtarlı sayı denetimi (bulgu 1)

**Kayıt.** Figür kodu her çizdiği değeri anahtarıyla birlikte kaydediyor (`V(anahtar, değer)`). Anahtar, ilgili figür için şu bilgilerden oluşuyor: hücre, dinamik, parametre (α, ε, w, K/N, d*, TF, seed).

**Kaynak.** `build_ref()` bağımsız kaynakları anahtarlı olarak ayrıştırıyor:
- `exp6_analiz_raw.txt` (`exp6_v1.analyze`): D1, N1–N6 ve keşifsel tablolar.
- `exp5_nulls_raw.txt`
- Fig4a için `exp6_raw.jsonl`, anahtar ağ seed'i.

**İki aşamalı karşılaştırma:**
- (a) Her kayıt **yalnız kendi anahtarının** kaynak değeriyle karşılaştırılıyor. Tolerans 5.1·10⁻⁵ (kaynaklar 4 ondalık). e için tolerans 0.0051, çünkü analiz e'yi 2 ondalıkla basıyor.
- (b) Figürde gerçekten çizilen işaretçi değerlerinin çoklu kümesi, kayıtların çoklu kümesine 10⁻¹² hassasiyetle eşit olmalı. Bu, "kaydedilen = çizilen" bağını kuruyor. Tavan halkaları `gid='ring'` ile hariç; bunların değerleri zaten kayıtlı.

**Yeni kapsam:**
- Fig3'ün yatay ekseni e: seçici kural için, N2 tablosundan.
- S1 hata çubukları: N3 tablosundaki GA'lar.
- S6'nın tavan kararı: telafisiz overlap, N4 tablosundan.
- Analitik sıfırlar: yalnız D1 tablosunda ✓ ile geçen işlerin anahtarlarıyla kabul ediliyor.

**Sonuç:** Bütün figürlerde kayıtların hepsi anahtarıyla eşleşti, çizilen işaretçiler kayıtlarla birebir.

| Figür | Kayıt eşleşen / toplam | Çizilen işaretçi |
|---|---|---|
| Fig3 | 60/60 | 48 |
| Fig4 | 36/36 | 36 |
| Fig5 | 6/6 | 6 |
| S1 | 72/72 | 36 |
| S2 | 12/12 | 12 |
| S6 | 36/36 | 18 |
| S7 | 6/6 | 6 |
| S hedef | 15/15 | 15 |

**Negatif testler (bozuk girdiyle denetimin hata verdiği gösterildi):**
- HB 0.1 değeri HB 0.2 anahtarıyla çizildi → yakalandı ("çizilen 0.2332, kaynak 0.1993").
- Seçici kuralın değeri hasarlı kuralın anahtarıyla çizildi → yakalandı.
- Kaydedilmemiş fazladan bir işaretçi → yakalandı ("çizilen 2, kayıt 1").
- Rastgele yanlış değer, [0, 0.2] aralığında, 1000 deneme → anahtarlı denetimden **geçme oranı 0.000**. v6'da Fig4 için bu oran 0.53'tü.

## 3. Altyazılara girecek cümleler

- **Fig3:** "Dashed line in a–c: damaged-compartment rule with constant α; Δ = 0 exactly (P4), verified as matrix identity across all six orders (< 10⁻¹²); recall was not simulated for these points. The points at α = 0 (a–c) and ε = 0 (d–f) are likewise analytic zeros (matrix identity), not recall measurements."
- **Fig4a:** "Example cell: damaged-compartment rule, decreasing α_k, sign dynamics, p_del = 0.42; one row per network."
- **Fig4c:** "Values from summary statistics of an earlier run with identical code and seeds (exp5)."
- **S6:** "Grey rings: ceiling (no-compensation recall ≥ 0.98), excluded from the pre-registered test."
- **S7a:** "Filled bars: region sizes 75/175/250; open bars: equal sizes."

## 4. Kalan sınırlar

- Fig4c ve Fig4a'nın kaynağı, figürün okuduğu dosyanın kendisi; bu iki panelde doğrulama bağımsız değil. Fig4c'nin sign kısmını denetçi exp5 koduyla sıfırdan koşup bağımsız olarak doğruladı; HB kısmı doğrulanmadı.
- ε, TF, K/N, d* ve w x değerleri koddaki sabitlerden geliyor, karşılaştırılmıyor. Denetçi bunu düşük öncelikli buldu.
- Hasarlı sabit α'nın e değerleri artık çizilmiyor.
- Çakışma denetimi hâlâ şunları "veri" saymıyor: çubuklar (S7a), şema yamaları (Fig1), ısı haritası hücreleri.
- Estetik ve okunabilirlik ölçülmüyor. PDF'ler %100 boyutta henüz kimse tarafından incelenmedi.

## 5. Denetçiden istenen

- [ ] `figures_v7.py`'yi koş: 0 sorun ve çıkış kodu 0 mı?
- [ ] `audit_fig_pool.py` artık `EXPECT`'i bulamaz. Anahtarlı denetimin gücünü istersen kendi yönteminle tekrar ölç; bizim ölçümümüz bölüm 2'deki negatif testler.
- [ ] S7a'nın yeni hali ve koyu gri hasarlı kural, okuyucu açısından anlaşılır mı?
- [ ] Bölüm 3'teki altyazı cümleleri doğru ve yeterli mi?
