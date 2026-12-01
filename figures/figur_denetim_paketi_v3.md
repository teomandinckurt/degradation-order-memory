# Figür denetim paketi v3

**Tarih:** 1 Aralık 2026. **Kaynak:** denetçinin v2 incelemesi ve `audit_fig_neg_v1.py`.
**Kod:** `analysis/figures_v8.py`. **Rapor:** `figures/figure_checks.txt`.

## 1. Bulgu 1: denetim artık değerin yanında konumu ve görünümü de kontrol ediyor

v7'deki denetim yalnız değerleri kontrol ediyordu. Bir değerin figürde doğru yerde, doğru renkte ve doğru etiketin altında çizilip çizilmediği kontrol dışındaydı. Denetçinin yaptığı dört negatif testin dördü de yakalanmamıştı; tespit doğru. v8'de bu açık kapatıldı.

**Ne değişti:** Bir noktanın figürde nerede ve nasıl görünmesi gerektiği artık figür kodundan bağımsız olarak, **yalnız o noktanın anahtarından** hesaplanıyor (`expect_geom`, `expect_err`). Örnekler:
- `('F5', 'hb0.1')` anahtarlı nokta: x = 0.1 olmalı.
- `('S1', w, kural, dinamik)`: dinamiğin paneline düşmeli, x = w olmalı, rengi kuralın rengi olmalı.
- Fig4'te: satır = hücre sırası + dinamik kayması; satır etiketi o hücrenin adı olmalı.

Figür kodundaki bir liste yanlış sıralanırsa, çizim bu beklentiyle uyuşmaz ve denetim hata verir.

| Kontrol | Nasıl | Kaynak |
|---|---|---|
| Değer | Her kayıt, kendi anahtarının kaynaktaki değerine eşit mi (v7'den) | analiz çıktıları |
| Konum | Çizilen her işaretçinin (eksen, x, y) üçlüsü, anahtardan hesaplanan beklenen konumla birebir eşleşiyor mu; fazla ya da eksik işaretçi var mı | anahtar |
| Renk | İşaretçinin kenar rengi, anahtardaki dinamiğin ya da kuralın rengine eşit mi | anahtar + renk tablosu |
| Panel başlığı | Fig3 ve S1'de dinamik panelleri; S6'da kural panelleri; Fig4'te $p_{del}$ panelleri | sabit beklenti tablosu |
| Satır etiketi | Fig4b: dört satır konumunun her birindeki etiket metni, o satırın hücre adı mı | sabit beklenti tablosu |
| Hata çubuğu | Her noktanın çubuğunun yarım uzunluğu beklenen GA'ya eşit mi | Tablolar ± değeri basıyorsa onlardan (tolerans 5.1·10⁻⁵). Fig3 için denetim GA'yı ham `exp6_raw.jsonl`'dan kendi yazdığı ayrı bir fonksiyonla hesaplıyor (`_ci_indep`; figür kodunun `ci`/`net` yardımcılarını kullanmıyor). Analitik sıfırların çubuğu 0. |

**Kapsam:**

| Figür | Değer | Konum + renk | Hata çubuğu | Başlık / etiket |
|---|---|---|---|---|
| Fig3 | 60/60 | 48/48 | 48 | 3 başlık |
| Fig4 | 36/36 | 36/36 | 24 | 2 başlık + 4 satır etiketi |
| Fig5 | 6/6 | 6/6 | 6 | — |
| S1 | 72/72 | 36/36 | 36 | 3 başlık |
| S2 | 12/12 | 12/12 | 12 | — |
| S6 | 36/36 | 18/18 | 18 | 2 başlık |
| S7 | 6/6 | 6/6 | 6 | — |
| S hedef | 15/15 | 15/15 | 15 | — |

Fig4a'da hata çubuğu yok, bu yüzden 36 noktadan 24'ünün çubuğu var. Çıkış: 0 sorun, çıkış kodu 0.

**Negatif testler.** Her test tek bir satırı bozuyor; testin çöküp çökmediği ayrıca raporlanıyor.

*Denetçinin `audit_fig_neg_v1.py` testleri, değiştirilmeden v8'e uygulandı:*

| Bozma | v7 | v8 |
|---|---|---|
| Fig5: TF ekseni ters | yakalanmadı | **yakalandı** |
| Fig4: satır etiketleri bir kaydırıldı | yakalanmadı | **yakalandı** |
| S2: sign ↔ HB 0.2 renk takası | yakalanmadı | **yakalandı** |
| Fig3: hata çubukları 2 kat | yakalanmadı | **yakalandı** |

*Ek testler (`audit_fig_neg_v2.py`):* altısı da yakalandı, hiçbiri çökmedi.
- S1: panel başlıkları kaydırıldı
- Fig4: dinamik kaymaları takas
- S6: kural panelleri takas
- S7b: boyut sütunları takas
- S1: kural renkleri takas
- Fig3: ε ekseni 0.05 kaydı

## 2. Bulgu 2 ve 3: altyazı tanımları

**Bütün veri figürlerinde ortak olacak cümleler:**
- "Error bars: 95% confidence intervals across networks (n = 12; t distribution, df = 11)."
- "Net order trace: observed Δ (max − min over the six order means) minus the mean of a permutation null (order labels shuffled within each repetition; 500 permutations per network)."

**Figüre özel cümleler:**
- **Fig3:** "Dashed line in a–c: damaged-compartment rule with constant α; Δ = 0 exactly for every α by P4, verified numerically as a matrix identity across all six orders (< 10⁻¹²) at α ∈ {0, 0.25, 0.5, 0.75, 1}; recall was not simulated for this rule. Points at α = 0 (a–c) and ε = 0 (d–f) are likewise analytic zeros (matrix identity), not recall measurements."
- **Fig4a:** "Example cell: damaged-compartment rule, decreasing α_k, sign dynamics, p_del = 0.42; one row per network."
- **Fig4c (bulgu 2'ye göre düzeltildi):** "Values from an earlier run (exp5) with the same damage/compensation code and seeds; the permutation null was computed separately."
- **Fig5:** "Damaged-compartment rule, α = 1, p_del = 0.42; benefit = recall with compensation − recall without compensation, averaged over orders."
- **S6:** "Grey rings: ceiling (no-compensation recall ≥ 0.98), excluded from the pre-registered test."
- **S7a:** "Filled bars: region sizes 75/175/250; open bars: equal sizes. Chance level: probability that the most frequent of six equally likely orders occurs in ≥ 7 of 12 networks (multinomial, p = 1/6 each) ≈ 0.008."

## 3. Kalan sınırlar

- **Fig4a ve Fig4c'nin bağımsızlığı:** Kaynakları, figürün okuduğu dosyanın kendisi; bu iki panelde doğrulama bağımsız değil. Fig4c'nin sign kısmı denetçi tarafından bağımsız olarak doğrulandı; HB kısmı doğrulanmadı ve düşük öncelikli.
- **Hata çubuğu kapsamı:** Yalnız y yönündeki çubuklar kontrol ediliyor; Fig4'te x yönündekiler. Fig3a–c'deki e eksenindeki yatay çubuklar kontrol edilmiyor.
- **Beklenen geometrinin dayanakları:** Beklenen konumlar anahtardan ve iki sabit tablodan (dinamik kaymaları, Fig4 satır sırası) hesaplanıyor. Bu tablolar figür kodunda da ayrıca tanımlı. İkisi aynı şekilde yanlış yazılırsa (aynı hata iki yerde) denetim bunu yakalayamaz.
- **Kapsam dışında kalanlar:**
  - Çubuk grafikler (S7a): çubuk yükseklikleri yalnız en iyi sıra sayısı denetimiyle, ilk 2 sıra için kontrol ediliyor; konum ve renk kontrolü yok.
  - Isı haritası hücreleri (Fig6): yalnız ilk 2 sıra kontrol ediliyor.
  - Şema (Fig1): içerik kontrolü yok.
- **Ölçülmeyenler:** Estetik ve okunabilirlik. PDF'lerin %100 incelemesi hâlâ Teoman'ın işi.
