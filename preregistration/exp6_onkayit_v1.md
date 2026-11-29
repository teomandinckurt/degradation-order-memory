# exp6 ön kaydı (v1)

Bu dosya, exp6 koşularından **önce** yazılıp commit'lendi. Koşu kodu (`exp6_v1.py`) bu commit'ten sonra yazılacak.

**Kaynak:** `figur_plani_ve_onkayit_taslak_v2.md`. Denetçinin taslağa yaptığı iki incelemedeki bütün düzeltmeler işlendi: v1 incelemesinin bulguları ve v2 incelemesinin 1–8 numaralı bulguları.

## 0. Sabitler

**Dondurulmuş model:** `preregistration/model_dondurma_ve_onkayit_v2.md`.
- Homojen cs, N = 500, bölgeler (75, 175, 250).
- Kolon bazlı hasar: zayıflatma 0.5 + silinme, $p_{del}$ = 0.42.
- 12 ağ (seed 42, 1–11) × 10 tekrar.
- Maske tohumu 5000 + rep + 100·seed.

**Dinamikler:**
- sign: eşitlikte +1;
- senkron heat-bath: $T = \text{TF}\times\text{medyan}\,|W_0\,\xi_{cue,0}|$, TF ∈ {0.1, 0.2}, RNG tohumu 7 + rep.
- TF = 0 tanım gereği sign dinamiğidir.

**Net iz:** Ağ başına "gözlenen Δ − permütasyon null ortalaması". Null için her tekrarda 6 sıranın etiketleri karıştırılır; ağ başına 500 permütasyon. Ağlar üzerinden ortalama ± %95 GA verilir.

**Etkin telafi oranı:**
$$e=\frac{L_\text{son}-L_{nc}}{L_0-L_{nc}},\qquad L=\lVert W\rVert_1.$$
e, altı sıranın ve tekrarların ortalamasıdır. Figürde e'nin GA'sı yatay hata çubuğu olarak çizilir.

## 1. Taramalar

| Kod | İçerik |
|---|---|
| F3a | Hasarlı sabit α ∈ {0, 0.25, 0.5, 0.75, 1}; seçici α ∈ {0, 0.25, 0.5, 0.75, 1}; kümülatif hedef d* ∈ {0, 0.1, 0.2, 0.3, 0.4} |
| F3b | $\alpha_k=(\bar\alpha+\varepsilon,\ \bar\alpha,\ \bar\alpha-\varepsilon)$. Aile A: $\bar\alpha$ = 0.85, ε ∈ {0, 0.05, 0.10, 0.15}. Aile B: $\bar\alpha$ = 0.70, ε ∈ {0, 0.05, …, 0.30} (7 nokta) |
| S1 | Zayıflatma çarpanı ∈ {0.3, 0.5, 0.7, 1.0}. Hücreler: hasarlı sabit α = 1, hasarlı azalan (1, 0.85, 0.7), seçici α = 1, kümülatif hedef d* = 0.2 |
| S1-0 | Zayıflatma çarpanı = 0 (tam blokaj). Bu durumda $R_r$ sütunları sıfırlanıyor; $s_i = 0$, yani $f = 1$. Hasarlı kural telafi yapamaz, $p_{del}$ etkisizdir. **Yalnız betimsel raporlanır; D1 ve N3'ün dışında tutulur.** |
| S2 | α(d): d* ∈ {0.2, 0.25, 0.3, 0.35}, κ = 8 (keşifsel) |
| S5 | Gecikmeli telafi: evre k'nin telafisi, evre k+1'in hasarından sonra uygulanır; son evrenin telafisi en sonda. Telafide kullanılan d ve s, evre k'nin kendi $(W_p, W_d)$ çiftinden **saklanır**. Hücreler: hasarlı sabit α = 1, hasarlı azalan, seçici α = 1 |
| S6 | K/N ∈ {0.05, 0.08, 0.12} (K = 25, 40, 60). Hücreler: S1'dekiyle aynı |
| S7 | Eşit bölge boyutu (167, 167, 166), homojen cs, seçici α = 1 |
| F5 | TF ∈ {0 (= sign), 0.05, 0.1, 0.15, 0.2, 0.3}. Fayda = overlap(hasarlı α = 1) − overlap(telafisiz), sıra ortalaması |

## 2. Analitik kontroller (D1; kesin; tahmin sayısına girmez)

Aşağıdakilerin hepsinde, her ağda Δ < 1e-12 olmalı:

- (a) Hasarlı kural + sabit α: her α'da, her zayıflatma çarpanında {0.3, 0.5, 0.7, 1.0}, her K/N'de, her dinamikte.
- (b) Seçici kural, α = 0 (P1).
- (c) F3b'de ε = 0, iki ailede de (P4).
- (d) S5, hasarlı kural:
  - Gecikmeli W ile gecikmesiz W arasında $\lVert\cdot\rVert_\infty$ < 1e-12. Bu, hem sabit α hem azalan takvim için geçerli olmalı.
  - Gerekçe: her evrenin çarpanı yalnız kendi saklanmış kaybına ve kendi sütunlarına bağlı. Sütunlar ayrık ve işlemler çarpımsal, dolayısıyla yer değiştiriyorlar.
  - Not: Bu sonuç **gecikme** içindir. Evre başına birden çok telafi adımı ("yığma") farklı bir W verir. Yığma ayrı bir sınıftır: sıradan bağımsızdır ama tek adımlı sürümle aynı değildir; bu ön kayda dahil değildir.

**Çürütme:** Herhangi bir hücrede eşik aşılırsa, bu ya bir kod hatası ya da önermede bir hatadır. Raporlanır ve çözülmeden devam edilmez.

## 3. Kod tutarlılığı ve replikasyon (tahmin sayısına girmez)

**K1.** Aşağıdaki noktalarda **gözlenen** Δ, exp5'teki değere < 1e-12 farkla eşit olmalı:
- F3b A ailesi, ε = 0.15 (exp5 takvimi);
- seçici α = 1 (F3a, S1 çarpan 0.5, S6 K/N 0.12);
- kümülatif hedef d* = 0.2;
- S1 çarpan 0.5 ve S6 K/N = 0.12'deki bütün hücreler.

Net iz, null tohumunun sırası farklı olduğu için exp5'teki değerle yalnız yaklaşık eşleşir. Bu sapma raporlanır, ölçüt değildir.

**K2.** F5'te TF = 0.1 ve 0.2 faydaları exp5'teki değerlerle aynı olmalı (0.477 − 0.244 ve 0.358 − 0.158). Bu bir replikasyon, tahmin değil.

## 4. Yeni tahminler (N1–N6)

Hükümlerin aralıkları her tahmin için önceden yazıldı.

**N1 — F3b, değişim ile monotonluk.** 6 kombinasyon (2 aile × 3 dinamik) değerlendirilecek. Her kombinasyonda: ε ızgarası ile ortalama net iz arasında Spearman ρ ≥ 0.9.
- A ailesinde 4 nokta var. Bu durumda ρ ≥ 0.9, tam monotonluk demek (ρ = 1). Bu bilerek seçildi.
- B ailesinde 7 nokta var; ρ ≥ 0.9 en fazla bir komşu yer değişimine izin verir.
- **Hüküm:** 6/6 kombinasyon → doğrulandı; 4–5/6 → kısmen; ≤ 3/6 → çürütüldü.

**N2 — F3a, seçici kuralda miktar ile monotonluk.** Her dinamikte, α ızgarası boyunca ortalama e ile ortalama net iz arasında Spearman ρ hesaplanacak (5 nokta).
- **Hüküm:** Üç dinamikte de ρ ≥ 0.9 → doğrulandı. Hiçbir dinamikte ρ < 0.7 yok ve en az birinde 0.7 ≤ ρ < 0.9 → kısmen. Herhangi bir dinamikte ρ < 0.7 → çürütüldü.

**N3 — S1, zayıflatma çarpanı.** 12 kombinasyon (4 çarpan {0.3, 0.5, 0.7, 1.0} × 3 dinamik). Her kombinasyonda ağ başına eşleştirilmiş karşılaştırma: seçici α = 1'in net izi > hasarlı azalan takvimin net izi.
- **Hüküm:** Her kombinasyonda ≥ 10/12 ağ → doğrulandı. Hepsinde ≥ 7/12 ve en az birinde 7–9/12 → kısmen. Herhangi birinde ≤ 6/12 → çürütüldü.
- Hasarlı kuralın net izi çarpan başına ayrı raporlanır; tek bir genel bant iddia edilmez.

**N4 — S6, yük.** Kombinasyonlar: K/N ∈ {0.05, 0.08, 0.12} × 3 dinamik.
- **Tavan kuralı:** Telafisiz overlap'ın sıra ortalaması ≥ 0.98 olan kombinasyon "tavan" diye işaretlenir ve değerlendirilmez.
- Kalan her kombinasyonda N3'teki ölçüt uygulanır; hükümler de N3'teki gibidir.
- En az 6 kombinasyon değerlendirilemezse hüküm "değerlendirilemedi" olur.
- D1(a) her K/N'de ayrıca geçerli olmalı.

**N5 — S7, eşit boyut, seçici kural.**
- **Birincil ölçüt:** Her dinamikte en sık en iyi sıra ≤ 6/12 ağ. exp5'te eşit olmayan boyutta bu oran 12/12'ydi (R3→R2→R1). Şans altında ≥ 7/12 olasılığı ≈ 0.008.
- **İkincil ölçüt:** Her dinamikte net iz ≤ 0.03.
- **Hüküm:** Birincil ve ikincil her dinamikte sağlanırsa → doğrulandı. Birincil sağlanır, ikincil bir dinamikte bile sağlanmazsa → kısmen. Birincil herhangi bir dinamikte ≥ 7/12 olursa → çürütüldü. Bu durum "seçici kuralın tutarlı sırası bölge boyutundan geliyor" iddiasını çürütür.

**N6 — F5, telafi faydasının TF'ye bağlılığı.**
- (a) TF = 0.05'te fayda > 0, ağların en az 10/12'sinde.
- (b) Ortalama faydanın maksimumu iç bir noktada: TF ∈ {0.05, 0.1, 0.15}.
- **Hüküm:** İkisi de sağlanırsa → doğrulandı; biri → kısmen; hiçbiri → çürütüldü.

## 5. Keşifsel (ön kayıtlı değil)

- Kümülatif hedefin d* eğrisi (F3a).
- S2: d* duyarlılığı.
- S5: seçici kuralın gecikmeli sürümü.
- Bütün büyüklükler: hasarlı kuralın net izinin çarpana ve yüke göre değişimi.
- S1-0: blokaj durumunun betimsel sonuçları.

## 6. Raporlama kuralı

- Sonuç dosyasında üç tür ayrı sayılacak:
  - analitik kontroller (D1),
  - kod tutarlılığı ve replikasyon (K1, K2),
  - yeni tahminler (N1–N6).
- Bu dosya commit'ten sonra değiştirilmeyecek. Gerekirse yeni bir sürüm açılacak ve gerekçesi yazılacak.
