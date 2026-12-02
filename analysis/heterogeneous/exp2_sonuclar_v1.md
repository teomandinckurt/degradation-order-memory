# exp2: Kazanca duyarlı dinamik ve denetim düzeltmeleri, v1

**Tarih:** 28 Kasım 2026

**Kod:** `exp2_v1.py`. Çekirdek `exp1_v4.py`'den içe aktarılıyor; freeze hatası bu dosyada düzeltildi. Buradaki bütün sayılar `python exp2_v1.py 12 10 HB,B,T2,F` komutuyla tek koşuda üretildi.

**Denetim girdisi:** AUDIT_EXP1_v1 (bulgu 1–5, 7) ve denetçinin kendi testi (`audit_exp1_v1.py`; 3 ağ).

## Kurulum (exp1'den farkları)

- **Dinamik: senkron heat-bath.** Bu Glauber dinamiği değil; Glauber asenkrondur. Daha önce hem ben hem denetçi yanlış adlandırmıştık.
  - Güncelleme kuralı: $P(S_i=+1)=1/(1+e^{-2h_i/T})$, 50 adım, erken durma yok.
  - Sıcaklık: $T = \mathrm{TF}\times$ (hasarsız ağda, ipucu seti 0 ile ölçülen medyan $|h|$), TF ∈ {0.1, 0.2}.
  - Rastgele sayılar ipucu tekrarına bağlı. Altı sıra aynı rastgele akışı kullanıyor, yani sıralar eşleştirilmiş.
  - Hasarsız ağda overlap: TF=0.1'de ≈0.93, TF=0.2'de ≈0.86 (denetçinin 3 ağdaki ölçümü).
- **Yeni hücre: uniform kural** (her evrede bütün sütunlar ölçekleniyor). P2'nin bu dinamikte geçerli olup olmadığını test ediyor.
- **Yeni sütun: "ağ başına p<0.05".** 12 ağın kaçında RM-ANOVA F testi anlamlı çıktığını gösteriyor. η² null beklentisi ≈ 0.10.
- **Ortak ayarlar:** 12 ağ × 10 tekrar. ± değerleri ağlar üzerinden %95 GA. Hasar varsayılanı $p_{del}=0.42$, zayıflatma 0.5, kolon bazlı operatör.

---

## 1. Heat-bath, ana hücreler ($p_{del}=0.42$)

| Hücre | TF=0.1: ovl | Δ ± GA | η² | p<.05 | TF=0.2: ovl | Δ ± GA | η² | p<.05 |
|---|---|---|---|---|---|---|---|---|
| telafi yok | 0.233 | 0 | 0 | 0/12 | 0.162 | 0 | 0 | 0/12 |
| hasarlı sabit α=1 | **0.373** | 0 | 0 | 0/12 | **0.297** | 0 | 0 | 0/12 |
| hasarlı sabit α=0.5 | 0.328 | 0 | 0 | 0/12 | 0.245 | 0 | 0 | 0/12 |
| hasarlı bölgeye özgü α_r | 0.323 | 0 | 0 | 0/12 | 0.264 | 0 | 0 | 0/12 |
| **hasarlı azalan α_k** | 0.356 | **0.074 ± 0.012** | 0.75 | 12/12 | 0.281 | **0.041 ± 0.009** | 0.62 | 12/12 |
| hasarlı örnek takvim α(d) (lamina III uyumlu; d*=0.35, κ=8) | 0.332 | 0.112 ± 0.019 | 0.89 | 12/12 | 0.265 | 0.063 ± 0.012 | 0.76 | 12/12 |
| kümülatif hedef satır (kırpmalı) | 0.309 | 0.117 ± 0.022 | 0.85 | 12/12 | 0.248 | 0.058 ± 0.011 | 0.72 | 12/12 |
| seçici α=1 | 0.321 | 0.203 ± 0.020 | 0.94 | 12/12 | 0.267 | 0.122 ± 0.016 | 0.89 | 12/12 |
| UNIFORM sabit α=1 | 0.375 | 0 | 0 | 0/12 | 0.300 | 0 | 0 | 0/12 |
| UNIFORM sabit α=0.5 | 0.321 | 0.006 ± 0.001 | 0.10 | 1/12 | 0.234 | 0.005 ± 0.001 | 0.10 | 1/12 |
| UNIFORM azalan α_k | 0.358 | 0.006 ± 0.002 | 0.08 | 0/12 | 0.278 | 0.008 ± 0.002 | 0.18 | 6/12 |

**En iyi sıra:** Hasarlı azalan α_k, örnek takvim ve seçici kuralda R3→R2→R1 (9–12/12). Bu, sign dinamiğindeki sonuçla aynı.

**Δ hakkında not:** Δ, en iyi ve en kötü sıra arasındaki fark olduğu için gürültüde bile sıfırdan büyük çıkar. Uniform satırlarındaki 0.005–0.008 değerlerini η² ve anlamlı ağ sayısıyla birlikte okumak gerekiyor.

### Okuma

1. **Heat-bath dinamiğinde telafi işe yarıyor.** Telafisiz 0.233 iken α=1 ile 0.373 (TF=0.1). Hafif hasarda 0.361'den 0.610'a çıkıyor (aşağıda). Denetçinin 3 ağdaki bulgusu 12 ağda doğrulandı.
2. **P4 dinamikten bağımsız.** Sabit α ve sabit α_r, iki sıcaklıkta da tam sıfır sıra etkisi veriyor. Beklenen sonuç bu, çünkü P4 nihai matrisler hakkında bir önerme.
3. **Hasarlı kuralda azalan α_k izi, telafinin işlevsel olduğu rejimde de var.** 12/12 ağda anlamlı. Sıcaklık arttıkça küçülüyor: sign'da 0.110, TF=0.1'de 0.074, TF=0.2'de 0.041.
4. **Uniform kural (P2 sınıfı) heat-bath'te de büyük ölçüde iz bırakmıyor.** Ana kurulumda (TF=0.1) sabit α=0.5 ve azalan α_k'da η² null düzeyinde; anlamlı ağ sayısı 1/12 ve 0/12. Zayıf bir iz yalnız TF=0.2'de (6/12, η² 0.18), homojen bağlantıda ve hafif hasarda görülüyor (aşağıda; Δ ≤ 0.02).
   - **Düzeltme:** Daha önce 1 ağlık deneme koşusuna dayanarak "P2 heat-bath'te çöküyor gibi" demiştim. 12 ağda bu doğrulanmadı. Doğru ifade: **"P2'nin görünmezliği sıfır eşikli sign dinamiğinde kesin; kazanca duyarlı dinamikte yaklaşık geçerli. Küçük ve koşula bağlı bir iz bırakıyor."**
   - Sign referansı: uniform sabit α=1, sabit α=0.5 ve azalan α_k'nın üçü de overlap 0.4881 ve Δ=0 veriyor. Bu değer telafisiz ağla aynı.

## 2. Heat-bath: boyut/bağlantı ayrıştırması (D) ve hafif hasar (E)

| Hücre | TF=0.1: Δ ± GA | η² | p<.05 | en iyi | TF=0.2: Δ ± GA | η² | p<.05 |
|---|---|---|---|---|---|---|---|
| eşit boyut + het. cs: hasarlı azalan α_k | 0.062 ± 0.011 | 0.70 | 12/12 | R3→R2→R1 12/12 | 0.030 ± 0.006 | 0.47 | 11/12 |
| eşit boyut + het. cs: UNIFORM azalan α_k | 0.010 ± 0.002 | 0.18 | 3/12 | dağınık | 0.008 ± 0.001 | 0.16 | 2/12 |
| orij. boyut + homojen cs: hasarlı azalan α_k | 0.026 ± 0.006 | 0.28 | 6/12 | dağınık | 0.024 ± 0.008 | 0.33 | 10/12 |
| orij. boyut + homojen cs: UNIFORM azalan α_k | 0.015 ± 0.003 | 0.27 | 7/12 | R3→R2→R1 9/12 | 0.020 ± 0.003 | 0.42 | 12/12 |
| p=0.29 telafi yok (ovl) | 0.361 | — | — | — | 0.205 | — | — |
| p=0.29 hasarlı α=1 (ovl) | **0.610** | 0 | 0/12 | — | **0.471** | 0 | 0/12 |
| p=0.29 hasarlı azalan α_k | 0.128 ± 0.016 | 0.89 | 12/12 | R3→R2→R1 12/12 | 0.106 ± 0.014 | 0.88 | 12/12 |
| p=0.29 UNIFORM azalan α_k | 0.008 ± 0.002 | 0.13 | 2/12 | dağınık | 0.015 ± 0.002 | 0.30 | 10/12 |

- **Hasarlı kural:** Sign dinamiğindeki örüntü heat-bath'te de tekrarlanıyor. Boyut eşitlenince etki korunuyor; bağlantı homojenleşince küçülüyor ve en iyi sıra dağılıyor. Yani bu kuralda **etkiyi taşıyan şey bağlantı heterojenliği.**
- **Uniform kural:** Zayıf izi homojen bağlantıda daha belirgin (12/12, TF=0.2). Kaynağı belirsiz; yorum yapmıyorum.
- **Hafif hasar:** Hasarlı kuralın izi en büyük değerine burada ulaşıyor (0.128). Telafinin en işlevsel olduğu koşul da bu (0.361 → 0.610).

## 3. Denetim düzeltmeleri (sign dinamiği)

### B'. Kırpma testi, freeze düzeltilmiş

| Hedef | kırpmalı | freeze (W0·maske; silinmiş sinaps dirilmiyor) |
|---|---|---|
| global | 0.212 ± 0.022 | 0.210 ± 0.021 |
| satır | 0.209 ± 0.022 | 0.202 ± 0.022 |

Düzeltilmiş freeze varyantıyla da sonuç değişmiyor. **Kırpma, Δ'yı taşımıyor.**

### T2. İki fazlı operatör + hasarlı kural, α=0.5: ağ başına anlamlılık

- Ağ başına η²: 0.07–0.28. 12 ağın 9'unda η² null'ın (0.10) üstünde.
- Ağ başına p: yalnız **3/12** ağda p<0.05.
- **Sonuç:** İz zayıf ve tutarsız. "Null'ın üstünde" ifadesi raporlardan **çıkarıldı.** Yerine "zayıf, tutarsız; 3/12 ağda anlamlı" yazılacak.

### F'. Kalibrasyon (zayıflatma kapalı; etkin α altı sıranın ortalaması; 3 ağ)

- Izgara genişletildi: $d^*$ ∈ {0.30, 0.33, 0.35, 0.37, 0.39, 0.41}, κ ∈ {2, …, 64}. En iyi uyum artık ızgaranın iç noktası: $d^*=0.37$, $\kappa=16$, SSE ≈ 0, simülasyondaki etkin α (1.00, 1.00, 0.74).
- Ama veriyle neredeyse aynı uyumu veren birçok kombinasyon var:

| $d^*$ | κ | SSE |
|---|---|---|
| 0.33 | 8 | 0.0025 |
| 0.39 | 32 | 0.0024 |
| 0.41 | 64 | 0.0048 |
| 0.35 | 8 | 0.0049 |

- Uyum fiilen **tek bir veri noktasına** (lamina III, α=0.74) dayanıyor. Diğer iki nokta yalnız $d^*\gtrsim0.33$ kısıtını veriyor.
- **Makalede yazılacak:** "Veri, eşiğin yaklaşık 0.33–0.41 arasında olduğuyla tutarlı. Eşik ve eğim ayrı ayrı belirlenemiyor."
- Kullandığımız örnek takvim ($d^*=0.35$, κ=8) altı sıranın ortalamasıyla etkin α=0.81 veriyor. Bu, veriden (0.74) biraz yumuşak. Satır adı "örnek takvim (lamina III uyumlu)" olarak değiştirildi.

---

## 4. Güncellenmiş bulgular

1. **Telafinin işlevi dinamiğe bağlı.** Sign dinamiğinde telafi hiç yardım etmiyor (0.488 → 0.480). Heat-bath'te belirgin yardım ediyor (+0.14 ile +0.25 overlap). Makalenin biyolojik çerçevesi heat-bath sütununa dayanmalı. Sign dinamiği, önermelerin temiz olduğu analitik referans olarak kalmalı.
2. **Hasarlı kuralda izin mekanizması sign dinamiğinde "bloklar arası telafi dengesizliği".** Her bölgeye eşit telafi (0 ya da 1) zararsız. Bölgelere farklı α vermek overlap'i 0.419'a düşürüyor (denetçi bulgusu 2).
   - Heat-bath'te telafinin **miktarı** da önemli. Burada en kötü sıra, en güçlü bağlantılı bölgenin (R1) en çok telafiyi aldığı sıra değil: R1 ilk sırada hasar görüp α=1 alıyor. Yani mekanizma daha karmaşık.
   - Bu yorum test edilmedi; bölüm 5'teki açık noktalara bakın.
3. **Atamaya indirgeme (P4) her iki dinamikte de geçerli.** Bu kombinasyonda sıra izi, telafi kapasitesinin bölgelere dağılımını yansıtıyor.
4. **Uniform kural (Horn ve Bachmann tipi global telafi) her iki dinamikte de büyük ölçüde iz bırakmıyor.** Heat-bath'te zayıf, koşula bağlı bir iz var (Δ ≤ 0.02).
   - Bu, biyolojik sonucu güçlendiriyor: AD'nin kanonik global telafisi sıra izi bırakmıyor; iz, telafinin bölgeye özgü dağılımından geliyor.
5. **Sıcaklık arttıkça izler küçülüyor** ama 12/12 anlamlı kalıyor. TF=0.5'te hasarsız ağ bile çöktüğü için (≈0.29, denetçi) bu sıcaklık kullanılmadı.

## 5. Açık noktalar

- [ ] Heat-bath'te en iyi/en kötü sıranın mekanizması (dengesizlik mi, miktar mı?). Bunu ayırmak için gereken hücreler: (i) bütün bölgelere aynı ortalama α ama farklı dağılım; (ii) cs'yi yalnız R1 için değiştirme.
- [ ] Heat-bath'te seçici kural ve kümülatif hedef için D ayrıştırması (koşturulmadı).
- [ ] Heat-bath'te sıcaklığın daha sistematik taranması, örneğin TF ∈ {0.05, 0.1, 0.15, 0.2, 0.3}.
- [ ] `exp1_v4.py` + `exp2_v1.py`'nin 12 ağla bütünüyle yeniden koşturulması. exp1 ana tablosu `exp1_v4` ile yeniden koşturulmadı; çekirdek aynı, sayılar exp1_v1/v2 koşularından.
- [ ] K/N taraması; kısmi sönüm (P4'e göre atamaya indirgenecek).
