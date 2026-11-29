# Figür planı v2 + exp6 ön kayıt taslağı (commit'ten önce denetim için)

**Tarih:** 29 Kasım 2026
**Durum:** Taslak. Ön kayıt kısmı (bölüm D), denetçi onayından sonra ayrı bir dosya olarak commit'lenip push'lanacak. Koşular ondan sonra başlayacak.

## v1'e göre değişiklikler (denetçinin v1 incelemesi)

**Denetçinin bulgularına cevaplar:**
- **Bulgu 1:** ε takvimi ortalaması sabit olacak şekilde yeniden tanımlandı. Ek olarak, ε = 0.15'in exp5'e denk geldiği varsayımı düzeltildi (bkz. not B1).
- **Bulgu 2:** A1 durumu "kısmen" yapıldı. Silinme ve zayıflatma ayrı yazıldı. Weber ve ark.'ta zayıflatmaya karşılık gelen bir şey bulundu (A1'e bkz.).
- **Bulgu 3:** A3 kurala göre ayrıldı. "Bifurkasyon" ve "daha keskin" ifadeleri çıkarıldı.
- **Bulgu 4:** S5 koşulmadan önce kod üzerinde kontrol edildi. Hasarlı kural için bir önerme olarak çözüldü. Seçici kural için iz mümkün; orada koşu kalıyor (bölüm C).
- **Bulgu 5:** Künye doğrulandı: Weber M, Maia PD, Kutz JN (2017). *Estimating memory deterioration rates following neurodegeneration and traumatic brain injuries in a Hopfield network model.* Front. Neurosci. 11:623. doi:10.3389/fnins.2017.00623.
- **Bulgu 6:** Sonuç dosyasının v4 ve v5 değişiklikleri bölüm E'de.

**Denetçinin önerdiği eklemeler:**
- F2 tablo biçimine çevrildi: teori ile ölçülen değerler aynı tabloda.
- F3 iki panele ayrıldı.
- Yeni figürler eklendi: yük duyarlılığı (S6), eşit boyutlu seçici kural (S7) ve F4'e null bandı.
- Tahminler keskinleştirildi; çürütme ölçütleri önceden yazıldı.

---

## A. Maia önerilerinin durumu (düzeltilmiş)

### A1. Hasar modeli — durum: kısmen

- **Karşılanan:** Operatörün yapısı. Hasar presinaptik ve kolon bazlı: hasarlı nöronun çıkışları etkileniyor. Weber ve ark. 2017'de FAS düğüm (nöron) düzeyinde uygulanıyor; bizim kolon operatörümüz bu düzeye karşılık geliyor.
- **Ayrılması gereken iki parça:**
  - **Silinme ($p_{del}$):** Scheff'in **sinaps kaybı** verisinden geliyor (lamina III 0.42, lamina V 0.29). FAS ile ilgisi yok; makalede bu şekilde yazılacak.
  - **Zayıflatma (0.5):** FAS'ın yerine konan bir vekil. Weber ve ark. 2017 (s. 5) FAS tiplerini şöyle tanımlıyor:
    - yansıma (reflection): ateşleme hızını yarıya indiriyor, $\tilde S = 0.5S$;
    - blokaj: $\tilde S = 0$;
    - filtreleme: hıza bağlı.

    Yani 0.5, yansıma tipine karşılık geliyor; 0 da blokaja. **Ama:** Weber'de FAS tipi nöron başına, verilen bir oranla (Wang ve ark. dağılımları) atanıyor. Bizde ise bütün hasarlı sütunlara tek bir çarpan uygulanıyor. Bu yüzden 0.5 "yansımayla tutarlı bir değer". "FAS'tan türetildi" diyemeyiz.
  - **Gerekçe:** Yükü S1 taraması taşıyacak, aralık {0, 0.3, 0.5, 0.7, 1.0}.
    - 0: tam blokaj.
    - 0.5: yansıma.
    - 1.0: yalnız silinme.

    Weber'deki rejim argümanı yalnız bu aralığın seçimini gerekçelendirmek için kullanılacak.
- **Yapılmayacak (gelecek çalışma):** Weber'in nöron başına rejim dağılımını uygulayan bir operatör. Bu, dondurulmuş modelin değişmesi demek; ayrı bir model sürümü gerektirir.

### A2. Telafi biyolojisi ve zaman ölçeği — durum: kısmen

- Biyoloji tablosu ve Scheff kalibrasyonu hazır. Kalibrasyon tek bir veri noktasına dayanıyor.
- **Gecikmeli telafi, P4 sınıfında bir önerme olarak çözüldü** (kod kontrolü, `exp1_v4.comp_block`):
  - Kodda $f_i = 1+\alpha(b_i-a_i)/s_i$. Burada $b_i-a_i$, evre $r$'nin hasarından hemen önceki ve sonraki satır L1 farkı, yani **evrenin kendi kaybı**. $s_i$ da hasar sonrası $R_r$ sütunlarının L1 toplamı.
  - Evre $r+1$'in hasarı yalnız $R_{r+1}$ sütunlarına dokunuyor. Dolayısıyla ne $R_r$ sütunlarını ne $b_i-a_i$'yi değiştiriyor.
  - O halde $f^{(r)}$ gecikmeden bağımsız. Ayrık sütunlara uygulanan çarpımsal işlemler de yer değiştiriyor.
  - **Önerme (P4-gecikme):** Hasarlı kural + kolon operatörü altında, telafinin evrenin kendi kaybından ve kendi sütunlarından hesaplandığı her gecikme veya yığma düzeni aynı $W$'yi verir. Bunun ön koşulu, sayısal $\alpha$'nın evre indeksine bağlı olmaması ya da aynı kalmasıdır.
  - **Sınır:** α(d) hücresinde α, kümülatif hasar d'ye bağlı. Gecikmede d farklı ölçülürse sonuç değişebilir; bu durum önermenin dışında.
- **Seçici kural için iz mümkün:** Bu kural $R_r$'nin **dışındaki** sütunları ölçekliyor. Telafi bir evre gecikirse, ölçeklenen sütunlar arasına bir sonraki evrede hasar görecek sütunlar da girer. Sıraya bağlı bir fark doğabilir. → S5 yalnız seçici kural için koşulacak (keşifsel).
- **Maia'nın referansı okundu.** Calderone ve ark. 2024, *The Role of Neuroinflammation in Shaping Neuroplasticity and Recovery Outcomes Following TBI: A Systematic Review*, Int. J. Mol. Sci. 25:11708, doi:10.3390/ijms252111708.
  - **Ne vermiyor:**
    - Homeostatik ölçekleme ya da sinaptik telafi için nicel bir model veya zaman sabiti vermiyor ("homeostasis" ve "synaptic scaling" metinde hiç geçmiyor).
    - TBI üzerine; AD'nin ilerleyici hasarına doğrudan uygulanamaz.
  - **Ne veriyor (nitel):**
    - İyileşme fazlara ayrılıyor: akut, subakut, kronik (hayvan modellerinde 1, 7, 30 gün).
    - Mikroglia aktivasyonu saatler içinde başlıyor ve haftalarca sürüyor.
    - Nöroinflamasyon nöroplastisiteyi baskılıyor; inflamasyon yolları inhibe edilince iyileşme artıyor.
  - **Bizim için anlamı:** Telafi kapasitesinin sabit olmadığına, hasarın ve inflamasyonun durumuna göre değiştiğine dair nitel bir destek. Bu, iz bırakan sınıflara karşılık geliyor: evreye bağlı α (koşul a) ve durum bağımlılık (koşul d). Yani referans "homeostatik model makul" iddiasını değil, "α evreden evreye değişir" varsayımını destekliyor.
  - **Atıf şekli:** Yalnız nitel bağlam olarak, tek cümleyle. Zaman ölçeği için nicel gerekçe olarak kullanılmayacak.

### A3. Telafi şiddeti ve iz — durum: teori var, figür yok

- **Hasarlı kural sınıfı:** İz, telafi miktarından bağımsız. α sabitken her α'da Δ = 0 (P4). İzi belirleyen, α'nın evreler arasında **değişimi**.
- **Seçici kural:** α = 0 iken iz tam olarak 0 (P1). α büyüdükçe iz de büyüyor. Burada miktar belirleyici.
- **Kümülatif hedef:** Çarpanlar geçmişe bağlı; P4 indirgemesi gösterilmedi. d* ile taranacak.
- **Maia'ya yazılacak çerçeve:** "Hasarlı kuralda bir eşik yok, düz sıfır var. İz miktardan değil evreler arası farktan geliyor. Seçici kuralda ise miktarla büyüyor." "Bifurkasyon" kelimesi kullanılmayacak.

### A4. Maia'ya ilk mailde yazılan, artık geçersiz iddialar
v1'deki gibi: η² = 0.69, "Braak yönü en kötü", 2×2 kontrolün yorumu.

---

## B. Figür planı

**Genel kurallar:**
- Hata çubukları: %95 GA, 12 ağ üzerinden.
- Net iz = gözlenen Δ − permütasyon null'ının ortalaması.

### Ana metin

| # | İçerik | Veri | Yeni koşu |
|---|---|---|---|
| F1 | Model şeması (Teoman onaylarsa) | — | yok |
| **F2** | **Sınıflandırma tablosu.** Satırlar kural sınıfları: hasarlı sabit α, hasarlı sabit α_r, hasarlı azalan α_k, α(d), kümülatif hedef, uniform, seçici. Sütunlar: teorik durum ve dayandığı önerme ("kesin 0, P4" / "iz mümkün, koşul (b)"), net iz sign, net iz HB 0.1, net iz HB 0.2 (p = 0.42). | var (exp5 null'ları) | yok |
| **F3a** | **Miktar paneli.** Yatay eksen: etkin telafi oranı $e=(L_\text{son}-L_{nc})/(L_0-L_{nc})$, L = toplam $\lVert W\rVert_1$. Eğriler: hasarlı sabit α (α ∈ {0, 0.25, 0.5, 0.75, 1}; düz sıfır); seçici (aynı α ızgarası); kümülatif hedef (d* ∈ {0, 0.1, 0.2, 0.3, 0.4}). Dikey eksen net Δ; ikincil eksen η², null çizgisi ≈ 0.10. Paneller: sign, HB 0.1, HB 0.2. | kısmen | **var** |
| **F3b** | **Değişim paneli.** Sabit $\bar\alpha$'da takvim $\alpha_k=(\bar\alpha+\varepsilon,\ \bar\alpha,\ \bar\alpha-\varepsilon)$. İki aile: $\bar\alpha=0.85$, ε ∈ {0, 0.05, 0.10, 0.15}; $\bar\alpha=0.70$, ε ∈ {0, 0.05, …, 0.30}. Aynı üç dinamik. | kısmen | **var** |
| F4 | Ana tablo net iz, nokta grafiği. Null ortalaması ve %95 bandı gözlenenin yanında. Dinamik × p_del. F2'deki sayıları tekrar etmesin: F2'de yalnız p = 0.42, F4'te p_del karşılaştırması. | var | yok (null bandı mevcut çıktıdan) |
| F5 | Telafi faydası ile dinamik ilişkisi. **TF sürekli eksen:** {0, 0.05, 0.1, 0.15, 0.2, 0.3}; telafisiz ile hasarlı α = 1 arasındaki fark. | kısmen | **var** (küçük) |
| F6 | En iyi sıra ısı haritası (keşifsel; altyazıda P4 özdeşliği) | var | yok |

**Not B1:** Denetçi, ε = 0.15'in exp5 değerine denk geldiğini yazmış. Bu yalnız $\bar\alpha=0.85$ ailesinde doğru, çünkü exp5 takvimi (1, 0.85, 0.7). $\bar\alpha=0.70$ ailesinde ε = 0.15 başka bir nokta, (0.85, 0.70, 0.55). Bu yüzden iki aile var: 0.85 ailesindeki ε = 0.15 noktası, exp5'in birebir replikasyonu olacak.

### Koşullu heterojen bölüm
- F7: SNR ilkesi (exp3, exp4); M5 notu bu bölümde.

### Ek

| # | İçerik | Yeni koşu |
|---|---|---|
| S1 | Zayıflatma çarpanı ∈ {0, 0.3, 0.5, 0.7, 1.0}. Ana hücrelerde net iz: hasarlı sabit α = 1, hasarlı azalan α_k, kümülatif hedef, seçici α = 1. | **var** |
| S2 | α(d): Scheff noktaları ve d* ∈ {0.2, 0.25, 0.3, 0.35} duyarlılığı | **var** (küçük) |
| S3 | T4 eşleştirilmiş farkları + homojen SNR | yok |
| S4 | Uniform kural, heat-bath net izi; p = 0.29'daki 0.033 notu | yok |
| S5 | Gecikmeli telafi: hasarlı kuralda önerme (A2), seçici kuralda koşu | **var** (küçük, keşifsel) |
| **S6** | **Yük duyarlılığı:** K/N ∈ {0.05, 0.08, 0.12}, ana hücreler | **var** |
| **S7** | **Eşit bölge boyutu + homojen cs, seçici kural:** (167, 167, 166) | **var** (küçük) |

---

## C. Koşu planı (exp6)

- **Sabit kalanlar:** Model (dondurulmuş, homojen cs), 12 ağ × 10 tekrar, $p_{del}$ = 0.42 (S1 ve S6'da ayrıca 0.29 yok), permütasyon null'ı (ağ başına 500).
- **Dinamikler:** sign, HB 0.1, HB 0.2. F5'te TF ızgarası.
- **Dosyalar:** `exp6_v1.py` (bütün taramalar), `exp6_raw.txt`.

---

## D. Ön kayıtlı tahminler (taslak — commit'lenecek hali bu)

Her tahmin için önceden belirlenen hükümler: **doğrulandı / kısmen / çürütüldü**.

**D1 (analitik, kesin).** Aşağıdakilerin hepsinde, her ağda Δ < 1e-12:
- hasarlı kural + sabit α: her α'da, her zayıflatma çarpanında (S1), her K/N'de (S6), her dinamikte;
- seçici kural, α = 0;
- hasarlı kural + gecikmeli telafi, sabit α (S5, P4-gecikme önermesi).

Çürütme: herhangi bir hücrede Δ ≥ 1e-12. Bu, kod hatası ya da önermede bir hata demek.

**D2 (F3b, değişim).** Her iki $\bar\alpha$ ailesi ve her dinamik için ayrı ayrı:
- (i) ε = 0'da |net Δ| < 0.005.
- (ii) ε ızgarası üzerinde net Δ ortalamaları ile ε arasında Spearman ρ ≥ 0.9.
- (iii) $\bar\alpha=0.85$, ε = 0.15 noktası exp5 değeriyle GA içinde: sign 0.012, HB 0.1 0.011, HB 0.2 0.011 (her biri ± kendi GA'sı).

Hüküm: (i)–(iii) altı koşulun (2 aile × 3 dinamik) hepsinde sağlanırsa doğrulandı; en az dördünde sağlanırsa kısmen; daha azında çürütüldü.

**D3 (F3a, seçici kural, miktar).** Her dinamikte:
- (i) α ızgarasında net Δ, e ile monoton artıyor (Spearman ρ ≥ 0.9).
- (ii) α = 1'de net Δ exp5 değerinin GA'sı içinde (sign 0.177, HB 0.1 0.129, HB 0.2 0.079).

Çürütme: herhangi bir dinamikte ρ < 0.7.

**D4 (F3a, kümülatif hedef).** Yön tahmini yok; keşifsel. Yalnız d* = 0.2 noktası exp5 değerinin GA'sı içinde olmalı (replikasyon kontrolü).

**D5 (S1, zayıflatma çarpanı).** Her çarpanda ve her dinamikte:
- (i) seçici α = 1'in net izi > hasarlı azalan α_k'nın net izi; ağların en az 10/12'sinde (eşleştirilmiş).
- (ii) Hasarlı azalan α_k'nın net izi için tek bir genel bant tahmin edilmiyor; çarpan başına raporlanacak.

Çürütme: herhangi bir (çarpan, dinamik) çiftinde (i)'nin sağlandığı ağ sayısı ≤ 6/12.

**D6 (S6, yük).** Her K/N'de:
- D1 geçerli.
- D5(i)'deki sıralama (seçici > hasarlı azalan) ağların en az 10/12'sinde.
- Büyüklüklerin yükle değişimi keşifsel.

**D7 (S7, eşit boyut, seçici kural).**
- Net iz ≤ 0.03, her dinamikte. Karşılaştırma için homojen kurulumdaki eşit olmayan boyut: 0.08–0.18.
- Çürütme: herhangi bir dinamikte net iz > 0.05. Bu, "seçici kuralın izi bölge boyutundan geliyor" iddiasını çürütür.

**D8 (F5, TF ızgarası).** Telafinin faydası (hasarlı α = 1 eksi telafisiz):
- TF = 0'da ≤ 0.
- TF ∈ {0.1, 0.2}'de > 0, 12/12 ağda.

Ara noktalar keşifsel.

**Keşifsel (ön kayıtsız):** S2 (d* duyarlılığı), S5'in seçici kısmı, D4'ün d* eğrisi.

---

## E. Sonuç dosyasında v3 → v5 değişiklikleri (denetçinin bulgu 6'sına cevap)

- **v4**, denetçinin v3 incelemesinden üç ifade düzeltmesi:
  - §5.2: iz–atama özdeşliği yalnız α_k ve α(d) için yazıldı; kümülatif hedefte "gösterilmedi".
  - §3: "açıklanıyor" → "özdeş; mekanizması açık".
  - §4: tek bölge telafisinin heat-bath'teki faydası "olası açıklama (sınanmadı)" olarak işaretlendi.
- **v5**, push kaydı eklendi. Kaynak: GitHub Activity API (`/repos/teomandinckurt/degradation-order-memory/activity`, sunucu zaman damgaları).
  - `6993c78` dal oluşturma push'u: 2026-11-28T18:29:04Z.
  - `8d165a6` push'u: 19:20:20Z.
  - Ana tablo koşusunun push'tan sonra başladığı hâlâ yazarın beyanı.
- **Doğrulama:** Denetçi aynı uç noktayı kimlik doğrulaması olmadan sorgulayabilir; repo herkese açık.
