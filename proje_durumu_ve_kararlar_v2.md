# Hopfield sıra-etkisi makalesi: durum, kararlar ve plan (v2)

**Tarih:** 1 Aralık 2026 (v2: figürler tamamlandı)
**Amaç:** Bu dosya projenin tek referans belgesi. Yeni bir oturumda ya da bağlam sıkıştırıldıktan sonra önce bu dosya okunacak. Önemli bir karar alındığında güncellenip yeni sürüm numarasıyla kaydedilecek.

---

## 0. Bir paragrafta proje

Teoman Dinçkurt (Başkent Ü., Makine Müh.) Hopfield tipi bir çağrışımsal bellek ağında şu soruyu çalışıyor: **Toplam hasar aynıyken, bölgelerin hasar görme sırası geri çağırmayı etkiler mi?** Soru, yorulmadaki "yükleme sırası önemli mi" sorusundan geliyor.

- **v3:** "Sıra önemli, etki büyük (η² = 0.69)" iddiasıyla Network Neuroscience ve J. Computational Neuroscience'a gönderildi, ikisinde de desk reject.
- **Maia'nın geri bildirimi (28 Eylül 2026):** Pedro D. Maia (UT Arlington, Weber, Maia & Kutz 2017'nin yazarı) "very interesting and original ideas" dedi ve üç öneri verdi.
- **Şimdiki çerçeve:** Makale **teori önce** kuruldu. Ana sonuç, *hangi telafi sınıflarının sıra izi bırakıp hangilerinin bırakmadığının* sınıflandırması (P1–P4). Ön kayıtlı sayısal testler bu sınıflandırmayı doğruluyor.
- **Biyolojik olarak en makul kurulumda** iz küçük: kapasiteye yakın yükte net ≈ 0.01–0.04. Bu iz tamamen α'nın bölgelere atanmasından geliyor.

**Alan:** Hesaplamalı/teorik nörobilim. Teori kısmı uygulamalı matematik ve dinamik sistemlere yakın. Yorulma paraleli tartışmada yer alacak.
**Hedef:** Önce preprint, sonra Neural Computation ya da Biological Cybernetics. Maia'ya sonuçlar yazıldıktan sonra mail atılacak.

---

## 1. Çalışma düzeni (değişmez kurallar)

- **İki yapay zekâ:** Ben (yürüten) ve "denetçi" (ayrı bir YZ, bağımsız inceleme). Teoman denetçinin raporlarını bana yapıştırıyor. Her deney sonucu denetçiden geçmeden kapanmıyor. Denetçinin bulgularını körü körüne kabul etmiyorum: kendim koşup doğruluyorum, hatalıysa söylüyorum.
- **Commit kuralı:** Bütün commit'ler Teoman'ın adıyla atılıyor, Claude satırı eklenmiyor:
  `git -c user.name="teomandinckurt" -c user.email="teomandinckurt@users.noreply.github.com" commit -m "..."`
  Teoman, AI kullanımını makalenin kod kısmında kendisi beyan edecek.
- **İstisna:** Ön kayıt commit'i `6993c78` "claude" adıyla atıldı. Bu commit yeniden yazılmayacak, çünkü zaman damgası ön kaydın kanıtı.
- **Dosya kuralları:**
  - Tur başına en fazla 4 dosya.
  - Bir .md (değişiklikler, tablolar, açık noktalar) ve bir .py.
  - Dosya adlarında sürüm numarası.
  - Değişmeyen dosya tekrar gönderilmiyor.
- **Üslup:**
  - Bilinmeyen bilinmiyormuş gibi yazılır; abartı yok.
  - Durum ayrımları katı: planlandı ≠ yapıldı; koşuldu ≠ doğrulandı; ilginç ≠ özgün.
  - Formüller LaTeX ile yazılır.
  - Listeler işaretlenebilir onay kutusu.
- **Figür kuralı:** Elle ya da YZ ile çizilen şemalar Teoman'ın onayı olmadan yapılmaz. Veri figürleri repodaki koddan üretilir.
- **Usage:** Teoman'ın haftalık kotası sınırlı. Gereksiz tur ve token harcanmaz.

---

## 2. Maia'nın önerileri ve durumu

Maia'nın 28 Eylül 2026 maili. Teoman 29 Eylül'de teşekkür edip "sweep yapacağım" diye cevap verdi.

| # | Öneri | Durum | Ne yapıldı / ne eksik |
|---|---|---|---|
| 1 | Hasar modeli keyfi; (1−s)² gerekçesiz. Kendi makalelerinde FAS etkisini PDE ve Wang ve ark. dağılımlarından türetmişler. | **Kısmen** | (1−s)² kaldırıldı; yerine kolon bazlı (presinaptik) operatör geldi. **Silinme** ($p_{del}$ = 0.42 / 0.29) Scheff'in *sinaps kaybı* verisinden geliyor, FAS'tan değil. **Zayıflatma 0.5** bir FAS vekili: Weber 2017 s. 5'te yansıma (reflection) hızı yarıya indiriyor ($\tilde S = 0.5S$), blokaj sıfıra. Yani 0.5 yansımayla *tutarlı*, ama FAS'tan *türetilmiş* değil. Gerekçeyi S1 taraması taşıyor (çarpan 0.3–1.0; sıralama sağlam, büyüklükler değişiyor). Weber'in nöron başına rejim dağılımı operatörü gelecek çalışmaya bırakıldı. |
| 2 | Telafi neden biyolojik olarak makul; zaman ölçeği (1 hasar → 1 telafi) neden? Referans: IJMS 2024, 25(21):11708. | **Kısmen** | Kural–biyoloji eşleme tablosu ve α'nın Scheff sprouting kalibrasyonu var (tek veri noktasına dayanıyor). **Gecikme önermesi** kanıtlandı ve sayısal olarak doğrulandı (exp6 D1d, fark ≤ 2.5·10⁻¹⁶). Kapsamı: yalnız hasarlı kural, tek adımlı gecikme, d saklanıyorsa. **Referans okundu:** Calderone ve ark. 2024, TBI'da nöroinflamasyon ve nöroplastisite üzerine bir sistematik derleme, doi:10.3390/ijms252111708. Homeostaz ya da zaman sabiti vermiyor; nitel olarak "telafi kapasitesi evreye ve inflamasyona göre değişir" diyor. Bu, "α evreden evreye değişir" (koşul a/d) varsayımını destekliyor. Makalede tek cümlelik nitel bağlam olarak atıf yapılacak. |
| 3 | "Nice angle": telafi şiddeti – η² grafiği ("bifurkasyon"). Az telafide de çok telafide de sıra etkisi kaybolur mu? | **Karşılandı** (exp6 F3a/F3b, ön kayıtlı) | Hasarlı kuralda iz **miktardan bağımsız**: sabit α'da her değerde Δ = 0 tam (P4). İz yalnız evreler arası **değişimle** büyüyor; ortalama α sabitken monoton (N1, ρ = 1). Seçici kuralda iz miktarla büyüyor (N2). **"Bifurkasyon" kelimesi kullanılmayacak.** Maia'ya şöyle söylenecek: "eşik yok, düz sıfır var; iz miktardan değil değişimden geliyor; seçici kuralda ise miktarla büyüyor." "Senin sezginden daha keskin" gibi bir ifade kullanılmayacak. |

**Maia'ya ilk mailde yazılan, artık geçersiz iddialar.** Yeni mailde açıkça düzeltilecek:
- η² = 0.69 → Heterojen cs kurulumundandı. Etkinin büyük kısmı suboptimal bağlantı ağırlıklarından ve seçici kuraldan geliyordu.
- "Braak yönündeki sıra en kötü" → Homojen kurulumda tutmuyor; en iyi sıra dinamiğe bağlı.
- "2×2 kontrolde heterojenlik etkiyi mümkün kılıyor" → SNR ilkesiyle yeniden yorumlanacak (suboptimal ağırlıklandırma).

**Mailin tonu:** "Your question led to a cleaner result: the effect is smaller than I claimed, and here is exactly when it appears." Kutz'un adı anılmayacak.

**Arka plan:** Maia, J. Nathan Kutz'un (UW Uygulamalı Matematik; SINDy, DMD) öğrencisi. Matematik kökenli olduğu için P1–P4'ün ispatları temiz ve eksiksiz olmalı.

---

## 3. Dondurulmuş model (ana kurulum)

Kaynak: `preregistration/model_dondurma_ve_onkayit_v2.md`.

- **Ağ:** N = 500, K = 60 (K/N = 0.12, kapasiteye yakın), ±1 birimler.
  - Hebbian kural: $W_0 = \frac1N\xi^\top\xi$, köşegen 0.
  - Desen tohumu: seed (`RandomState`).
  - İpuçları: %10 gürültü, tohum 1000 + rep.
- **Bölgeler:** R1 = 75, R2 = 175, R3 = 250. **Bağlantı ölçeklemesi homojen (cs ≡ 1).**
  - Eski heterojen cs değerleri: R1R1 2.0, R2R2 1.5, R3R3 0.8, R1R2 1.8, R1R3 1.2, R2R3 0.6. Yalnız koşullu bölümde kullanılıyor.
- **Hasar (kolon bazlı):** Evre r'de iki adım:
  - $W_{:,r} \leftarrow 0.5\,W_{:,r}$;
  - sonra her girdi $p_{del}$ olasılıkla silinir.
  - $p_{del}$ = 0.42 (lamina III, ana değer) ya da 0.29 (lamina V).
  - Maske tohumu = 5000 + rep + 100·seed.
- **Telafi kuralları:**
  - **Hasarlı bölme (ana kural):** Yalnız r sütunları ölçeklenir. $f_i = 1+\alpha\,d_i/s_i$; $d_i$ evrenin kendi satır L1 kaybı, $s_i$ hasar sonrası $R_r$ sütunlarının L1 toplamı.
  - **Seçici (sağlam kaynak):** r'nin dışındaki sütunlar ölçeklenir.
  - **Artımlı uniform:** Bütün sütunlar ölçeklenir.
  - **Kümülatif hedef (kırpmalı, f ≥ 1):** $d^*$ ile, κ = kap(d*) = (1 − 0.74)/(0.42 − d*).
- **α takvimleri:**
  - sabit (0, 0.5, 1);
  - azalan (1, 0.85, 0.7);
  - α(d), d* = 0.35, κ = 8: Scheff'e göre örnek kalibrasyon, tek veri noktasına dayanıyor.
- **Dinamikler:**
  - **sign:** Eşitlikte +1, tolerans $10^{-12}\lVert W_i\rVert_1$. Kazanca kör sınır durumu.
  - **Senkron heat-bath (Glauber DEĞİL):** $T = \text{TF}\times\text{medyan}|W_0\xi_{cue,0}|$, TF ∈ {0.1, 0.2}, RNG tohumu 7 + rep, 50 adım.
- **Örneklem ve istatistik:**
  - 12 ağ (seed 42, 1–11) × 10 tekrar.
  - Δ = sıra ortalamalarının maks − min'i; %95 GA ağlar üzerinden.
  - **Net iz** = gözlenen Δ − permütasyon null ortalaması. Null: her tekrarda 6 sıra etiketi karıştırılır, ağ başına 500 permütasyon.
  - Ağ başına RM-ANOVA ve η² (null ≈ 0.10).

---

## 4. Teori (makalenin çekirdeği)

- **P1:** Hasar operatörleri yer değiştirir. Telafi yoksa sıra izi yok.
- **P2:** Satır orantılı ölçekleme, sıfır eşikli sign dinamiğinde görünmez; her α takvimi için geçerli. (Uniform kural sign'da iz bırakmaz; heat-bath'te bırakabilir.)
- **P3 (sabit küme):** Sabit $S_i$ + çarpımsal güncelleme + α = 1 ⇒ sıradan bağımsız.
- **P4 (ayrık destek):** Kolon operatörü + hasarlı kural + sabit α ⇒ Δ = 0.
  - **Sonuç:** Bu sınıfta her sıra etkisi bir α atamasına indirgenir. Azalan $\alpha_k$ takvimi, bölgeye özgü $\alpha_r$'lerin permütasyonlarına denk.
  - Bu yüzden T3a–T3b örtüşmesi bağımsız bir sınama değil, bir özdeşlik.
- **P4-gecikme (yeni):** Hasarlı kural + kolon operatörü altında, her evrenin çarpanı kendi saklanmış kaybından ve kendi sütunlarından hesaplanıyorsa, tek adımlı gecikme aynı W'yi verir.
  - **Yığma** (evre başına birden çok adım) farklı bir W verir: sıradan bağımsız, ama tek adımlıyla aynı değil.
  - **Seçici kuralda** gecikme izi değiştiriyor.
- **Durum fonksiyonu notu:** Hafızasız telafi (Horn 1993 tipi) iz bırakmaz.
- **İz için gerekli (ama yeterli olmayan) koşullar:**
  - (a) evreye bağlı α;
  - (b) evreye özgü, örtüşen ölçekleme kümesi;
  - (c) çarpımsal olmayan güncelleme;
  - (d) durum bağımlı hasar.
- **Ölçek değişmezliği:** $d_i/s_i$ aynı satırın L1 toplamlarının oranı. Bu yüzden yapısal iz yükten (K) bağımsız: göreli fark her K/N'de 0.219. Bu bir bulgu değil, yapının beklenen sonucu.
- **Kümülatif hedefte P4 indirgemesi gösterilmedi.** Çarpanlar geçmişe bağlı.

---

## 5. Deneylerin özeti ve ana sayılar

| Deney | Ne | Ana sonuç | Belge |
|---|---|---|---|
| exp1 | Çekirdek kod; kural × operatör × hücre | İlk sinyaller. Freeze hatası düzeltildi (exp1_v4). | `exp1_sonuclar_v1.md` |
| exp2 | Heat-bath dinamiği, uniform kural | Uniform kuralın HB'deki izi küçük | `exp2_sonuclar_v1.md` |
| exp3 | M1–M5 (heterojen cs) | M5: gürültü alanla ölçeklenince telafi faydası kayboluyor, iz değişmiyor (0.074). **Yalnız heterojen kurulumda geçerli.** | `exp3_sonuclar_v1.md` |
| exp4 | Ön kayıtlı SNR testleri (heterojen) | 4/4 doğrulandı; analitik ve ölçülen SNR arasında Spearman ρ = 0.996. Heterojen cs geri çağırma için suboptimal (hasarsız homojen 0.989, heterojen 0.970). | `exp4_onkayit_v1.md`, `exp4_sonuclar_v1.md` |
| exp5 | **Ana tablo, homojen kurulum, ön kayıtlı** | 2 analitik kontrol + 6 ampirik ölçüt geçti, 1 replikasyon tuttu. Net iz: hasarlı ≈ 0.01–0.04 (K/N = 0.12), seçici ≈ 0.08–0.19. Sign'da telafi işe yaramıyor (0.620 / 0.630), HB'de yarıyor (0.24 → 0.48). | `exp5_sonuclar_v5.md` |
| exp6 | **Ön kayıtlı taramalar** (Maia'nın grafiği, çarpan, yük, eşit boyut, TF) | Analitik kontroller (D1) geçti; K1/K2 tuttu; **N1–N6 hepsi doğrulandı.** | `exp6_onkayit_v1.md`, `exp6_sonuclar_v3.md` |

**exp6'nın ana sayıları:**
- **F3b (değişim):**
  - ᾱ = 0.70 ailesinde ε 0 → 0.30 için net iz: sign 0 → 0.041, HB 0.1 0 → 0.037, HB 0.2 0 → 0.030.
  - Her ailede ve her dinamikte ρ = 1.
- **F3a (miktar):**
  - Hasarlı sabit α kuralında iz düz sıfır.
  - Seçici kuralda e 0 → 1 için iz: sign 0 → 0.178, HB 0.1 0 → 0.129, HB 0.2 0 → 0.078.
- **S1 (zayıflatma çarpanı 0.3 → 1.0):**
  - Seçici kuralın izi 0.19 → 0.04 (sign); hasarlı azalan takvimin izi 0.017 → 0.006.
  - Sıralama (seçici > hasarlı) her çarpanda korunuyor (≥ 11/12 ağ).
  - Çarpan 0 dejenere: W = 0.
- **S6 (yük):**
  - Yapısal iz her yükte aynı. Geri çağırmada yalnız ağ işlevsel sınırına itildiğinde görünüyor.
  - Bu ilişki her dinamiğin içinde telafisiz overlap ile monoton; dinamikler arasında değil. Keşifsel.
  - K/N = 0.05'te iz ≈ 0.
- **S7 (eşit boyut):** Seçici kuralın tutarlı en iyi sırası kayboluyor (12/12'den en fazla 4/12'ye). Ağa özgü küçük bir iz kalıyor (0.018–0.028).
- **F5 (TF):** Telafi faydası TF = 0'da (sign) −0.009, TF = 0.1'de +0.233 (en yüksek), TF = 0.3'te +0.159.
- **S5:** Gecikmeli seçici kuralın izi sign'da aynı, HB'de daha küçük.
- **S2:** α(d) izi d*'ye duyarlı; sign'da 0.035–0.083, monoton değil.

---

## 6. Ön kayıt ve zaman damgası kayıtları

Push saatleri GitHub Activity API'den (sunucu zaman damgası) alındı.

| Ne | Commit | Push (TSİ) |
|---|---|---|
| Model dondurma + exp5 ön kaydı v2 | `6993c78` | 28 Kasım 21:29:04 |
| exp5 ilk sonuçları | `8d165a6` | 28 Kasım 22:20:20 |
| exp6 ön kaydı v1 | `6d1a70e` | 29 Kasım 16:39:35 |
| exp6 kodu | `64b1eac` | ön kayıttan sonra, sonuçlardan önce |
| exp6 sonuçları v1 → v3 | `3f31c69` → `db8b4b6` | — |

- Koşuların push'tan sonra başladığı yazarın beyanı; sunucuda kaydı yok.
- OSF/Zenodo'ya ayrıca yüklemek zorunlu değil. Final release Zenodo'da yeni bir sürüm olacak.

---

## 7. Alınan kararlar (kronolojik)

- [x] **L8 yenilik taraması kapandı.** Doğrudan rakip bulunmadı. En yakın komşular: Saeedghalati & Abbassian 2015, Sajid 2020/2021, Bachmann 2020, Tegnitsap 2026, Menezes & Monteiro 2011, ROSE 2026. Yenilik cümlesi: "We are not aware of a study that permutes the order of regional damage at matched final damage…"
- [x] **Makale teori önce kurulacak.** Ana katkı P1–P4 sınıflandırması ve iz bırakan/bırakmayan koşulların haritası. Mesaj "sıra önemli" değil, "sıra yalnız şu koşullarda ve şu kadar önemli".
- [x] **Model donduruldu.** Ana kurulum homojen cs. Heterojen cs ve SNR ilkesi ayrı bir koşullu bölümde. Öğrenmeden doğan heterojenlik gelecek çalışma.
- [x] **Heat-bath, sign ile en az eşit ağırlıkta ana sonuç.** Sign, P2 ve P4'ün kesin olduğu "kazanca kör sınır durumu".
- [x] **Her yeni koşu ön kayıtlı.** Tahminler ve hüküm aralıkları koşudan önce ayrı bir commit'te push'lanıyor. Sonuç dosyası üç türü ayrı sayıyor: analitik kontrol, kod tutarlılığı/replikasyon, yeni tahmin.
- [x] **Net iz raporlanıyor** (gözlenen − permütasyon null'ı). Ham Δ tek başına raporlanmıyor.
- [x] **α(d) ana bulgu değil,** bir kalibrasyon örneği; d*'ye duyarlı.
- [x] **M5 yalnız koşullu heterojen bölümde.** Homojen kurulumda sınanmadı.
- [x] **"Bifurkasyon" kelimesi kullanılmayacak.**
- [x] **Yük bulgusunun çerçevesi:** "Sıra her yükte yapısal iz bırakır; iz, hasar ağı işlevsel sınırına ittiğinde geri çağırmada görünür hale gelir." Bilişsel rezerv benzetmesi en fazla bir cümle.
- [x] **Yeni repo açılmayacak.** Mevcut repoda: `preregistration` dalı `main`'e birleştirilecek, eski v3 dosyaları `legacy/` klasörüne taşınacak, README yeniden yazılacak, yeni GitHub release açılacak ve Zenodo'da yeni sürüm oluşacak.
- [x] **Weber'in nöron başına FAS rejim operatörü yapılmayacak.** Model değişikliği olurdu; gelecek çalışmaya bırakıldı.
- [x] **Yorulma paraleli tartışmada bir paragraf.** "Aynı soru yapısı, aynı tür cevap" diye yazılacak, eşdeğerlik iddiası yok. P1 ↔ Miner kuralı (doğrusal birikimde sıra önemsiz); sıra izi ↔ doğrusal olmayan birikim ve yük geçmişi.

---

## 8. Makale çerçevesi (taslak)

1. **Giriş:** Braak evrelemesi, sıra sorusu. Weber, Maia & Kutz 2017 çizgisi.
2. **Model:** Bölüm 3. Hasar = sinaps kaybı (Scheff) + FAS vekili zayıflatma (Weber s. 5, yansıma). Telafi sınıfları.
3. **Teori:** P1–P4, P4-gecikme, durum fonksiyonu notu, koşullar (a)–(d), ölçek değişmezliği. İspatlar tam olacak.
4. **Sonuçlar:**
   - (i) Analitik kontroller makine hassasiyetinde (ön kayıtlı).
   - (ii) Homojen kurulumda net iz: kapasiteye yakın yükte küçük, tamamen atama etkisi.
   - (iii) Miktar ve değişim (F3; Maia'nın sorusu).
   - (iv) Seçici kural: büyük iz, bölge boyutundan geliyor (S7).
   - (v) Dinamik ve telafi faydası (F5).
   - (vi) Sağlamlık: çarpan, yük, $p_{del}$.
5. **Koşullu bölüm:** Heterojen cs ve SNR ilkesi (exp3, exp4, M5).
6. **Tartışma:**
   - İşlevsel görünürlük (mekanizması sınanmadı).
   - Biyolojik sınırlar.
   - Yorulma paraleli.
   - Gelecek çalışma.
7. **Ek:** Ön kayıt kaydı, bütün tablolar, kod ve DOI.

**Makaleye geçerken düzeltilecek küçük ifadeler:**
- [ ] exp5'teki "net ≈ 0.01–0.04"e yük sınırını ekle: "kapasiteye yakın yükte (K/N = 0.12)".
- [ ] exp6 §4.4 başlığı → "fayda TF'nin bir iç noktasında en büyük (N6)".
- [ ] Seçici kuralın izini tek bant olarak verme; çarpana bağlı aralık ver.
- [ ] İşlevsel görünürlüğün mekanizmasını "sınanmadı" diye yaz.
- [ ] T4 (SNR) eşleştirilmiş farklar ayrışmıyor: yalnız ortalamada tutuyor.

---

## 9. Figürler (tamamlandı)

**Kod ve çıktılar:**
- Kod: `analysis/figures_v9.py`. Tek betik bütün figürleri üretiyor ve otomatik denetimden geçiriyor.
- Çıktılar: `figures/` (PDF, EPS, TIFF 600 dpi, PNG 300 dpi).
- Denetim raporları: `figures/figure_checks.txt` ve `figures/figur_denetim_paketi_v1–v4.md`.
- Son commit: `d0399c9`.

**Ana figürler:**
- **Fig1:** Model şeması, kodla çizildi (Teoman'ın onayıyla).
- **Fig3:** Telafi miktarı ve evreler arası değişim; Maia'nın sorusunun cevabı.
- **Fig4:** Net iz, null kavramı; $p_{del}$ 0.42 ve 0.29.
- **Fig5:** Telafi faydası ve TF ilişkisi.
- **Fig6:** En iyi sıra ısı haritası; keşifsel, P4 özdeşliği.

**Ek figürler:**
- **S1:** Zayıflatma çarpanı.
- **S2:** α(d) için d*.
- **S6:** Yük; iki panel. Keşifsel görünürlük paneli çıkarıldı, metinde anlatılacak.
- **S7:** Eşit boyut.
- **S hedef:** Kümülatif hedefin d* ekseni.
- F2 (sınıflandırma tablosu) bir figür değil, LaTeX tablosu olacak.

**Dergi kuralları** (Springer / Biological Cybernetics):
- Panel harfleri küçük (`PANEL_CASE`; Neural Computation'ın kuralı bilinmiyor).
- Yazılar ≥ 8 pt.
- Genişlik 84 ya da 174 mm.
- Fontlar gömülü, tek aile (Liberation Sans = Arial ölçüsü).
- RGB renk; renk + işaretçi birlikte kullanılıyor; kontrast ≥ 4.5:1.
- Figür içinde başlık yok, açıklamalar altyazıda.

**Renk anlamları:** Bir figür içinde ve figürler arasında tek anlam.
- Dinamikler: sign siyah, HB 0.1 mavi `#0072B2`, HB 0.2 yeşil `#007A5A`.
- Kurallar: hasarlı koyu gri `#555555`, seçici `#B34F00`, kümülatif hedef `#A8558A`.

**Otomatik denetim** (her koşuda, figür kaydedilmeden önce):
- **Anahtarlı değer kontrolü:** Her çizilen nokta, kendi (hücre, dinamik, parametre) anahtarının bağımsız kaynaktaki değeriyle karşılaştırılıyor.
- **Görsel kodlama:** Konum, kenar ve dolgu rengi, işaretçi şekli, çizgi tipi, panel başlıkları, satır etiketleri, hata çubukları, bütün lejant girdileri, S7a çubukları, Fig6 hücreleri ve S6 tavan halkaları.
- **Biçim:** Font, boyut, PDF fontları, kontrast, yazı/veri çakışması.

Negatif testlerde 19/19 bozma yakalandı. Denetçi otomatik denetimi kapattı (1 Aralık 2026).

**Negatif test kuralı (yeni):** Bozuk kodla üretilen figür sağlam figürden farklı değilse test geçersiz sayılır. Ayrıca bozulacak satır dosyada tam bir kez geçmeli; denetim kodu, figür kodundaki tabloları metin olarak aynen kopyalamamalı.

**Kalan:**
- [x] Teoman PDF'leri %100 boyutta inceledi (1 Aralık). Bulgular: x ekseninin 0'dan önce başlaması bilinçli (sıfırdaki noktalar tam görünsün diye); Fig4'ün yüksekliği 72 mm'ye çıkarıldı.
- [ ] Taslak yazılınca: her figürü altyazısı ve metinle birlikte oku.
- [ ] Altyazı cümleleri `figur_denetim_paketi_v3.md` §2'de; makaleye taşınacak.

## 10. Açık işler (sıralı)

- [x] Figürler (bölüm 9).
- [ ] Makale iskeleti, sonra bölüm bölüm yazım. Önce teori bölümü: P1–P4'ün temiz ispatları.
- [ ] Yöntem, sonuçlar, tartışma.
- [ ] Repo toparlama: dal birleştirme, `legacy/`, README, release, Zenodo yeni sürüm.
- [ ] Preprint (arXiv q-bio.NC ya da bioRxiv; karar verilmedi).
- [ ] Maia'ya mail: geçersiz iddiaların düzeltilmesi, üç önerisine madde madde cevap, preprint linki.
- [ ] Dergi: Neural Computation ya da Biological Cybernetics.

**İsteğe bağlı (yapılmazsa sınır olarak yazılacak):**
- [ ] M5'in homojen kurulumda tekrarı (ön kayıtlı).
- [ ] Görünürlük için ön kayıtlı test: "dinamik başına, net iz telafisiz overlap ile monoton azalır."
- [ ] K1'in HB kısmının ağ başına kesin kontrolü.

---

## 11. Gelecek çalışma (bu makalede yok)

- Öğrenmeden doğan heterojenlik: seyrek desenler, kovaryans kuralı, eşikli dinamik.
- Weber'in nöron başına FAS rejim dağılımı operatörü.
- Yığma ve zamana bağlı α ile telafi.
- **Devam makalesi fikri:** Hasar + onarım operatörleri için genel bir sıra teorisi; nöral ağlar ve onarımlı yorulma (dinlenme süreleri, kendini onaran malzemeler, bakım takvimi) örnekleri. Henüz yalnız fikir. **Yenilik taraması yapılmadı.** Bu makale çıkmadan başlanmayacak. Teoman'ın fracture/fatigue çizgisiyle örtüşüyor; yüksek lisans araştırma planında anlatılabilir.

---

## 12. Dosya ve repo haritası

**Repo:** `github.com/teomandinckurt/degradation-order-memory` (public). Çalışma dalı: `preregistration`. `main` = v3 kodu (f74ccc7).
- `preregistration/`:
  - `model_dondurma_ve_onkayit_v2.md` (exp5 ön kaydı)
  - `exp6_onkayit_v1.md`
  - `figur_plani_ve_onkayit_taslak_v2.md`
- `analysis/`:
  - **Çekirdek kod:** `exp1_v4.py` (hasar ve telafi), `exp2_v1.py` (`order_W`, `ret_hb`).
  - **Koşu script'leri:** `exp5_v1.py`, `exp5_null_v1.py`, `exp5_null_v2.py`, `exp6_v1.py` (run/analyze).
  - **Denetim script'leri:** `audit_snr_v1.py`, `audit_exp6_v1.py`.
  - **Ham çıktılar:** `exp5_p042_raw.txt`, `exp5_p029_raw.txt`, `exp5_nulls_raw.txt`, `exp5_nulls_unif_raw.txt`, `exp6_raw.jsonl`, `exp6_analiz_raw.txt`.
  - **Sonuç dosyaları:** `exp5_sonuclar_v1–v5.md`, `exp6_sonuclar_v1–v3.md`.

**Proje belgeleri (claude.ai "alzheimer" projesi):**
- L8 taraması v1–v4
- exp1–exp6 sonuç dosyaları
- ön kayıtlar
- figür planları
- bu dosya

**Literatür PDF'leri:** Projede.
- Weber, Maia & Kutz 2017: Front. Neurosci. 11:623, doi:10.3389/fnins.2017.00623.
- Calderone ve ark. 2024: IJMS 25:11708, doi:10.3390/ijms252111708.
- Diğerleri: Scheff, Wang 2021, Braak 1991, Hasselmo, Ruppin & Reggia, vb.

**Yerel çalışma klasörü** (oturuma özgü; kalıcı değil): `/home/claude/exp1/`, `/home/claude/degradation-order-memory/`.
