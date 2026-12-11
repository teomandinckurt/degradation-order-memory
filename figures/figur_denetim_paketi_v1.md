# Figür denetim paketi v1 (denetçi için)

**Tarih:** 1 Aralık 2026

**Repo:** `teomandinckurt/degradation-order-memory`, dal `preregistration`, commit `e061f70`.
- Kod: `analysis/figures_v6.py`
- Çıktılar: `figures/` (her figür için PDF, EPS, TIFF 600 dpi, PNG 300 dpi)
- Otomatik denetim raporu: `figures/figure_checks.txt`

**Çalıştırma:**
```
python figures_v6.py <analysis klasörü> <çıktı klasörü>
```
Denetimlerden biri başarısız olursa betik çıkış kodu 1 ile biter.

Colab notu: Liberation fontu yüklü değilse önce şu iki komut:
```
apt-get install fonts-liberation
rm -rf ~/.cache/matplotlib
```

**Bu paket neden var:** Figürler birkaç tur düzeltmeden geçti. Düzeltilen hataların hepsi görsel türdendi (çakışan yazılar, 8 pt altı font, iki anlamlı renkler, tutarsız işaretler) ve çoğunu Teoman yakaladı, ben değil. Bu yüzden güveni benim göz kontrolüme değil, otomatik denetime ve senin bağımsız incelemene dayandırmak istiyoruz. Aşağıda her kararın gerekçesi, otomatik denetimin neyi ölçtüğü ve neyi **ölçmediği** yazıyor. Senden istenenler bölüm 6'da.

---

## 1. Dergi kuralları ve kaynakları

| Kural | Kaynak | Uygulama |
|---|---|---|
| Panel harfleri küçük harf (a, b, c) | Springer, Biological Cybernetics rehberi | `PANEL_CASE = 'lower'`; tek satırla değiştirilebilir. **Neural Computation'ın rehberine erişilemedi**, gönderim öncesi kontrol edilecek. |
| Yazı 8–12 pt, figür içinde boyut farkı az | Springer | Bütün metin ≥ 8 pt, panel harfleri 10 pt. Otomatik denetleniyor. |
| Genişlik: tek sütun 84 mm, tam sayfa 174 mm | Springer | Figürler tam bu boyutta üretiliyor; kenar kırpma yok. Denetleniyor. |
| Vektör format EPS tercih edilir, fontlar gömülü | Springer; NC LaTeX şablonu | PDF + EPS; `pdf.fonttype = 42`. Gömme durumu `pdffonts` ile denetleniyor. |
| Raster: çizgi ≥ 1200 dpi, karma ≥ 600, fotoğraf ≥ 300 | Springer | TIFF 600 dpi (yedek). Asıl dosyalar vektör. |
| Renkler RGB; renge ek olarak desen veya işaretçi; yazı kontrastı ≥ 4.5:1 | Springer erişilebilirlik bölümü | Her seri renk + işaretçi şekli + (gerekirse) dolu/boş + çizgi tipi ile ayrılıyor. Kontrast kodla ölçülüyor. |
| Figür içinde başlık ya da açıklama yok | Springer | Açıklamalar altyazıya taşındı. Panel üst etiketleri (ör. "sign") eksen tanımı olarak kaldı. |
| Renk körlüğüne uygun palet | Wong 2011, Nature Methods (Okabe–Ito) | Okabe–Ito tonları, kontrast için koyulaştırılmış hali |
| Gökkuşağı skala yok; büyüklük tek tonlu, algısal olarak düzgün skala | Crameri ve ark. 2020, Nature Communications | Fig6: beyazdan koyu griye tek tonlu skala |
| Renkler anlamlı ve tutarlı; varsayılan ayarlara güvenilmez; mesaj öne çıkar | Rougier ve ark. 2014, PLoS Comput Biol | Bölüm 2 |

## 2. Renk ve işaret şeması (her rengin tek anlamı)

| Anlam | Renk (hex) | Beyaz zeminde kontrast | İşaretçi |
|---|---|---|---|
| sign dinamiği | siyah `#000000` | 21 | daire |
| heat-bath, TF = 0.1 | mavi `#0072B2` | 5.2 | kare |
| heat-bath, TF = 0.2 | yeşil `#007A5A` (Okabe `#009E73` koyulaştırıldı; orijinali 3.4) | 5.3 | üçgen |
| hasarlı kural | siyah | 21 | sabit α: boş daire + kesikli çizgi; değişen α: dolu |
| seçici kural | turuncu-kırmızı `#B34F00` (orijinal `#D55E00`, 3.9) | 5.2 | kare |
| kümülatif hedef | mor `#A8558A` (orijinal `#CC79A7`, 3.1) | 4.9 | üçgen |
| analitik sıfır (P4) | siyah kesikli çizgi | — | — |
| referans çizgileri | gri `#999999` (yazı için kullanılmıyor) | — | — |
| Fig1 bölgeler | gri tonları (boyut zaten bilgi taşıyor) | — | — |
| Fig1 telafi edilen sütun | sarı `#F0E442` (yalnız dolgu) | — | — |

**Bir figürde hem dinamikler hem kurallar varsa** (S6): dinamik renkle, kural panel ya da çizgi tipiyle ayrılıyor. Aynı figürde bir renk iki anlam taşımıyor.

**Çakışmayı neden önemsedik:** Önceki sürümde mavi üç ayrı anlam taşıyordu (HB 0.1, kümülatif hedef, telafi), mor da iki (ε aileleri ve R3). Ayrıca Fig3'ün alt sırası (hasarlı kural, değişen α) mor çizilmişti, üst sırada aynı kural siyahtı. Bu, okuyucuya iki farklı kural varmış izlenimi veriyordu.

## 3. Figürler: içerik, veri kaynağı, tasarım kararları

| Figür | İçerik | Veri kaynağı | Karar ve gerekçe |
|---|---|---|---|
| **Fig1** (174 × 62) | a: üç bölge, boyutlar n ile orantılı. b: bir evre; W sütunları üzerinde hasar (taralı) ve iki telafi kuralı (sarı). c: protokol. | Şema, veri yok | Kodla çizildi (Teoman'ın onayıyla). Bölgeler gri, çünkü renkler başka figürlerde anlam taşıyor. |
| **Fig3** (174 × 108) | a–c: telafi miktarı e → net iz. Hasarlı sabit α = 0 (P4), seçici kural büyüyor. d–f: sabit $\bar\alpha$'da ε → net iz (iki aile). Sütunlar dinamik. | exp6 (F3a, F3b, D1a) | Telafi şiddeti sorusunun figürü. Kümülatif hedef bu figürden çıkarıldı: e tanımı gereği ≈ 0.74'te sabit, noktalar üst üste biniyordu. Ayrı bir ek figüre taşındı. |
| **Fig4** (174 × 62) | a: "net iz" kavramı, 12 ağda gözlenen Δ ve null (ortalama → %95). b, c: dört hücre × üç dinamikte net iz ± GA; $p_{del}$ 0.42 ve 0.29. | b: exp6 ağ başına. c: `exp5_nulls_raw.txt` özet. a: `exp6_raw.jsonl`. | Dinamik lejantı figürün üstünde, çünkü panel içine konduğunda veriyle çakıştı. |
| **Fig5** (84 × 55) | TF → telafi faydası; TF = 0 sign dinamiği. | exp6 F5 | Noktalar çizgiyle bağlı: T → 0 limitinde heat-bath sign'a yakınsıyor. |
| **Fig6** (84 × 62) | 6 sıra × 3 dinamik ısı haritası, en iyi sıra kaç ağda. Her sıranın yanında karşılık gelen (α_R1, α_R2, α_R3) ataması. | exp6 F3b ab0.85 e0.15 (exp5 T3b ile birebir) | Atamanın yazılması P4 özdeşliğini görünür kılıyor. Gri skala: başka bir anlamla çakışmıyor, baskıda bozulmuyor. Keşifsel. |
| **S1** (174 × 55) | Zayıflatma çarpanı → net iz; üç kural, üç dinamik panel. | exp6 S1 | Lejant panel c'de, çünkü b'de seçici kuralın hata çubuğuyla çakıştı. |
| **S2** (84 × 55) | α(d) için d* → net iz | exp6 S2 | Keşifsel |
| **S6** (174 × 58) | a: seçici kural, yük → net iz. b: hasarlı azalan α_k, yük → net iz. Gri halka = tavan (telafisiz overlap ≥ 0.98). | exp6 S6 | Ayrı ölçekler: tek eksende hasarlı kuralın izi görünmüyordu. **Keşifsel görünürlük paneli (telafisiz overlap → iz) çıkarıldı.** Dokuz nokta sıkışıyor, etiketler çakışıyordu; bulgu da zayıf (dinamikler arasında tutarsız). Metinde sayılarıyla anlatılacak. |
| **S7** (174 × 55) | a: en iyi sıra sayıları, 75/175/250 ile eşit boyut. b: seçici kuralın net izi, iki boyut düzeninde. | exp6 S7 + F3a | — |
| **S kümülatif hedef** (84 × 58) | d* → net iz | exp6 F3a target | Keşifsel |

## 4. Otomatik denetim (`figures_v6.py`, `check_fig`, `check_counts`, `check_pdfs`)

| # | Ne ölçüyor | Nasıl | Neden |
|---|---|---|---|
| 1 | Çizilen her sayı bağımsız bir analiz çıktısında var mı | Her figürün işaretçili çizgilerindeki değerler (Fig4'te x, diğerlerinde y) okunup, o figüre atanmış kaynak bölümlerindeki sayılarla karşılaştırılıyor; tolerans 5.1·10⁻⁵ (kaynaklar 4 ondalık). Kaynaklar: `exp6_analiz_raw.txt` (`exp6_v1.analyze`, figür kodundan ayrı bir kod yolu), `exp5_nulls_raw.txt`, `exp6_raw.jsonl`. | Figür kodunun yanlış hücreyi, yanlış dinamiği ya da yanlış sütunu çizmesini yakalamak |
| 1b | En iyi sıra sayıları | Fig6 ve S7a sayıları, exp5 ana tablo çıktısındaki "en iyi (ilk 2)" sütunuyla (exp5 kodu, ayrı yol) ve exp6 analizindeki N5 tablosuyla karşılaştırılıyor | Isı haritası ve çubuklar çizgi değil, 1. madde bunları kapsamıyor |
| 2a | Yazı–yazı çakışması | Görünen her metin öğesinin ekran kutusu (tik etiketleri, eksen yazıları, başlıklar, lejant, notlar); kesişim > 1 px. Çizim alanı dışındaki gizli tikler hariç. | Önceki hataların çoğu bu türdendi |
| 2b | Yazı ya da lejant ↔ veri çakışması | Panel içi yazı ve lejant kutuları; işaretçiler (yarıçap dahil), çizgi parçaları ve hata çubuğu parçalarıyla kesişim. Referans çizgileri (axhline/axvline) hariç. | Lejantın veriyi örtmesi Teoman'ın yakaladığı hataydı |
| 3 | Font ≥ 8 pt | Bütün metin öğeleri | Springer kuralı |
| 4 | Boyut | Figür 84 ya da 174 mm genişlikte mi | Springer kuralı |
| 5 | PDF fontları | `pdffonts`: tek aile (LiberationSans) ve hepsi gömülü | Springer kuralı. Liberation Sans, Arial ile birebir aynı ölçülerde. |
| 6 | Kontrast | Bütün renkler için WCAG oranı ≥ 4.5:1; altında kalan renk varsa betik başlamaz | Springer kuralı |

**Sonuç:** 0 sorun. 198 çizilen değer kaynakla eşleşti. En iyi sıra sayıları üç ayrı kaynakla tutuyor. Font, boyut ve gömme koşulları sağlanıyor.

**Denetim bu sürümde üç gerçek çakışma yakaladı ve bunlar düzeltildi:**
- Fig4a lejantı en üstteki null çubuğuna değiyordu.
- Fig4b dinamik lejantı α(d) hata çubuğuna değiyordu.
- S1b lejantı seçici kuralın hata çubuğuna değiyordu.

Üçü de gözle bakarken fark edilmemişti.

**Negatif test (denetimin gerçekten hata yakaladığının kanıtı):** Kasıtlı olarak bozuk bir figür üretildi:
- kaynakta olmayan bir sayı (0.2999),
- veri noktasının üstüne yazı,
- 6 pt yazı,
- üst üste iki yazı.

Denetim dördünü de yakaladı. Ayrıca, 6 pt yazının bir tik etiketiyle çakıştığını da raporladı.

## 5. Denetimin ölçmediği şeyler (bilinen sınırlar)

- **Kaynak bağımsızlığı her figürde aynı değil:**
  - Fig4c ve Fig4a'nın sayıları, figür kodunun okuduğu dosyanın kendisiyle karşılaştırılıyor (`exp5_nulls_raw.txt`, `exp6_raw.jsonl`). Bu yalnız "dosyadaki sayı doğru çizildi" demek, bağımsız bir doğrulama değil.
  - Diğer figürlerde kaynak, ayrı bir kod yolunun (`exp6_v1.analyze`) çıktısı.
- **Sayı denetimi bir "üyelik" testi:** Çizilen değer kaynak bölümünde *herhangi bir* sayıyla eşleşiyorsa geçiyor. Aynı bölümde tesadüfen aynı 4 ondalıklı başka bir sayı varsa yanlış bir değer de geçebilir. Bu risk, her figür yalnız ilgili bölümle karşılaştırılarak azaltıldı, ama sıfır değil.
- **Kapsam dışında kalanlar:**
  - x değerleri (e, ε, TF, K/N, d*); Fig4 hariç.
  - Çubuk yükseklikleri; S7a yalnız 1b ile.
  - Isı haritası hücreleri; yalnız ilk 2 sıra 1b ile.
- **Çakışma denetimi:**
  - Çubuklar (S7a) ve yamalar (Fig1) "veri" sayılmıyor.
  - Fig1 ve Fig6'da yazı kasıtlı olarak şekillerin içinde olduğu için yalnız yazı–yazı çakışması denetleniyor.
- **Hiç ölçülmeyenler:** Estetik, okunabilirlik, anlam doğruluğu. Örneğin Fig1'in modeli doğru anlatıp anlatmadığı ya da bir figürün mesajı doğru taşıyıp taşımadığı.
- **Panel harfi:** Neural Computation'ın panel harfi kuralı bilinmiyor.

## 6. Denetçiden istenenler

- [ ] **Bağımsız tekrar:** `figures_v6.py`'yi repodan koş. `figure_checks.txt`'te 0 sorun ve çıkış kodu 0 çıkıyor mu?
- [ ] **Sayı kontrolü (bağımsız, örneklem):** Her figürden en az bir değeri kendin, ham `exp6_raw.jsonl`'dan hesapla ve figürle karşılaştır. Fig4c'yi özellikle kontrol et (bölüm 5'teki birinci sınır).
- [ ] **Bilimsel doğruluk:**
  - Fig1, modeli doğru anlatıyor mu? Kolon operatörü, iki kural, protokol.
  - Fig3'te hasarlı sabit α'nın "tam 0" çizgisi, P4 ile D1a'nın gösterdiği şeyle birebir mi?
  - Fig6'daki atama etiketleri doğru mu? Azalan takvim (1, 0.85, 0.7) evre sırasıyla bölgelere dağıtılıyor.
- [ ] **Dergi kuralları:** Bölüm 1'deki tabloda eksik ya da yanlış yorumlanmış bir kural var mı?
- [ ] **Renk şeması:** Bölüm 2'de bir anlam çakışması kaldı mı?
- [ ] **Çıkarılan panel:** S6'daki keşifsel görünürlük panelini çıkarma kararı doğru mu, yoksa bu bulgu bir figürü hak ediyor mu?
- [ ] **Okunabilirlik:** PDF'leri gerçek boyutta (%100) aç. Okunmayan ya da kalabalık bir şey var mı?
- [ ] **Denetimin sınırları:** Bölüm 5'teki sınırlardan kapatılması gereken var mı? Örneğin x değerlerinin de kaynakla karşılaştırılması.

**Önizleme:** `figures/figs_main_v6_onizleme.png` ve `figures/figs_supp_v6_onizleme.png`. Asıl inceleme PDF'ler üzerinden yapılmalı.

---

**Kaynaklar:**
- Biological Cybernetics, Submission guidelines (Springer): https://link.springer.com/journal/422/submission-guidelines
- Neural Computation LaTeX şablonu: https://cnl.salk.edu/Media/NC/NC_Template-B.pdf
- Wong B. (2011). Points of view: Color blindness. *Nature Methods* 8:441.
- Crameri F., Shephard G.E., Heron P.J. (2020). The misuse of colour in science communication. *Nature Communications* 11:5444. https://pmc.ncbi.nlm.nih.gov/articles/PMC7595127
- Rougier N.P., Droettboom M., Bourne P.E. (2014). Ten simple rules for better figures. *PLoS Comput Biol* 10(9):e1003833. https://pmc.ncbi.nlm.nih.gov/articles/PMC4161295
