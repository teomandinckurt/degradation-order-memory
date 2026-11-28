# exp5: Ana tablo (homojen kurulum) — ön kayıt karşılaştırması, v2

**v1'e göre değişiklikler** (AUDIT_EXP5_v1):
- Permütasyon null'ı ve "Δ − null" sütunu eklendi.
- Doğrulama özeti yeniden yazıldı: analitik kontroller / ampirik ölçütler / replikasyon ayrı ayrı.
- T4 sırası eşleştirilmiş farklarla raporlandı.
- "En iyi sıra yok" iddiası düzeltildi.
- Heat-bath dinamiği ana sonuç olarak sign ile eşit ağırlığa çıkarıldı.

**Ön kayıt:** `preregistration/model_dondurma_ve_onkayit_v2.md`, commit `6993c78` (commit zamanı 2026-11-28T21:29:02+03:00). Push aynı komutta yapıldı, ana tablo koşusu ondan sonra başladı.
- Denetçi iki şeyi doğruladı: ön kayıt ayrı bir commit'te duruyor ve sonuç commit'inde (`8d165a6`) değiştirilmemiş.
- **Açık:** GitHub'ın push kaydı henüz alınmadı (Activity sayfası). Makale için ön kayıt ayrıca OSF veya Zenodo'ya yüklenecek.

**Kod:** `exp5_v1.py` (ana tablo), `exp5_null_v1.py` (permütasyon null'ı; denetçinin `audit_exp5_v1.py` dosyasının heat-bath ve p_del parametreli sürümü).
**Ham çıktılar:** `exp5_p042_raw.txt`, `exp5_p029_raw.txt`, `exp5_nulls_raw.txt`.

## 1. Ön kayıt değerlendirmesi

| Tür | Tahmin | Sonuç | Durum |
|---|---|---|---|
| Analitik kontrol | T1: hasarlı sabit α / sabit α_r, Δ < 1e-12 (iki dinamik) | Δ = 0 tam | geçti (makine hassasiyeti) |
| Analitik kontrol | T2-sign: uniform, Δ < 1e-12 | Δ = 0 tam | geçti |
| Ampirik | T2-HB: uniform, ortalama Δ ≤ 0.03 | 0.006–0.020 | geçti |
| Ampirik | T3a: 6/6 atamada ortalama Δ < 0, GA üstü ≤ +0.005 | 6/6 negatif; üst sınırlar ≤ −0.000 | geçti |
| Ampirik | T3b: 0.01 ≤ Δ ≤ 0.06 | 0.032 ± 0.010 | geçti |
| Ampirik | T3c: en sık en iyi sıra ≤ 6/12 | 6/12 | geçti (sınırda; aşağıdaki not) |
| Ampirik | T4: üç tek-bölge telafisi de telafisizden kötü; R3 > R2, R1 (ortalamalar) | −0.322 / −0.315 / −0.310; 12/12 | geçti |
| Ampirik | T6 (p = 0.29) | bütün alt ölçütler | geçti |
| Replikasyon | T5: seçici kural, 0.20–0.32, ≥ 10/12 | 0.261 ± 0.022, 12/12 | tuttu |

**Özet:** İki analitik kontrol makine hassasiyetinde geçti. Altı ampirik ölçüt ön kayıttaki biçimiyle geçti. Replikasyon tuttu.

**Ölçütlerle ilgili iki not:**
- **T4:** Ön kayıt ölçütü ortalamalar üzerindendi ve sağlandı. Ama bölgeler arası sıra istatistiksel olarak ayrışmıyor; eşleştirilmiş farklar R3 − R1 = +0.011 ± 0.021 (8/12) ve R3 − R2 = +0.004 ± 0.022 (6/12) (denetçinin koşusu). SNR modeli bölgeler arası ~%7'lik bir fark öngörüyordu; ölçülen fark gürültü içinde. SNR tek adımlık bir büyüklük ve kapasite sınırındaki çok adımlı çekici davranışını öngörmüyor.
- **T3c:** Eşik gevşekti. Tamamen rastgele bir durumda bile en sık sıranın 7/12 veya üstüne çıkma olasılığı yalnız 0.008 (beklenen maksimum ≈ 3.9). Gözlenen 6/12 şanstan daha yoğun (P ≈ 0.05). Ölçüt geçti, ama bu sonuç "tutarlı bir en iyi sıra yok" demek için kullanılamaz (bölüm 3).

## 2. Net iz: gözlenen Δ − permütasyon null'ı

Δ = maks − min tanımı gereği gürültüden pozitif bir taban alıyor. Null'ı kurmak için her tekrarda 6 sıranın etiketleri karıştırıldı; ağ başına 500 permütasyon. Değerler: net iz ± %95 GA (ağlar üzerinden). Parantez içi: null'ın %95 yüzdeliğini aşan ağ sayısı.

| Hücre | sign | HB 0.1 | HB 0.2 |
|---|---|---|---|
| **p = 0.42** | | | |
| hasarlı azalan α_k | +0.012 ± 0.008 (8/12)* | +0.011 ± 0.006 (6/12) | +0.011 ± 0.006 (9/12) |
| hasarlı α(d) (d* = 0.35) | +0.038 ± 0.014 (10/12)* | +0.035 ± 0.010 (12/12) | +0.028 ± 0.008 (12/12) |
| kümülatif hedef | +0.022 ± 0.011 (7/12)* | +0.017 ± 0.010 (6/12) | +0.015 ± 0.007 (9/12) |
| seçici α = 1 | **+0.177 ± 0.015 (12/12)*** | **+0.129 ± 0.016 (12/12)** | **+0.079 ± 0.013 (12/12)** |
| **p = 0.29** | | | |
| hasarlı azalan α_k | +0.010 ± 0.004 (9/12) | +0.013 ± 0.006 (8/12) | +0.021 ± 0.006 (11/12) |
| hasarlı α(d) | 0 (d hiç d*'yi aşmıyor) | 0 | 0 |
| kümülatif hedef | +0.007 ± 0.005 (5/12) | +0.014 ± 0.006 (8/12) | +0.014 ± 0.007 (10/12) |
| seçici α = 1 | +0.160 ± 0.015 (12/12) | +0.190 ± 0.015 (12/12) | +0.167 ± 0.017 (12/12) |

\* sign, p = 0.42 değerleri denetçinin koşusundan alındı (gözlenen Δ'lar bizim koşuyla birebir aynı); geri kalanlar bizim koşu.

**Okuma:**
- Hasarlı kuralda (biyolojik olarak en makul kural) net iz **≈ 0.01–0.04**. Küçük ama gürültü tabanının üstünde; null'ı aşan ağ sayısı çoğu hücrede 8–12/12.
- Seçici kuralın net izi **≈ 0.08–0.19**, her koşulda 12/12.
- α(d) hücresinin izi tamamen d* seçimine bağlı. p = 0.29'da d* hiç aşılmadığı için iz yok. Bu yüzden bu hücre ana bulgu olarak değil, "bir kalibrasyon örneği" olarak sunulacak.

## 3. Keşifsel: en iyi sıra yapılı ve atama etkisiyle açıklanıyor (ön kayıtlı değil)

- **v1'deki "homojen kurulumda en iyi sıra yok" iddiası yanlıştı.** Sign dinamiğinde, hasarlı azalan α_k hücresinde en iyi sıralar R2→R3→R1 (6/12) ve R1→R3→R2 (5/12). Yani 11/12 ağda R3 ortada ve α = 0.85 alıyor. Rastgele olsaydı bunun olasılığı ≈ 5·10⁻⁵; post hoc seçim için düzeltilse bile < 10⁻³. Bu desen denetçinin bulgusu.
- **Bu desen T3a ile tutarlı.** En az kötü iki atama, (0.7, 1, 0.85) ve (1, 0.7, 0.85), tam olarak bu iki sıraya karşılık geliyor. Bu, P4'ün "sıra etkisi = atama etkisi" sonucunun doğrudan bir sınaması.
- **Desen dinamiğe göre değişiyor.** Heat-bath'te R1 sonda kalıyor.
- **Doğru ifade:** En iyi sıra her dinamiğin içinde yapılı ve atama etkisiyle açıklanıyor; ama dinamikler arasında değişiyor.
- **İleride ön kayıtlı olarak sınanabilir:** bir sıranın Δ'sı, ona karşılık gelen atamanın T3a farkından tahmin edilebilir mi?

## 4. Çerçeve: sign ve heat-bath

| p = 0.42, homojen | telafisiz | hasarlı α = 1 | hasarsız |
|---|---|---|---|
| sign | 0.630 | 0.620 | 0.989 |
| HB 0.1 | 0.244 | **0.477** | 0.972 |
| HB 0.2 | 0.158 | **0.358** | 0.925 |

- **Sign dinamiğinde telafi işlevsel değil; hafifçe zararlı.** Sıfır eşikli sign dinamiği satır kazancını görmüyor. Bu yüzden sign, P2 ve P4'ün kesin olarak geçerli olduğu **kazanca kör sınır durumu** olarak sunulacak.
- **Heat-bath, sabit gürültü altında telafinin kazanç geri kazanımını görebilen dinamik.** Homeostazın biyolojik gerekçesi de bu. Bu yüzden heat-bath ana sonuçlarda sign ile en az eşit ağırlıkta yer alacak.
- **Heat-bath'te izler korunuyor.** Hasarlı kuralda net iz ≈ 0.01–0.035; seçici kuralda ≈ 0.08–0.19.
- **Heat-bath'te uniform kural küçük bir iz bırakıyor** (0.015–0.020; T2-HB sınırı içinde). Bu iz, satır kazançlarındaki sıraya bağlı farkların bu dinamikte görünür olmasından geliyor.
- **Tek bölge telafisi heat-bath'te TF = 0.2'de yardımcı** (R2 +0.025, R3 +0.032), sign'da ise zararlı. Bu, toplam telafinin kazanç etkisi.
- **M5 ile birlikte okunmalı:** Gürültü alanla birlikte ölçeklenirse telafinin faydası kayboluyor, sıra izi değişmiyor. Yani iz, telafinin faydasından bağımsız.

## 5. Makale için özet

1. **Analitik çekirdek, ön kayıtlı olarak makine hassasiyetinde tuttu.** Sıra izi bırakmayan telafi sınıfları: P1–P4 ve sign dinamiğinde P2.
2. **Biyolojik olarak en makul kurulumda** (kolon bazlı hasar + hasarlı bölme telafisi, homojen ağ) sıra izi küçük (net ≈ 0.01–0.04) ve tamamen α'nın bölgelere atanmasından geliyor. Hangi sıranın en iyi olduğu dinamiğe bağlı.
3. **Büyük ve tutarlı iz yalnız seçici kuralda çıkıyor** (net ≈ 0.08–0.19). Bu iz bölge boyutundan geliyor, ama kuralın biyolojik dayanağı zayıf.
4. **Ana mesaj "sıra önemli" değil.** Doğrusu: "sıra yalnız şu koşullarda ve şu kadar önemli." Katkı, iz bırakan ve bırakmayan koşulların haritası.

## Açık noktalar

- [ ] GitHub push kaydını al (Activity sayfası, ekran görüntüsü).
- [ ] Ön kaydı OSF veya Zenodo'ya yükle.
- [ ] Makale iskeleti.
