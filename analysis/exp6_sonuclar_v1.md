# exp6 sonuçları v1 — ön kayıtlı taramalar

**Tarih:** 29 Kasım 2026

**Ön kayıt:** `preregistration/exp6_onkayit_v1.md`, commit `6d1a70e`. Push 2026-11-29T13:39:35Z (16:39:35 TSİ); kaynak GitHub Activity API.

**Kod:** `analysis/exp6_v1.py`, commit `64b1eac`. Ön kayıttan sonra, sonuçlardan önce commit'lendi.

**Koşu:** `python exp6_v1.py run 2`, ardından `analyze`. 85 iş; her iş 12 ağ × 10 tekrar; permütasyon null'ı ağ başına 500.

**Ham çıktılar:** `exp6_raw.jsonl` (iş ve ağ başına bütün sayılar) ve `exp6_analiz_raw.txt` (analiz çıktısının tamamı).

**Notasyon:**
- Net iz = gözlenen Δ − null ortalaması.
- ± değerleri ağlar üzerinden %95 GA.
- Dinamikler: sign, HB 0.1, HB 0.2.

---

## 1. Özet

Sonuçlar üç türe ayrıldı:

| Tür | Madde | Sonuç |
|---|---|---|
| Analitik kontrol | D1 (a)–(d): 30 + 1 + 2 + 2 matris özdeşliği | **geçti**; en büyük fark 2.5·10⁻¹⁶ |
| Kod tutarlılığı | K1: exp5 noktaları | geçti, **basılı hassasiyette** (|fark| ≤ 4.7·10⁻⁵; not 1.1) |
| Replikasyon | K2: TF 0.1 ve 0.2 faydası | tuttu (|fark| ≤ 1.5·10⁻⁵) |
| Yeni tahmin | N1: değişimle monotonluk | **doğrulandı** (6/6, hepsinde ρ = 1) |
| Yeni tahmin | N2: seçici kuralda miktarla monotonluk | **doğrulandı** (3/3, ρ = 1) |
| Yeni tahmin | N3: zayıflatma çarpanı, seçici > hasarlı | **doğrulandı** (en düşük 11/12) |
| Yeni tahmin | N4: yük | **doğrulandı**, sınırda: 9 kombinasyonun 3'ü tavan; tam 6 değerlendirildi (not 4.2) |
| Yeni tahmin | N5: eşit boyut, seçici kural | **doğrulandı**: birincil ve ikincil ölçüt; ikincilde pay dar (not 4.3) |
| Yeni tahmin | N6: telafi faydasının TF'ye bağlılığı | **doğrulandı** |

Altı yeni tahminin altısı da ön kayıttaki biçimiyle doğrulandı. Ancak bu sonuçların arkasında üç önemli bulgu var; bölüm 4'te. En önemlisi: **hasarlı kuralın sıra izi yüke çok duyarlı.** Kapasiteden uzakta neredeyse yok oluyor.

---

## 2. Analitik kontroller ve kod tutarlılığı

### D1: analitik kontroller
Bütün işlerde sıralar arasındaki maksimum matris farkı < 1e-12 çıktı. Ölçülen en büyük fark 2.5·10⁻¹⁶. Kontrol edilen durumlar:
- **D1a:** Hasarlı kural + sabit α. α ∈ {0, 0.25, 0.5, 0.75, 1}, zayıflatma çarpanı ∈ {0.3, 0.5, 0.7, 1.0}, K ∈ {25, 40}; toplam 30 iş.
- **D1b:** Seçici kural, α = 0.
- **D1c:** Takvimde ε = 0, iki ailede de.
- **D1d (gecikme):** Gecikmeli ve gecikmesiz matrisler arasındaki fark ≤ 2.5·10⁻¹⁶; hem sabit α'da hem azalan takvimde.
  - Azalan takvimde sıralar arası fark 0.041. Bu beklenen sonuç: takvim sıra izi bırakıyor, ama gecikme bu izi değiştirmiyor.
  - **Sonuç:** P4-gecikme önermesi sayısal olarak doğrulandı.

Matrisler özdeş olduğu için, her dinamikte Δ = 0 tam olarak sağlanıyor. HB'de de aynı RNG tohumu kullanılıyor.

### K1 ve K2: kod tutarlılığı
- **Not 1.1 (ön kayıttan sapma):** Ön kayıt "< 1e-12 farkla eşit" diyordu. Ancak exp5 çıktıları 4 ondalıkla basılmış. Bu yüzden karşılaştırma ancak basılı hassasiyette yapılabildi; bütün farklar ≤ 4.7·10⁻⁵ çıktı.
  - Aynı fonksiyon (`exp2_v1.order_W`) ve aynı tohumlar kullanıldığı için gerçek eşitlik bekleniyor, ama bu dosyada < 1e-12 düzeyinde gösterilmedi.
  - Kesin kontrol için exp5'in ağ başına değerleri yeniden üretilebilir.

---

## 3. Yeni tahminler: sayılar

### N1: F3b, sabit ᾱ'da değişim (net iz; ε küçükten büyüğe)

| Aile | sign | HB 0.1 | HB 0.2 |
|---|---|---|---|
| A, ᾱ = 0.85; ε = 0, .05, .10, .15 | 0, .006, .008, .012 | 0, .002, .005, .011 | 0, .002, .007, .011 |
| B, ᾱ = 0.70; ε = 0, .05, …, .30 | 0, .004, .009, .014, .024, .036, .041 | 0, .002, .006, .013, .020, .029, .037 | 0, .004, .008, .013, .019, .025, .030 |

- Toplam telafi sabit tutulduğunda (ortalama α değişmiyor), iz yalnız evreler arası farkla büyüyor. Her ailede ve her dinamikte ilişki tam monoton.
- Bu, Maia'nın "telafi şiddeti" sorusuna verilecek en doğrudan cevap. Hasarlı kuralda izi belirleyen telafinin **miktarı** değil, evreden evreye **değişimi**. Miktar etkisini sabit α satırları gösteriyor: orada iz her α'da tam sıfır (D1a).

### N2: F3a, seçici kural (e, net iz)

| α | e | sign | HB 0.1 | HB 0.2 |
|---|---|---|---|---|
| 0 | 0 | 0 | 0 | 0 |
| 0.25 | 0.17 | .041 | .008 | .008 |
| 0.5 | 0.39 | .104 | .052 | .013 |
| 0.75 | 0.66 | .154 | .094 | .039 |
| 1 | 1.00 | .178 | .129 | .078 |

Seçici kuralda iz telafi miktarıyla monoton artıyor.

**F3a için iki panelin okuması:**
- Hasarlı sabit α kuralı her e'de düz sıfır.
- Seçici kural e ile birlikte yükseliyor.
- Kümülatif hedefte e, tanımı gereği ≈ 0.74'te sabit kalıyor; bu yüzden ortak e ekseninde tek bir sütun olarak görünecek (bölüm 5).

### N3: S1, zayıflatma çarpanı (net iz)

| Çarpan | Seçici, sign / HB 0.1 / HB 0.2 | Hasarlı azalan, aynı sırayla | Seçici > hasarlı |
|---|---|---|---|
| 0.3 | .192 / .135 / .084 | .017 / .013 / .014 | 12, 12, 12 |
| 0.5 | .178 / .129 / .078 | .012 / .011 / .011 | 12, 12, 12 |
| 0.7 | .121 / .098 / .057 | .011 / .007 / .011 | 12, 12, 12 |
| 1.0 (yalnız silinme) | .041 / .035 / .021 | .006 / .006 / .005 | 12, 12, 11 |

### N4: S6, yük

| K/N | Telafisiz overlap, sign / HB 0.1 / HB 0.2 | Seçici net | Hasarlı azalan net |
|---|---|---|---|
| 0.05 | **0.999 / 0.984 (tavan)** / 0.461 | .002 / .003 / .006 | .000 / .000 / .001 |
| 0.08 | **0.987 (tavan)** / 0.812 / 0.192 | .065 / .123 / .196 | .001 / .003 / .011 |
| 0.12 | 0.630 / 0.244 / 0.158 | .178 / .129 / .078 | .012 / .011 / .011 |

Değerlendirilen 6 kombinasyonun hepsinde seçici kuralın izi hasarlı kuralınkinden büyük, 12/12 ağda.

### N5: S7, eşit bölge boyutu (167, 167, 166), seçici α = 1

| Dinamik | En sık en iyi sıra | Net iz | Null'ı aşan ağ |
|---|---|---|---|
| sign | R2→R3→R1 ve R3→R1→R2, 3'er | .028 ± .014 | 8/12 |
| HB 0.1 | R2→R3→R1, 4 | .022 ± .010 | 9/12 |
| HB 0.2 | R3→R2→R1, 3 | .018 ± .008 | 9/12 |

### N6: F5, telafi faydası (hasarlı α = 1 eksi telafisiz)

| TF | 0 (sign) | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 |
|---|---|---|---|---|---|---|
| Fayda | −.009 ± .006 | +.141 | **+.233** | +.225 | +.199 | +.159 |
| >0 olan ağ | 2/12 | 12/12 | 12/12 | 12/12 | 12/12 | 12/12 |

---

## 4. Yorum: ön kayıttaki ölçütlerin ötesinde ne gördük

### 4.1 Seçici kuralın izinin büyüklüğü zayıflatma çarpanına çok bağlı
Çarpan 0.3'ten 1.0'a çıkınca seçici kuralın izi 0.19'dan 0.04'e düşüyor (sign). Yani:
- Sıralama (seçici > hasarlı) sağlam.
- İzin büyüklüğü ise, gerekçesi zayıf olan bu parametreye bağlı.

Makalede "seçici kural ≈ 0.08–0.19" diye tek bir bant yazılmamalı. Çarpana bağlı bir aralık verilmeli.

Hasarlı kuralın izi de çarpanla küçülüyor, ama daha yavaş (0.017 → 0.006).

### 4.2 Hasarlı kuralın izi kapasiteye yakın yükle sınırlı (en önemli bulgu)
- K/N = 0.12'de hasarlı azalan takvimin net izi ≈ 0.011–0.012.
- K/N = 0.08'de 0.001–0.011.
- K/N = 0.05'te ≈ 0.

Ağ kapasiteden uzaktaysa (tavana yakın geri çağırma), hasarlı kuralın sıra izi ortadan kalkıyor.

Bu, ön kayıttaki ölçütü etkilemedi; N4 yalnız seçici > hasarlı sıralamasını sınıyordu. Ama ana tablodaki "net ≈ 0.01–0.04" ifadesini sınırlıyor. Doğru yazım şöyle olmalı: **"kapasiteye yakın yükte (K/N = 0.12) net ≈ 0.01–0.04; daha düşük yükte bu iz kayboluyor."** Hakem "sonuç yüke bağlı mı?" diye soracaktı; cevap evet.

N4'ün kendisi de sınırda geçti. Dokuz kombinasyonun üçü tavan kuralıyla elendi ve kalan tam 6 kombinasyon, ön kayıttaki "en az 6" eşiğine denk geldi.

### 4.3 Eşit boyutta seçici kuralın tutarlı sırası kayboluyor, ama küçük bir iz kalıyor
- **Birincil ölçüt güçlü bir şekilde sağlandı.** Eşit olmayan boyutta en sık en iyi sıra 12/12 idi; eşit boyutta en fazla 4/12. Seçici kuralın tutarlı sırası bölge boyutundan geliyor.
- **İkincil ölçüt dar payla geçti.** Net iz 0.018–0.028, eşik 0.03 idi.
- Eşit boyutta da 8–9/12 ağda null'ı aşan bir iz kalıyor. Bu, denetçinin öngördüğü durum: seçici kural, ileride hasar görecek sütunları ölçeklediği için değişmeli değil. Kalan iz ağa özgü; tutarlı bir yönü yok.

### 4.4 Telafinin faydası düşük gürültüde en büyük
- Fayda TF = 0.1'de en yüksek (+0.233); TF arttıkça azalıyor.
- Sign dinamiğinde (TF = 0) fayda hafif negatif.
- F5 bu eğriyle çizilecek.
- Sign'ın "kazanca kör sınır durumu" olarak konumlanması bu eğriyle doğrudan destekleniyor.

---

## 5. Keşifsel sonuçlar (ön kayıtlı değil)

- **Kümülatif hedef, d* taraması:** net iz d* ile kabaca artıyor; sign'da 0.013'ten (d* = 0) 0.050'ye (d* = 0.3). Monoton değil: d* = 0.4'te 0.040.
  - e, d* ≤ 0.3'te ≈ 0.74'te sabit; d* = 0.4'te 0.81.
  - Yani bu kuralda iz, miktar sabitken d*'nin belirlediği geçmiş bağımlılığından geliyor.
- **S2, α(d) ve d*:** net iz 0.035–0.083 (sign), monoton değil.
  - **Doğru ifade:** "α(d) hücresinin izi d*'ye duyarlı ve kalibrasyon belirsizliği içinde 0.02–0.08 arasında değişiyor."
- **S5, gecikmeli seçici kural:**
  - sign'da iz değişmiyor (0.177 ↔ 0.178).
  - HB'de azalıyor: 0.117 ↔ 0.129 (HB 0.1), 0.051 ↔ 0.078 (HB 0.2).
  - Gecikme e'yi 0.81'e düşürüyor: telafi bir sonraki evrede hasar gören sütunlara da uygulanıyor ve bir kısmı kayboluyor.
- **S6, kümülatif hedef ve yük:** K/N = 0.05'te iz ≈ 0. K/N = 0.08'de 0.002–0.022. Hasarlı kuraldakiyle aynı desen.
- **S1-0, tam blokaj (çarpan 0):** Üç evreden sonra bütün sütunlar sıfır, yani W = 0 ve overlap ≈ 0. Durum dejenere; ne telafi ne iz tanımlı. Yalnız betimsel olarak kayıtta duruyor.

---

## 6. Makaleye etkisi

1. **Maia'nın sorusunun cevabı figürle desteklendi** (F3a + F3b):
   - hasarlı kuralda miktar etkisi sıfır;
   - iz, değişimle monoton büyüyor;
   - seçici kuralda iz miktarla büyüyor.

   Hepsi ön kayıtlı.
2. **Gecikme önermesi** (P4-gecikme) sayısal olarak doğrulandı. Maia'nın zaman ölçeği sorusuna, hasarlı kural sınıfı için kesin bir cevap.
3. **Yeni sınır:** Hasarlı kuralın izi kapasiteye yakın yükte var, düşük yükte yok. Bu ana bulgunun kapsamını daraltıyor ve makalede açıkça yazılmalı.
4. **Zayıflatma çarpanı** sıralamayı değiştirmiyor, büyüklükleri değiştiriyor. 0.5'in gerekçesi, Weber'deki yansıma tipiyle tutarlılık. Bütün aralık S1'de raporlanacak.
5. **Seçici kuralın tutarlı sırası bölge boyutundan geliyor** (S7). Bu iddia artık doğrudan sınanmış durumda.

## 7. Açık noktalar

- [ ] (İsteğe bağlı) K1'i < 1e-12 düzeyinde kesin kontrol etmek: exp5 hücrelerini ağ başına ham sayılarla yeniden üretmek.
- [ ] Ana tablo sonuç dosyasında (exp5 v5) "net ≈ 0.01–0.04" ifadesine yük sınırını eklemek: bir sonraki sürümde, ya da doğrudan makalede.
- [ ] Yük ile iz ilişkisinin mekanizması: kapasite sınırında çekici havzaları sığ, bu yüzden küçük ağırlık farkları görünür hale geliyor olabilir. **Olası açıklama, sınanmadı.**
- [ ] Figürler: F2, F3a/b, F4, F5, F6; ekte S1, S2, S5, S6, S7.
- [ ] Makale iskeleti.
