# exp4: Ön kayıtlı SNR tahminlerinin testi — sonuçlar v1

**Tarih:** 28 Kasım 2026

**Ön kayıt:** `exp4_onkayit_v1.md`. Koşudan önce yazıldı ve projeye kaydedildi. Aşağıdaki tahminler o dosyadan değiştirilmeden alındı.

**Kod:** `exp4_v1.py`. Çekirdek `exp1_v4.py` ve `exp2_v1.py`'den, analitik SNR denetçinin `audit_snr_v1.py` dosyasından geliyor. Hepsi aynı klasörde.

**Koşu:** `python exp4_v1.py 12 10`. 12 ağ × 10 tekrar; ± değerleri ağlar üzerinden %95 GA. Kolon bazlı operatör, $p=0.42$, zayıflatma 0.5, hasarlı kural, eşitlik kuralı "+1".

## Sonuç özeti

| Hipotez | Tahmin | Durum |
|---|---|---|
| H1 | Tek bölgeye tam telafi, telafisiz ağdan kötü; sıra R3 > R2 > R1 | **Doğrulandı**, bir istisnayla: R2 ile R1 ayırt edilemedi (belirsiz) |
| H2 | Eşleşmiş Δ sırası: SNR-en iyi > M1-en iyi > 0 > SNR-en kötü | **Doğrulandı** |
| H3 | Kısmi, R3'e eğik telafi hem telafisizi hem tam telafiyi geçer (sign) | **Doğrulandı**: telafinin sign dinamiğinde yardım ettiği ilk durum |
| H4 | Analitik SNR ile ölçülen SNR arasında Spearman ≥ 0.8 | **Doğrulandı**: ρ = 0.996 |
| Keşifsel (HB) | Eşleşmiş Δ sırası korunur | Korundu (TF=0.1 ve 0.2) |

---

## H1. Tek bölgeye tam telafi (sign dinamiği)

| Atama (R1, R2, R3) | Etkin α | Analitik SNR | overlap | Telafisize göre ± GA | >0 olan ağ |
|---|---|---|---|---|---|
| telafi yok | 0 | 261.9 | 0.488 | 0 | — |
| hepsi α=1 | 1.000 | 261.9 | 0.480 | −0.008 ± 0.004 | 0/12 |
| yalnız R3 | 0.393 | 247.0 | 0.335 | −0.153 ± 0.026 | 0/12 |
| yalnız R2 | 0.380 | 206.3 | 0.268 | −0.220 ± 0.022 | 0/12 |
| yalnız R1 | 0.228 | 144.1 | 0.266 | −0.222 ± 0.024 | 0/12 |

- **Doğrulananlar:**
  - Üç tek-bölge telafisi de telafisiz ağdan kötü, 12/12 ağda.
  - Yalnız R3 bunların en az zararlısı.
  - "Hepsi α=1 ≈ telafi yok" tahmini tutuyor; küçük ve tutarlı bir kayıp var (−0.008).
- **Belirsiz:** R2 ile R1 arasındaki fark 0.002. Model R1'i çok daha kötü öngörüyordu (SNR 144'e karşı 206). Sıranın yönü tutuyor ama büyüklüğü tutmuyor.
- **Not:** Analitik SNR çok düşük değerlerde (yalnız R1) muhtemelen gerçek geri çağırma kaybının üzerinde bir kayıp öngörüyor. Geri çağırma, belli bir SNR'nin altında doyuma ulaşıyor gibi görünüyor. Bu bir yorum, test edilmedi.

## H2. Eşit etkin α'da dağılım (atama − eşleşmiş dengeli)

| Atama | sign Δ ± GA | <0 | HB 0.1 Δ ± GA | <0 | HB 0.2 Δ ± GA | <0 |
|---|---|---|---|---|---|---|
| SNR-en iyi (.5, .9, 1) | **+0.056 ± 0.014** | 0/12 | +0.039 ± 0.012 | 0/12 | +0.021 ± 0.009 | 1/12 |
| M1-en iyi (.7, .85, 1) | +0.049 ± 0.008 | 0/12 | +0.032 ± 0.007 | 0/12 | +0.017 ± 0.006 | 0/12 |
| SNR-en kötü (1, 1, .6) | **−0.090 ± 0.012** | 12/12 | −0.056 ± 0.009 | 12/12 | −0.025 ± 0.006 | 12/12 |

- Tahmin edilen sıra üç dinamikte de birebir tutuyor.
- SNR-en iyi atama, M1'in en iyisinden ortalamada daha iyi. Ancak GA'lar örtüşüyor; "anlamlı olarak daha iyi" diyemeyiz. Ön kayıttaki çürütme ölçütü ("anlamlı olarak kötü çıkarsa") karşılanmadı.
- SNR-en kötü atamayı daha önce hiç koşturmamıştık. Model öngördü ve şimdiye kadar test edilen en zararlı eşit-α dağılımı çıktı.

## H3. Kısmi, R3'e eğik telafi (.1, .3, .5)

| Dinamik | overlap | telafi yok | hepsi α=1 | Telafisize göre ± GA |
|---|---|---|---|---|
| **sign** | **0.554** | 0.488 | 0.480 | **+0.066 ± 0.016 (12/12)** |
| HB 0.1 | 0.334 | 0.233 | 0.373 | +0.101 ± 0.015 |
| HB 0.2 | 0.226 | 0.162 | 0.297 | +0.065 ± 0.009 |

- **Sign dinamiğinde doğrulandı.** Telafinin bu dinamikte geri çağırmayı iyileştirdiği ilk durum bu. Toplam telafi miktarı az (etkin α=0.33), ama doğru bölgelere dağılmış.
- **Heat-bath'te tam telafi daha iyi.** Bu tahmin edilmemişti. Heat-bath'te telafinin genel bir kazanç etkisi var, ve bu etki toplam miktara bağlı. Dağılım etkisi (H2) heat-bath'te de geçerli, ama miktar etkisinin üstüne ekleniyor.

## H4. Model doğrulaması

İlk adım alanında ölçülen SNR (satır başına, desenler üzerinden ortalama ve standart sapma) ile analitik SNR arasındaki ilişki, dokuz atama üzerinden: **Spearman ρ = 0.996** (p = 1.5e-8). Mutlak ölçek farklı (analitik ≈ 50 × ölçülen), çünkü normalizasyonlar farklı. Sıralama neredeyse birebir aynı.

---

## Yorum ve makaleye etkisi

1. **SNR ilkesi, önceden yazılmış dört tahminin dördünde doğrulandı.** Telafinin yardım mı zarar mı ettiğini toplam miktar değil, telafinin bölgeler arasındaki dağılımı belirliyor. Dağılımın değeri de bağlantı ölçekleme matrisinden önceden hesaplanabiliyor.
2. **Sign dinamiğinde "telafi işe yaramıyor" sonucu düzeltilmeli.** Doğrusu şu: *eşit* telafi sign dinamiğinde etkisiz; *doğru dağılmış* kısmi telafi yardım ediyor (H3).
3. **Hasarlı kuralda sıra izi = telafi kapasitesinin SNR açısından iyi ya da kötü bölgelere atanması.** En iyi sıra bağlantı matrisine bağlı; denetçinin bulgu 4'ü de bunu söylüyordu. Makalenin iddiası şöyle olmalı: "Hangi sıranın en iyi olduğu, bağlantı gücü dağılımından önceden hesaplanabilir. Bu hesap ön kayıtlı testlerle doğrulandı."
4. **Sınırlar.**
   - SNR modeli M1 sonuçları görüldükten sonra kuruldu. Ön kayıtlı testler modeli M1'in dışındaki atamalarda doğruluyor, ama modelin biçimi M1'e bakılarak seçildi.
   - Model, ortalama alan ve ilk adım yaklaşımına dayanıyor. Tek bir yükte (K/N=0.12) ve tek bir cs matrisinde test edildi.
   - R2–R1 farkının büyüklüğünü yanlış öngörüyor.

## Açık noktalar

- [ ] SNR ilkesinin başka bir cs matrisinde, örneğin rastgele çekilmiş heterojen bir matriste, ön kayıtla test edilmesi. Bu, "parametre seçimine bağlı değil" iddiası için gerekli.
- [ ] Farklı yüklerde (K/N = 0.05) tekrar.
- [ ] Heat-bath için miktar + dağılım etkilerini birleştiren bir model; şu an yalnız dağılım kısmı modellenmiş.
- [ ] Seçici kuralın mekanizması. Destekler örtüştüğü için bu basit model ona uygulanamıyor.
