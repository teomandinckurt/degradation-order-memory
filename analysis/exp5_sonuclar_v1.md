# exp5: Ana tablo (homojen kurulum) — ön kayıt karşılaştırması, v1

**Ön kayıt:** `preregistration/model_dondurma_ve_onkayit_v2.md`, commit `6993c78ff78d3c8f01ebb8601e1269f4e7111ed0` (2026-11-28T21:29:02+03:00), koşudan önce push edildi.
**Kod:** `exp5_v1.py` (çekirdek `exp1_v4.py`, heat-bath `exp2_v1.py`). Koşular: `python exp5_v1.py 12 10 0.42` ve `... 0.29`. 12 ağ × 10 tekrar; ± = ağlar üzerinden %95 GA. Ham çıktılar: `exp5_p042_raw.txt`, `exp5_p029_raw.txt`.
**Koşu sırasında kod değişikliği:** Yok. (Yalnız `exp2_v1.py`'nin çıktı biçimine Δ'nın maksimumunu bilimsel gösterimle yazan bir alan eklendi; hesap değişmedi. Bu ekleme koşudan önce yapıldı.)

## Ön kayıt sonuçları ($p_{del}=0.42$)

| Tahmin | Ölçüt | Sonuç | Durum |
|---|---|---|---|
| T1 | Hasarlı sabit α (0, .5, 1) ve sabit α_r: her ağda Δ < 1e-12, iki dinamikte | Δ = 0 (tam), 12/12, sign + HB 0.1 + HB 0.2 | **Doğrulandı** |
| T2 | Uniform (α=.5, azalan): sign Δ < 1e-12; HB ortalama Δ ≤ 0.03 | sign 0; HB: 0.008, 0.015 (TF .1); 0.006, 0.020 (TF .2) | **Doğrulandı** |
| T3a | Altı eşleşmiş atamada ortalama Δ < 0 ve GA üst sınırı ≤ +0.005 (sign) | Altısı da negatif (−0.008 … −0.025); üst sınırlar −0.016 … −0.000 | **Doğrulandı** |
| T3b | Hasarlı azalan α_k, sign: 0.01 ≤ Δ ≤ 0.06 | 0.032 ± 0.010 | **Doğrulandı** |
| T3c | En sık en iyi sıra ≤ 6/12 | R2→R3→R1, 6/12 (sınırda) | **Doğrulandı** |
| T4 | Tek bölge α=1: üçü de telafisizden kötü (GA üst < 0); R3 > R2 ve R3 > R1 | −0.322 (R1), −0.315 (R2), −0.310 (R3); üst sınırlar < −0.28; 12/12 | **Doğrulandı** (sıra tutuyor, ama farklar çok küçük; SNR modelinin öngördüğü büyüklükte değil) |
| T5 (replikasyon) | Seçici α=1, sign: 0.20 ≤ Δ ≤ 0.32; ≥10/12 anlamlı; en iyi R3→R2→R1 | 0.261 ± 0.022; 12/12; R3→R2→R1 | **Doğrulandı** |

## T6 ($p_{del}=0.29$)

| Alt ölçüt | Sonuç | Durum |
|---|---|---|
| T1 ve T2 (sign) | Δ = 0 | Doğrulandı |
| T3a: en az 5/6 atamada ortalama Δ < 0 | 6/6 negatif (−0.002 … −0.015) | Doğrulandı |
| T4: üçü de telafisizden kötü; yalnız R3 en az zararlı | −0.337, −0.345, −0.312 | Doğrulandı |
| T5: Δ > 0.10, ≥10/12 | 0.241 ± 0.022, 12/12 | Doğrulandı |

**Özet: Ön kaydedilen 7 tahminin (T1–T6) hepsi doğrulandı.** T3c sınırda (6/12). T4'te sıra tutuyor ama SNR modeli büyüklükleri yine abartıyor.

## Ana tablo (homojen, $p=0.42$)

| Hücre | sign Δ ± GA (p<.05) | HB 0.1 Δ (p<.05) | HB 0.2 Δ (p<.05) |
|---|---|---|---|
| hasarlı sabit α / sabit α_r | 0 | 0 | 0 |
| hasarlı azalan α_k | 0.032 ± 0.010 (6/12) | 0.026 ± 0.006 (6/12) | 0.024 ± 0.008 (10/12) |
| hasarlı örnek takvim α(d) | 0.069 ± 0.019 (11/12) | 0.063 ± 0.015 (12/12) | 0.050 ± 0.012 (12/12) |
| kümülatif hedef (kırpmalı) | 0.049 ± 0.016 (8/12) | 0.038 ± 0.014 (6/12) | 0.031 ± 0.009 (9/12) |
| uniform azalan α_k | 0 | 0.015 ± 0.003 (7/12) | 0.020 ± 0.003 (12/12) |
| **seçici α=1** | **0.261 ± 0.022 (12/12)** | 0.190 ± 0.022 (12/12) | 0.118 ± 0.018 (12/12) |

**Overlap referansları:**
- Hasarsız: 0.989 (sign), 0.972 (HB 0.1), 0.925 (HB 0.2).
- Telafisiz: 0.630, 0.244, 0.158.
- Hasarlı α=1: 0.620, 0.477, 0.358.

## Ön kayıt dışı gözlemler (keşifsel; tahmin değil)

1. **Homojen ağda en iyi sıra tutarsız.** Hasarlı kuralda en sık en iyi sıra R2→R3→R1 ve R3→R2→R1 arasında değişiyor; bu, dinamiğe ve takvime bağlı. Homojen kurulumda "en iyi sıra" diye sabit bir şey yok.
2. **Örnek takvim α(d), $p=0.29$'da Δ = 0 veriyor.** Kümülatif $d$ hiçbir zaman $d^*=0.35$'i geçmiyor, dolayısıyla α her evrede 1 kalıyor ve P4 gereği iz oluşmuyor. Beklenen bir sonuç: iz, telafi kapasitesi gerçekten düştüğünde ortaya çıkıyor.
3. **Heat-bath'te tek bölgeye telafi**, TF=0.2'de R2 ve R3 için telafisizden *iyi* (+0.025, +0.032). Bu, toplam miktarın kazanç etkisi; sign'da tersi geçerli. Dinamiğe bağlı bir sonuç, ön kayıtta yoktu.
4. **Sign dinamiğinde, homojen ağda da eşit telafi hafifçe zararlı** (0.630 → 0.620). Heat-bath'te belirgin şekilde yardımcı.

## Makale için sonuç

- **Biyolojik olarak en makul kombinasyonda** (kolon bazlı hasar + hasarlı bölme, homojen ağ), sıra izi **küçük** ve yalnız telafi kapasitesi bölgeler arasında değiştiğinde ortaya çıkıyor (Δ ≈ 0.02–0.07). Bu iz tutarlı bir "en iyi sıra" vermiyor.
- **Büyük ve tutarlı iz** yalnız seçici kuralda var (bölge boyutu; Δ ≈ 0.12–0.26). Bu kuralın biyolojik dayanağı zayıf.
- **İz bırakmayan sınıflar** (P1–P4, P2'nin sign dinamiğindeki görünmezliği) ön kayıtlı olarak, makine hassasiyetinde doğrulandı.

## Açık noktalar

- [ ] Denetçi incelemesi (kullanım hakkı yenilenince).
- [ ] Makale yazımı.
