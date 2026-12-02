# exp3: Mekanizma testi ve AUDIT_EXP2 maddeleri, v1

**Tarih:** 28 Kasım 2026

**Kod:** `exp3_v1.py`. Çekirdek `exp1_v4.py`, heat-bath `exp2_v1.py` içinden içe aktarılıyor.

**Koşu:** `python exp3_v1.py 12 10 M1,M2,M3,M4,M5`. 12 ağ × 10 tekrar; ± değerleri ağlar üzerinden %95 GA. Bu dosyadaki bütün sayılar bu tek koşudan.

**Kurulum:** Kolon bazlı operatör, $p_{del}=0.42$, zayıflatma 0.5, hasarlı-bölme kuralı (aksi belirtilmedikçe). Eşitlik kuralı "+1". Heat-bath senkron.

---

## M3. Hasarsız referans (12 ağ)

| Dinamik | overlap |
|---|---|
| sign | 0.969 ± 0.015 (sd) |
| heat-bath TF=0.1 | 0.929 ± 0.020 |
| heat-bath TF=0.2 | 0.854 ± 0.033 |

(Önceki raporlardaki "≈0.98" değeri tek ağdan alınmıştı. 12 ağ ortalaması 0.969.)

## M1. Mekanizma: aynı toplam telafi, farklı bölgesel dağılım

**Tasarım.** P4 gereği nihai matris yalnız bölge→α atamasına bağlı. Bu yüzden sıralar yerine doğrudan atamalar koşturuldu. Her atama, **aynı doku düzeyi etkin α'ya sahip dengeli** bir atamayla (üç bölgeye aynı α*) aynı ağ, maske ve ipucuyla eşleştirildi. Etkin α tek bir α için doğrusal olduğundan α* = atamanın etkin α'sı.

Tablolarda Δ = atama − dengeli; "<0" sütunu farkın negatif çıktığı ağ sayısını veriyor.

| Atama (R1, R2, R3) | Etkin α | sign Δ ± GA | <0 | HB 0.1 Δ ± GA | <0 | HB 0.2 Δ ± GA | <0 |
|---|---|---|---|---|---|---|---|
| (1, .85, .70) | 0.825 | **−0.061 ± 0.008** | 12/12 | −0.038 ± 0.009 | 12/12 | −0.018 ± 0.005 | 12/12 |
| (.85, 1, .70) | 0.848 | −0.045 ± 0.009 | 12/12 | −0.028 ± 0.005 | 12/12 | −0.013 ± 0.006 | 11/12 |
| (1, .70, .85) | 0.827 | −0.033 ± 0.010 | 12/12 | −0.022 ± 0.007 | 12/12 | −0.012 ± 0.006 | 11/12 |
| (.70, 1, .85) | 0.873 | +0.005 ± 0.010 | 5/12 | +0.006 ± 0.007 | 5/12 | +0.006 ± 0.005 | 3/12 |
| (.85, .70, 1) | 0.852 | +0.018 ± 0.009 | 2/12 | +0.011 ± 0.006 | 1/12 | +0.004 ± 0.004 | 4/12 |
| (.70, .85, 1) | 0.875 | **+0.049 ± 0.008** | 0/12 | **+0.032 ± 0.007** | 0/12 | +0.017 ± 0.006 | 0/12 |

**Okuma.**

1. **Saf "dengesizlik" açıklaması yanlış.** Bu açıklamayı denetçi önermişti; ben de sign dinamiği için benimsemiştim. Dengesiz atamaların yarısı dengeli olandan **daha iyi** çıkıyor. En iyisi R1'e en az, R3'e en çok telafi veren (.70, .85, 1) ataması: dengeliden +0.049 (sign) ve +0.032 (HB 0.1), 12 ağın hiçbirinde negatif değil.
2. **Belirleyici olan telafinin hangi bölgeye gittiği.** Telafi R1'e kaydırıldıkça sonuç kötüleşiyor, R3'e kaydırıldıkça iyileşiyor. Bu örüntü üç dinamikte de aynı yönde; büyüklüğü sıcaklıkla azalıyor.
3. **D ayrıştırmasıyla birlikte:** Hasarlı kuralda etki, bağlantı ölçekleme heterojenliğine bağlı (homojen cs'de etki çöküyor; exp1 ve exp2). R1'in bağlantı katsayıları en büyük olanlar (cs: R1R1 2.0, R1R2 1.8, R1R3 1.2). Makul bir açıklama şu: güçlü bağlantılı küçük bir bölgenin hayatta kalan girdilerini büyütmek, alanlarda o bölgenin payını aşırı artırıyor. **Bu açıklama test edilmedi.** "Yalnız R1'e telafi" ve "yalnız R3'e telafi" hücreleri ile cs'yi yalnız R1 için değiştiren bir hücre gerekiyor.
4. **Sıra etkisine bağlantı:** En iyi sıra R3→R2→R1, azalan takvimde (.70, .85, 1) atamasına; en kötü sıra R1→R2→R3 ise (1, .85, .70) atamasına karşılık geliyor. Yani sıra izi, **"telafi kapasitesinin, telafiden en çok/en az yarar gören bölgelere dağılımı"** olarak okunmalı.
5. **Telafinin R1'e verilmesi mutlak olarak da zararlı olabilir.** Sign dinamiğinde (1, .85, .70) atamasının overlap'i (0.419) telafisiz ağınkinden (0.488) düşük. Heat-bath'te bu karşılaştırma yapılmadı.

## M2. Uniform kural: satır kazancı yayılımı

Uniform kuralda sıra yalnız satır kazançlarını $c_i(\pi)$ değiştiriyor (P3). Kolon bazlı operatörde bu kazançların sıralar arası göreli yayılımı:

| Takvim | ağ medyanlarının ortalaması | maksimum |
|---|---|---|
| azalan α_k | %5.3 | %8.9 |
| sabit α=0.5 | %2.4 | %4.5 |

Denetçinin "≈%1'in altında" tahmini iki fazlı operatörden geliyordu; kolon bazlı operatörde fark daha büyük. Buna rağmen heat-bath'teki iz küçük (Δ ≤ 0.02).

**Yorum (doğrulanmadı):** Satır başına %5'lik bir kazanç farkı, alanın işaretini değil yalnız gürültüye oranını değiştiriyor. Etkisi de yalnız eşiğe yakın nöronlarda görülüyor. "Fark küçük olduğu için iz küçük" açıklaması bu yüzden eksik. "Kazanç farkı yalnız gürültüye göre alan oranını değiştirir, bunun geri çağırma üzerindeki etkisi ikinci derecedendir" demek daha doğru.

## M4. Heat-bath: seçici kural, boyut/bağlantı ayrıştırması

| Kurulum | TF=0.1 Δ ± GA | η² | p<.05 | TF=0.2 Δ ± GA | η² | p<.05 |
|---|---|---|---|---|---|---|
| orijinal | 0.203 ± 0.020 | 0.94 | 12/12 | 0.122 ± 0.016 | 0.89 | 12/12 |
| eşit boyut + heterojen cs | **0.056 ± 0.016** | 0.48 | 9/12 | **0.035 ± 0.010** | 0.37 | 10/12 |
| orijinal boyut + homojen cs | 0.190 ± 0.022 | 0.93 | 12/12 | 0.118 ± 0.018 | 0.86 | 12/12 |

Sign dinamiğindeki örüntü aynen tekrarlanıyor. **Seçici kuralın izini bölge boyutu taşıyor; hasarlı kuralın izini bağlantı heterojenliği taşıyor.** İki kural farklı mekanizmalarla çalışıyor ve bu ayrışma iki dinamikte de tutarlı.

## M5. Gürültü ağın kendi alanıyla ölçeklenirse (T ∝ medyan|h|, TF=0.1)

| Hücre | overlap | Δ ± GA | η² | p<.05 |
|---|---|---|---|---|
| telafi yok | 0.374 | 0 | 0 | 0/12 |
| hasarlı sabit α=1 | 0.372 | 0 | 0 | 0/12 |
| hasarlı azalan α_k | 0.364 | 0.074 ± 0.012 | 0.76 | 12/12 |

- Denetçinin öngörüsü doğrulandı: gürültü alanla birlikte ölçeklenince **telafinin işlevsel faydası kayboluyor** (0.374 → 0.372).
- Sıra izi ise **aynen duruyor** (0.074; sabit T'deki değer de 0.074).
- **Sonuç:** Telafinin *işe yaraması* sabit gürültü varsayımına bağlı. Sıra *izi* bu varsayıma bağlı değil.

---

## Denetçinin yorum düzeltmeleri (AUDIT_EXP2 bulgu 1–4): makaleye girecek ifadeler

1. **P2 ve uniform kural:**
   > "Uniform kuralda sıra yalnız satır kazançlarını değiştirir (P3). Sıfır eşikli sign dinamiği bu farkı görmez (P2). Kazanca duyarlı dinamik görür; kolon bazlı operatörde kazanç farkı %2–9 olmasına rağmen iz küçüktür (Δ ≤ 0.02)."

   "P2 heat-bath'te yaklaşık geçerli" ifadesi kaldırılacak.
2. **Global telafi:**
   > "Hafızasız global telafi (Horn 1993, Bachmann 2020'nin global varyantı) her dinamikte tam sıfır sıra izi bırakır (durum fonksiyonu notu). Artımlı global telafi, kazanca duyarlı dinamikte küçük ve koşula bağlı bir iz bırakır (Δ ≤ 0.02; bazı koşullarda 12/12 ağda anlamlı)."
3. **Methods:**
   > "Gürültü düzeyi sabit tutulur; bu dinamikte telafinin işlevi, azalan sinaptik girdiyi sabit gürültüye karşı geri kazanmaktır. Gürültü alanla ölçeklendiğinde bu işlev kaybolur, sıra izi değişmez (M5)."
4. **İzin kaynağı kurala göre ayrı yazılacak:**
   > "Hasarlı kuralda iz, telafi kapasitesinin bölgelere dağılımından gelir ve bağlantı heterojenliğine bağlıdır (M1, D). Seçici kuralda iz, örtüşen destekler üzerinden bloklar arası doğrudan etkileşimden gelir ve bölge boyutuna bağlıdır (M4, D)."

## Güncellenen bulgular

- **Mekanizma (hasarlı kural):** Belirleyici olan dengesizlik değil, telafinin hangi bölgeye gittiği. Güçlü bağlantılı R1'e telafi vermek sonucu kötüleştiriyor, R3'e vermek iyileştiriyor. Sıra izi bu farkın sonucu. Daha önce "dengesizlik" diye adlandırdığımız ve hem benim hem denetçinin benimsediği açıklama düzeltildi.
- **Sağlamlık:** Sıra izi gürültü varsayımından bağımsız (M5). Telafinin işlevsel faydası bu varsayıma bağlı.

## Açık noktalar

- [ ] "Yalnız R1'e telafi" ve "yalnız R3'e telafi" hücreleri, sign ve heat-bath: telafinin bölgeye göre mutlak değeri.
- [ ] cs'yi yalnız R1 için homojenleştiren hücre: M1'deki örüntü kayboluyor mu?
- [ ] Önceki raporlardaki "hasarsız ≈0.98" ifadesi 0.969 olarak düzeltilecek.
