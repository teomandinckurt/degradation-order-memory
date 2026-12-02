# İlk deney: sonuçlar (exp1), v1

**Tarih:** 28 Kasım 2026
**Kod:** `exp1_v3.py`. Ana hücreler, kontroller ve kalibre hücre tek dosyada. Buradaki sayıları üreten koşular `exp1_v1.py`, `exp1_v2.py` ve kalibre hücre betiğiyle yapıldı. Bu üçünün çekirdeği aynı; `exp1_v3.py` hepsini birleştiriyor. `exp1_v3.py` iki ağla duman testinden geçti; 12 ağla baştan **koşturulmadı**.

## Kurulum

- **Model:** N=500, K=60. Bölgeler R1=75, R2=175, R3=250. Heterojen bağlantı ölçeklemesi cs (v3'teki gibi).
- **Dinamik:** Senkron sign dinamiği, en fazla 50 iterasyon, ipucu gürültüsü %10. Ölçüt kosinüs overlap.
- **Eşitlik kuralı:** $|h_i| \le 10^{-12}\lVert W_i\rVert_1$ ise eşitlik sayılıyor. Ana koşuda **"+1"** varyantı kullanıldı (eşitlikte +1). A bölümünde **"durumu koru"** varyantı da koşturuldu.
- **Operatör (kolon bazlı, FAS):** Evre $r$'de $W_{:,r} \leftarrow 0.5\cdot W_{:,r}$, ardından $r$ sütunlarındaki girdiler $p_{del}$ olasılıkla siliniyor. Varsayılan $p_{del}=0.42$ (Scheff, lamina III).
- **Telafi (hasarlı bölme kuralı):** Yalnız $r$ sütunları ölçekleniyor:
$$f_i = 1+\alpha\,\frac{b_i-a_i}{s_i}$$
  Burada $b$ evre öncesi satır L1'i, $a$ hasar sonrası satır L1'i, $s$ ise $r$ bloğunun L1'i.
- **Açık tanımı:** Açık (deficit), silme ve zayıflatmadan gelen toplam L1 kaybı. Yani kural FAS tipi işlevsel zayıflamayı da telafi ediyor. Bu bir model varsayımı: telafi sinaps kaybına değil, toplam girdi kaybına tepki veriyor. C bölümünde açığın yalnız silmeden hesaplandığı varyant da var.
- **İstatistik:** 12 ağ (seed 42, 1–11), her ağda 10 ipucu/maske tekrarı. Δ, ağ başına en iyi ve en kötü sıra ortalamalarının farkı. ± değerleri ağlar üzerinden %95 GA (t, df=11). η², ağ başına RM-ANOVA kısmi η²'sinin ortalaması; null beklentisi ≈ 0.10.
- **Gösterim:** Δ = 0 olan satırlarda en iyi/en kötü sıra anlamsız, "—" ile gösterildi.

---

## 1. Ana hücreler ($p_{del}=0.42$, eşitlik "+1")

| Hücre | overlap | Δ ± %95 GA | Δ [min, maks] | η² | En iyi sıra | En kötü sıra | Etkin α (doku) |
|---|---|---|---|---|---|---|---|
| telafi yok (α=0) | 0.488 | **0** | — | 0 | — | — | 0 |
| sabit α=1 | 0.480 | **0** | — | 0 | — | — | 1.00 |
| sabit α=0.5 | 0.486 | **0** | — | 0 | — | — | 0.50 |
| bölgeye özgü α_r (1, .85, .70), sabit | 0.419 | **0** | — | 0 | — | — | 0.83 |
| azalan α_k (1, .85, .70) | 0.469 | 0.110 ± 0.013 | [0.078, 0.146] | 0.81 | R3→R2→R1 (12/12) | R1→R2→R3 (10/12) | 0.83 |
| artımlı α(d) global, d*=0.1 | 0.465 | 0.084 ± 0.008 | [0.063, 0.100] | 0.72 | R3→R2→R1 (12/12) | R1→R2→R3 (9/12) | 0.86 |
| artımlı α(d_i) satır, d*=0.1 | 0.466 | 0.085 ± 0.009 | [0.066, 0.112] | 0.75 | R3→R2→R1 (12/12) | R1→R2→R3 (10/12) | 0.86 |
| artımlı α(d) global, d*=0.2 | 0.467 | 0.103 ± 0.011 | [0.075, 0.129] | 0.79 | R3→R2→R1 (12/12) | R2→R1→R3 (7/12) | 0.89 |
| artımlı α(d_i) satır, d*=0.2 | 0.467 | 0.101 ± 0.010 | [0.070, 0.126] | 0.79 | R3→R2→R1 (12/12) | R1→R2→R3 (9/12) | 0.89 |
| artımlı α(d) global, d*=0.3 | 0.468 | 0.101 ± 0.010 | [0.077, 0.132] | 0.83 | R3→R2→R1 (12/12) | R1→R2→R3 (12/12) | 0.90 |
| artımlı α(d_i) satır, d*=0.3 | 0.467 | 0.104 ± 0.010 | [0.073, 0.125] | 0.81 | R3→R2→R1 (12/12) | R1→R2→R3 (12/12) | 0.90 |
| **veriye kalibre α(d), d*=0.35, κ=8, global** | 0.436 | **0.181 ± 0.020** | [0.136, 0.236] | 0.92 | R3→R2→R1 (12/12) | R1→R2→R3 (12/12) | 0.78 |
| veriye kalibre α(d_i), satır | 0.427 | 0.185 ± 0.021 | [0.136, 0.241] | 0.92 | R3→R2→R1 (12/12) | R1→R2→R3 (12/12) | 0.78 |
| kümülatif hedef global (kontrol, kırpmalı) | 0.407 | 0.212 ± 0.022 | [0.154, 0.258] | 0.93 | R3→R2→R1 (12/12) | R1→R2→R3 / R2→R1→R3 (6/6) | 0.74 |
| kümülatif hedef satır (kontrol, kırpmalı) | 0.407 | 0.209 ± 0.022 | [0.150, 0.255] | 0.93 | R3→R2→R1 (12/12) | aynı | 0.74 |
| seçici kural (sağlam kaynak) α=1 | 0.403 | 0.287 ± 0.022 | [0.217, 0.347] | 0.96 | R3→R2→R1 (12/12) | R1→R2→R3 (9/12) | 1.00 |
| iki fazlı operatör + hasarlı kural α=0.5 | 0.511 | 0.008 ± 0.001 | [0.004, 0.011] | 0.15 | dağınık | dağınık | — |

**Atamaya indirgeme kontrolü (seed 42):** Azalan α_k'nın her sırasının matrisi, bölgeye özgü α_r'nin bir permütasyonunun matrisiyle birebir aynı. Maks |ΔW| ≤ 2.5e-16.

**Referans:** Hasarsız ağda overlap ≈ 0.98.

---

## 2. Kontroller

### A. Eşitlik kuralı: "durumu koru" ile "+1"

| Hücre | Δ "+1" | Δ "durumu koru" |
|---|---|---|
| sabit α=1 | 0 | 0 |
| azalan α_k | 0.1103 | 0.1103 |
| artımlı α(d) global d*=0.2 | 0.1028 | 0.1028 |
| artımlı α(d_i) satır d*=0.2 | 0.1007 | 0.1008 |
| seçici α=1 | 0.2866 | 0.2868 |

İki kural dördüncü ondalığa kadar aynı. **Eşitlik kuralı sonucu taşımıyor.**

### B. Kırpma testi (kümülatif hedef, d*=0.2)

Varyantlar:
- **kırpmalı:** f ≥ 1
- **serbest:** f < 1'e izin var (negatif telafi; f ≥ 0, işaret korunuyor)
- **sabitle:** kırpılan satırın bloğu W0'daki hasarsız değerinde sabitleniyor

| Hedef | kırpmalı | serbest | sabitle |
|---|---|---|---|
| global | 0.212 ± 0.022 | 0.212 ± 0.021 | 0.206 ± 0.021 |
| satır | 0.209 ± 0.022 | 0.210 ± 0.021 | 0.196 ± 0.022 |

Kırpma (f<1) her seferinde **son evrede** ve neredeyse tamamen **R3** son bölge olduğunda devreye giriyor:
- global hedef: toplam 2210 satır, hepsi R3@evre3
- satır hedefi: 5754 satır R3@evre3, 8 satır R2@evre3

720 sıra koşusu üzerinden ortalama, sıra başına 3–8 satır.

**Sonuç:** Kırpma Δ'yı taşımıyor. Kümülatif hedefin iki katı büyük izi, "son bölge artığı emer" yapısından geliyor. Bu kural P4'ü bozuyor, dolayısıyla buradaki iz bloklar arası gerçek bir etkileşim; ama bütünüyle son bölgeye yükleniyor.

### C. Açık yalnız silmeden (zayıflatma telafi edilmiyor)

| Hücre | Δ (açık = toplam) | Δ (açık = yalnız silme) |
|---|---|---|
| azalan α_k | 0.110 ± 0.013 | 0.064 ± 0.008 |
| artımlı α(d) global d*=0.2 | 0.103 ± 0.011 | 0.060 ± 0.004 |

- Etki yaklaşık %40 küçülüyor ama sıfıra inmiyor. En iyi sıra aynı (R3→R2→R1, 10–12/12).
- **"Telafi toplam girdi kaybına tepki verir" varsayımı etki büyüklüğünü kısmen taşıyor; yönü taşımıyor.**
- Bu bölümün tablolarındaki etkin α sütunu toplam kayba göre hesaplandığı için bu satırlarda yanıltıcı (0.24–0.26). O sütunu dikkate almayın.

### D. Boyut / bağlantı ayrıştırması

| Hücre | orijinal (75/175/250, heterojen cs) | eşit boyut + heterojen cs | orijinal boyut + homojen cs |
|---|---|---|---|
| azalan α_k | 0.110 ± 0.013, en iyi 12/12 | **0.098 ± 0.012**, en iyi R3→R2→R1 12/12 | **0.032 ± 0.010**, η² 0.25, en iyi dağınık |
| artımlı α(d) d*=0.2 | 0.103 ± 0.011 | 0.085 ± 0.010, 12/12 | 0.028 ± 0.010, η² 0.26, dağınık |
| seçici α=1 | 0.287 ± 0.022 | **0.086 ± 0.023**, η² 0.57 | **0.261 ± 0.022**, 12/12 |

**İki kural iki farklı yapısal özelliğe bağlı:**
- **Hasarlı kuralda** (atama hücreleri), en iyi sıra ve etkinin çoğu **bağlantı ölçeklemesi heterojenliğinden** geliyor. Boyutlar eşitlenince etki korunuyor. Bağlantı homojenleşince etki çöküyor ve en iyi sıra dağılıyor; kalan Δ ≈ 0.03 ağa özgü bir artık gibi duruyor, ama η² 0.25 null beklentisinin (0.10) üstünde. Denetçinin "en büyük bölge en çok telafiyi alıyor" açıklaması bu kural için **desteklenmedi**. Daha olası açıklama: en güçlü bağlantılı bölge (R1, cs=2.0) ilk evrede hasar gördüğünde en yüksek α'yı alıyor; en iyi sırada (R3→R2→R1) ise en düşük α'yı alıyor. Bu ikinci kısım bir yorum, test edilmedi.
- **Seçici kuralda** tersi geçerli: etki **bölge boyutundan** geliyor. Boyutlar eşitlenince Δ 0.29'dan 0.09'a düşüyor; bağlantı homojenleşince korunuyor (0.26).

### E. Hafif hasar ($p_{del}=0.29$, lamina V)

| Hücre | overlap | Δ ± %95 GA | η² | En iyi |
|---|---|---|---|---|
| telafi yok | 0.759 | 0 | 0 | — |
| sabit α=1 | 0.757 | 0 | 0 | — |
| azalan α_k | 0.741 | 0.117 ± 0.013 | 0.87 | R3→R2→R1 (11/12) |
| artımlı α(d) global d*=0.1 | 0.738 | 0.094 ± 0.009 | 0.83 | R3→R2→R1 (12/12) |
| kümülatif hedef satır d*=0.1 | 0.668 | 0.258 ± 0.020 | 0.96 | R3→R2→R1 (12/12) |
| seçici α=1 | 0.629 | 0.365 ± 0.020 | 0.97 | R3→R2→R1 (12/12) |

Ağ çökmeye yakın değilken de (overlap ≈ 0.76) etkiler duruyor, hatta biraz büyüyor. **İz, ağır hasarın taban etkisine bağlı değil.**

### F. α(d) kalibrasyonu (zayıflatma kapalı, R1→R2→R3 sırası, 3 ağ)

- **Veri noktaları:**
  - (0.29, ≈1.07): lamina V
  - (0.35, ≈1.14): biyopsi
  - (0.42, ≈0.74): lamina III
  - α>1 olan noktalar 1'e kırpılarak karşılaştırıldı.
- **Fonksiyon biçimi:** $\alpha(d)=\mathrm{clip}(1-\kappa(d-d^*),0,1)$. Argüman $d$, silinen sinaps sayısının oranı.
- **Tarama:** $d^*\in\{0.25, 0.30, 0.35\}$, $\kappa\in\{1, 2, 4, 8, 16\}$.
- **En iyi uyum:** $d^*=0.35$, $\kappa=8$ (SSE 0.0019). Simülasyondaki etkin α: 1.00 / 1.00 / 0.78; veri: 1 / 1 / 0.74.
- **Sınırlar:** Etkin α sıraya bağlı ve burada tek sıra kullanıldı. Biçim, iki noktası ≥1 olan üç noktayla belirlenemiyor. Bu bir **örnek takvim**, kalibrasyon değil.
- **Kalibre takvimde** α yalnız son evrede düşüyor: global $d$ ancak son evrede 0.35'i aşıyor ve $\alpha \approx 1-8(0.42-0.35)=0.44$ oluyor. Böylece iz, "son hasar gören bölge az telafi alır" biçimini alıyor (Δ ≈ 0.18).
- **Zayıflatma kapalıyken kalibre takvim:** Δ = 0.117 ± 0.012 (global), 0.125 ± 0.013 (satır). En iyi sıra R3→R2→R1, 10–11/12.

---

## 3. Bulgular (durum: tek model, 12 ağ; doğrulanmamış genellemeler işaretli)

1. **P4 sayısal olarak doğrulandı.** Kolon bazlı operatör + hasarlı kuralda sabit α (0, 0.5, 1) ve sabit bölgeye özgü α_r **tam olarak sıfır** sıra etkisi veriyor.
2. **Bu kombinasyondaki her iz bir atama.** Azalan α_k, α_r permütasyonlarıyla matris düzeyinde özdeş. Artımlı α(d) da aynı aileden: Δ ≈ 0.08–0.10; veriye kalibre takvimde 0.18. Etki büyüklüğü telafi kapasitesinin **ne kadar düştüğüne** bağlı, mekanizmaya değil.
3. **Telafi bu operatörde geri çağırmayı iyileştirmiyor.** Sabit α=1'de overlap 0.480, telafisiz 0.488. Hafif hasarda 0.757 ve 0.759. Telafinin işlevsel faydası yok; yalnız sıra izinin kaynağı olarak rol oynuyor. Bu, v3 analizindeki "34/35 hücrede telafi zararlı" bulgusuyla tutarlı.
4. **Zayıflatma son noktada görünmez.** Telafisiz durumda zayıflatma 0.5 ve 1.0 aynı overlap'i veriyor (0.4881). Her sütun bloğu tam bir kez 0.5 ile çarpıldığı için nihai matris W0'ın global bir katı oluyor. Bu, planlanan "zayıflatma görünmezliği" önermesinin sayısal karşılığı.
5. **En iyi sıra, hasarlı kuralda bağlantı heterojenliğine; seçici kuralda bölge boyutuna bağlı** (D). Bu ayrışma beklenmiyordu. Makalede iki mekanizmanın farklı yapısal özelliklere duyarlı olduğu yazılmalı.
6. **Kümülatif hedef**, P4'ü bozan ve bloklar arası gerçek etkileşim yaratan tek hasarlı-kural varyantı. Δ ≈ 0.21; kırpmaya karşı sağlam. Ama iz bütünüyle "son bölge artığı emer" biçiminde.
7. **Eşitlik kuralı** (A) ve **hasar düzeyi** (E) sonucu taşımıyor. **Açık tanımı** (C) etki büyüklüğünü yaklaşık %40 etkiliyor, yönü etkilemiyor.

## 4. Açık noktalar

- [ ] `exp1_v3.py` 12 ağla baştan koşturulup sayıların birebir tekrarlandığı doğrulanmalı.
- [ ] F kalibrasyonu tek sırayla yapıldı. Altı sıranın ortalamasıyla tekrarlanmalı.
- [ ] D'deki "en güçlü bağlantılı bölge" açıklaması test edilmedi. cs'yi yalnız R1 için değiştiren bir hücreyle sınanabilir.
- [ ] Kısmi sönüm hücresi henüz koşturulmadı. P4 kapsamında atamaya indirgeneceği biliniyor.
- [ ] K/N taraması (0.05 ve 0.12) yapılmadı.
- [ ] İki fazlı operatörde hasarlı kural, sabit α=0.5'te küçük ama η²'si null'ın üstünde bir iz veriyor (Δ=0.008, η²=0.15). Desteklerin örtüşmesinden gelen gerçek etkileşim bu; büyüklüğü çok küçük.
