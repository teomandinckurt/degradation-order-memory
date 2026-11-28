# Model dondurma + ana tablo ön kaydı (v2)

**Durum:** Bu dosya ana tablo koşusundan ÖNCE yazıldı. Zaman damgası, GitHub reposu `teomandinckurt/degradation-order-memory`'ye yapılan commit ve push ile belgelenecek. Commit hash'i ve GitHub'ın gösterdiği push zamanı sonuç dosyasına yazılacak.

**v1'e göre değişiklikler (denetçi önerisi):**
- T3 ve T6 için ölçülebilir ölçütler eklendi.
- Eşleşmiş atama hücreleri §1'e eklendi.
- T5 replikasyon olarak etiketlendi.
- Eksik parametreler ($d^*$ ve κ değerleri, heat-bath sıcaklığının kaynağı) yazıldı.
- T2'nin heat-bath eşiği 0.02'den 0.03'e çıkarıldı; exp2'de homojen cs'deki değer zaten 0.020 ± 0.003 ölçülmüştü, yani 0.02 sınırdaydı.

## 1. Dondurulan model (ana kurulum)

- **Ağ:** N = 500, K = 60 (K/N = 0.12), ±1 birimler, Hebbian $W_0 = \frac{1}{N}\xi^\top\xi$, köşegen 0.
- **Bölgeler:** R1 = 75, R2 = 175, R3 = 250. **Bağlantı ölçeklemesi homojen** (cs ≡ 1).
- **Hasar (kolon bazlı, FAS):** Evre $r$'de iki adım uygulanır:
  - $W_{:,r} \leftarrow 0.5\,W_{:,r}$ (zayıflatma),
  - ardından $r$ sütunlarındaki her girdi $p_{del}$ olasılıkla silinir.
  - Ana değer $p_{del} = 0.42$ (Scheff, lamina III); ikincil değer 0.29 (lamina V).
  - Maske tohumu: `5000 + rep + 100·seed`.
- **Telafi kuralları** (açık = toplam L1 kaybı):
  - hasarlı-bölme (ana kural)
  - seçici (sağlam kaynak)
  - artımlı uniform
  - kümülatif hedef (kırpmalı, $f\ge1$); $d^* = 0.20$, $\kappa=(1-0.74)/(0.42-0.20)\approx1.18$
- **α takvimleri:**
  - sabit: 0, 0.5, 1
  - azalan: (1, 0.85, 0.70)
  - sabit bölgeye özgü α_r: (R1, R2, R3) = (1, 0.85, 0.70)
  - örnek takvim α(d): $d^* = 0.35$, κ = 8, lamina III uyumlu
- **Eşleşmiş atama hücreleri (T3 için):** hasarlı kural, (1, 0.85, 0.70) değerlerinin altı bölge ataması. Her biri, aynı doku düzeyi etkin α'ya sahip dengeli atamayla aynı ağ, maske ve ipucuyla eşleştirilir (exp3 M1 tasarımı).
- **Dinamik:**
  - sign: eşitlikte +1; eşitlik toleransı $10^{-12}\lVert W_i\rVert_1$.
  - senkron heat-bath, TF ∈ {0.1, 0.2}. $T = \mathrm{TF}\times$ medyan $\lvert W_0\,\xi_{\text{ipucu, set 0}}\rvert$. $W_0$, **homojen** hasarsız ağ. Rastgele sayı tohumu `7 + rep`; sıralar eşleştirilmiş.
- **Örneklem:** 12 ağ (seed 42, 1–11) × 10 ipucu/maske tekrarı.
- **Ölçütler:** Δ ve ağlar üzerinden %95 GA (t, df = 11); ağ başına RM-ANOVA p; η² (null değeri ≈ 0.10); en iyi ve en kötü sıra frekansı. Referans satırları: hasarsız ağ ve telafisiz ağ.
- **Koşullu bölüm (ayrı):** heterojen cs (v3 değerleri) ve SNR ilkesi. Kanıt olarak exp1–exp4 kullanılacak; SNR tahminleri exp4'te test edildi.
- **Gelecek çalışma (yapılmayacak):** öğrenmeden doğan heterojenlik (seyrek desenler, kovaryans kuralı, eşikli dinamik).

Bu tanım bundan sonra değişmeyecek. Değişiklik gerekirse ayrı bir sürüm olarak, gerekçesiyle kaydedilecek.

## 2. Ön kayıtlı tahminler (homojen ana kurulum, $p_{del}=0.42$)

**Kaynaklar:** P1–P4 ve durum fonksiyonu notu (analitik); SNR modeli homojen cs ile (`audit_snr_v1.py`, `snr(…, homog=True)`); exp1 D bölümünün homojen hücreleri.

**T1 (analitik, kesin).** Aşağıdaki hücrelerin hepsinde, iki dinamikte de, her ağda Δ < 1e-12:
- hasarlı kural + sabit α (0, 0.5, 1)
- hasarlı kural + sabit bölgeye özgü α_r

Herhangi bir ağda Δ ≥ 1e-12 çıkarsa: **çürütüldü** (kod hatası olarak incelenecek).

**T2 (analitik + tahmin).** Artımlı uniform kural, sabit α = 0.5 ve azalan takvim:
- sign: her ağda Δ < 1e-12 (P2, kesin).
- heat-bath (TF 0.1 ve 0.2): ağlar üzerinden ortalama Δ ≤ 0.03.

**T3 (SNR, homojen).**
- **T3a, eşleşmiş atamalar (sign):** Altı atamanın her biri için ortalama Δ(atama − dengeli) < 0 **ve** %95 GA'nın üst sınırı ≤ +0.005. Altıdan biri bile bu ölçütü sağlamazsa: **kısmen**. Üç veya daha fazlası sağlamazsa: **çürütüldü**.
- **T3b, hasarlı kural + azalan α_k (sign):** 0.01 ≤ ortalama Δ ≤ 0.06.
- **T3c, en iyi sıra (sign):** En sık görülen en iyi sıra 12 ağın en fazla 6'sında. 7/12 veya üstü çıkarsa: **çürütüldü**.

**T4 (SNR, homojen; sign).** Tek bölgeye tam telafi (α = 1), telafisiz ağa göre:

| Durum | SNR |
|---|---|
| yalnız R1 | 205.8 |
| yalnız R2 | 207.8 |
| yalnız R3 | 222.6 |
| telafisiz | 290.0 |

- Üçünün de overlap'i telafisizden düşük; her biri için %95 GA'nın üst sınırı < 0.
- Overlap'te yalnız R3 > yalnız R2 ve yalnız R3 > yalnız R1 (ortalamalar).
- R2 ile R1 arasındaki sıra için tahmin yok.

**T5 (replikasyon, tahmin değil).** exp1 D'de ölçülen seçici kural izinin tekrarı (sign, homojen cs): 0.20 ≤ ortalama Δ ≤ 0.32; ağların en az 10/12'sinde p < 0.05; en sık en iyi sıra R3→R2→R1.

**T6 (sağlamlık, $p_{del} = 0.29$).**
- T1 ve T2'nin sign kısmı: aynen (kesin).
- T3a: altı atamanın en az beşinde ortalama Δ < 0.
- T4: üç tek-bölge telafisinin de ortalaması telafisizden düşük; yalnız R3 en az zararlı.
- T5: ortalama Δ > 0.10 ve en az 10/12 ağda p < 0.05.

## 3. Kural

- Sonuç dosyası her tahmin için "doğrulandı / kısmen / çürütüldü" yazacak.
- Tahminler commit'ten sonra değiştirilmeyecek. Koşu sırasında bir kod hatası bulunursa düzeltme ayrı bir commit ile kaydedilecek ve sonuç dosyasında belirtilecek.
