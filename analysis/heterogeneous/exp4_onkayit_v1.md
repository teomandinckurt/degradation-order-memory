# exp4 ön kayıt: SNR modelinin tahminleri (koşudan ÖNCE yazıldı)

**Tarih/saat:** 28 Kasım 2026, ~21:10 (İstanbul). Bu dosya, exp4 simülasyonları başlamadan önce yazıldı ve projeye kaydedildi.

## Model

`audit_snr_v1.py` (denetçi) bir ortalama-alan SNR modeli kullanıyor. Bu dosya `snr_pick.py` ile birlikte koşturuldu ve sayılar tarafımızca tekrarlandı.

Bölge $a$'daki bir satır için:
$$\mathrm{SNR}_a=\frac{(\sum_r w_r c_{ar} n_r')^2}{\sum_r w_r^2 c_{ar}^2 n_r'}$$
Burada $w_r = 0.5(1-p)\,(1+\alpha_r g)$ ve $g=(1-\text{keep})/\text{keep}$. Ağ SNR'si, satır sayısıyla ağırlıklı ortalama.

**Not:** Denetçinin "$w\propto 1/c$ optimumu" ifadesi kesin değil. $w_r$ bütün satırlar için ortak, $c_{ar}$ ise satırın bölgesine göre değişiyor; dolayısıyla optimum $w_r c_{ar}$'yi her satır bölgesinde aynı anda eşitleyemez, ancak bir uzlaşma noktasıdır. Aşağıdaki "SNR-en iyi" atamalar bu uzlaşmayı 0.1 adımlı ızgarada arayarak bulundu.

**Kurulum** (exp1–3 ile aynı): kolon bazlı operatör, $p=0.42$, zayıflatma 0.5, hasarlı kural, 12 ağ × 10 tekrar.

## Tahminler

Model sign dinamiği için kuruldu. Bu yüzden H1–H4 sign dinamiğinde test ediliyor. Heat-bath'teki sonuçlar keşifsel.

**H1. Tek bölgeye tam telafi (α=1), telafisiz ağa göre.** SNR değişimleri: yalnız R1 −118, yalnız R2 −56, yalnız R3 −15, hepsi 0.
- Tahmin edilen overlap sırası: telafi yok ≈ hepsi α=1 > yalnız R3 > yalnız R2 > yalnız R1.
- Yalnız R3'e tam telafi de telafisiz ağdan **kötü** olacak.
- **Çürütme ölçütü:** Sıra bozulursa, ya da yalnız R3 telafisiz ağdan anlamlı olarak iyi çıkarsa.

**H2. Etkin α ≈ 0.85 olan atamalar, eşleşmiş dengeli atamaya göre.** SNR'ye göre bu atamaların sırası:

| Atama (R1, R2, R3) | Rol | SNR |
|---|---|---|
| (0.5, 0.9, 1.0) | SNR-en iyi | 272.3 |
| (0.7, 0.85, 1.0) | M1'in en iyisi | 269.9 |
| dengeli | referans | 261.9 |
| (1.0, 1.0, 0.6) | SNR-en kötü | 245.1 |

- Tahmin: Δ(atama − dengeli) aynı sırayla gelecek. SNR-en iyi atama **M1'deki bütün atamalardan iyi** çıkacak.
- **Çürütme ölçütü:** SNR-en iyi ve SNR-en kötü atamalarda Δ'nın işareti ters çıkarsa, ya da SNR-en iyi atama (0.7, 0.85, 1)'den anlamlı olarak kötü çıkarsa.

**H3. Kısmi ve R3'e eğik telafi, hem telafisizi hem tam telafiyi geçer.** Izgaradaki kısıtsız SNR maksimumu (0.1, 0.3, 0.5): SNR 273.7; telafisiz ve hepsi α=1 için 261.9.
- Tahmin: sign dinamiğinde bu atamanın overlap'i, telafisiz ağdan **ve** hepsi α=1'den yüksek olacak.
- Bu, şimdiye kadar telafinin sign dinamiğinde **yardım ettiği** ilk durum olur.
- **Çürütme ölçütü:** İkisinden birinden kötü ya da onlarla eşit çıkarsa.

**H4. Model doğrulaması.** Gerçek matrislerde, H1–H3'teki bütün atamalar için, ilk adım alanının (ipucu = desen) satır başına sinyal/gürültü oranı ölçülecek. Bu oran desenler üzerinden ortalama $\xi_i h_i$ bölü standart sapması olarak tanımlanıyor; satır sayısıyla ağırlıklı ortalaması alınacak.
- Tahmin: Analitik SNR ile Spearman korelasyonu ≥ 0.8.
- Bu ölçüm, model ile gerçek matris arasındaki uyumu test ediyor; geri çağırmayı değil.

**Keşifsel (heat-bath TF=0.1, 0.2).** Aynı hücreler. Telafinin genel kazanç etkisi olduğu için mutlak tahmin yok. Yalnız eşit etkin α'lı atamalar arasında H2'deki sıranın korunacağı bekleniyor.

## Kural

Sonuç dosyası her hipotez için "doğrulandı / çürütüldü / belirsiz" yazacak. Tahminler koşudan sonra değiştirilmeyecek.
