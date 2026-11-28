"""
audit_snr_v1.py — exp3/M1 için analitik sinyal/gürültü (SNR) tahmini. Simülasyon değil; ilk adım, ortalama-alan yaklaşımı.
Kolon bazlı operatör: her blok önce 0.5 × (1−p) kalıcı oranla, sonra hasarlı kuralla 1 + α·g kat ölçekleniyor.
Satır bölgesi a için: SNR_a = (Σ_r w_r c_ar n_r')² / Σ_r w_r² c_ar² n_r'. Ağ SNR'si satır sayısıyla ağırlıklı ortalama.
Çıktı: M1'deki altı atamanın SNR farkı (atama − aynı toplam telafili dengeli atama) ve bekleyen testler için tahminler.
Kullanım: python audit_snr_v1.py  (saniyeler)
"""
# Analitik SNR tahmini: satır i (bölge a), blok r ağırlığı w_r, bağlantı c_ar, kalan sinaps n_r'.
# Sinyal ∝ Σ w c n',  çapraz-konuşma varyansı ∝ Σ w² c² n'   =>  SNR_a = (Σ w c n')² / Σ w² c² n'
import numpy as np
from itertools import permutations
n={'R1':75,'R2':175,'R3':250};R=['R1','R2','R3']
c={('R1','R1'):2.0,('R2','R2'):1.5,('R3','R3'):0.8,('R1','R2'):1.8,('R1','R3'):1.2,('R2','R3'):0.6}
cc=lambda a,b:c.get((a,b),c.get((b,a)))
p=0.42;keep=0.5*(1-p);g=(1-keep)/keep
def snr(alpha,homog=False):
    w={r:keep*(1+alpha[r]*g) for r in R};tot=0
    for a in R:
        cs={r:(1.0 if homog else cc(a,r)) for r in R}
        num=sum(w[r]*cs[r]*n[r]*(1-p) for r in R)**2;den=sum(w[r]**2*cs[r]**2*n[r]*(1-p) for r in R)
        tot+=n[a]*num/den
    return tot/500
M1={(1,.85,.70):-0.061,(.85,1,.70):-0.045,(1,.70,.85):-0.033,(.70,1,.85):+0.005,(.85,.70,1):+0.018,(.70,.85,1):+0.049}
print("atama (R1,R2,R3) | SNR (heterojen cs) | dengeli α* ile SNR | fark | M1 sign Δ")
for a,d in M1.items():
    al=dict(zip(R,a));s=snr(al)
    # dengeli: aynı toplam L1 geri kazanımı => deficit-ağırlıklı ortalama α (blok deficit ∝ n_r c̄_r)
    wts={r:n[r]*np.mean([cc(x,r)*n[x] for x in R]) for r in R};ast=sum(al[r]*wts[r] for r in R)/sum(wts.values())
    sb=snr({r:ast for r in R});print(f"{a} | {s:.2f} | {sb:.2f} | {s-sb:+.2f} | {d:+.3f}")
print("homojen cs: ",[round(snr(dict(zip(R,a)),True),2) for a in M1])
print("\n--- Önceden tahminler (aynı SNR modeli) ---")
base=snr({r:0 for r in R})
for lab,al in [('telafi yok',{'R1':0,'R2':0,'R3':0}),('yalnız R1 α=1',{'R1':1,'R2':0,'R3':0}),('yalnız R2 α=1',{'R1':0,'R2':1,'R3':0}),('yalnız R3 α=1',{'R1':0,'R2':0,'R3':1}),('hepsi α=1',{'R1':1,'R2':1,'R3':1})]:
    print(f"{lab:16s}: SNR {snr(al):.1f}  (telafisize göre {snr(al)-base:+.1f})")
# R1'in bağlantılarını 1'e çekince M1 örüntüsü
c_save=dict(c)
for k in list(c):
    if 'R1' in k: c[k]=1.0
print("\nR1 bağlantıları homojen (=1): atama farkları (atama − dengeli):")
for a in M1:
    al=dict(zip(R,a));wts={r:n[r]*np.mean([cc(x,r)*n[x] for x in R]) for r in R};ast=sum(al[r]*wts[r] for r in R)/sum(wts.values())
    print(f"  {a}: {snr(al)-snr({r:ast for r in R}):+.2f}")
c.update(c_save)
