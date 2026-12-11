"""
hb_stationarity_v1.py — Isı banyosu teşhisi (v1 öncesi): m(t) bir platoya mı oturuyor, sıfıra doğru mu eriyor?
Homojen, p_del=0.42, ilk 4 ağ × 3 tekrar, ana kodla aynı ağlar/maskeler/ipuçları ve RNG tohumları.
Hücreler: hasarsız ağ; telafisiz; hasarlı-azalan (1, .85, .70); seçici α=1 — her biri 6 sıra.
TF = 0.1 ve 0.2. m(t), t ∈ {10, 20, 50, 100, 200, 500, 1000, 2000} adımda (ortalama overlap).
Sonlu boyut gürültü tabanı: rastgele durum için |m| ~ 1/sqrt(N) ≈ 0.045.
Kullanım: python hb_stationarity_v1.py
"""
import sys
import numpy as np
sys.argv = ['x', 'hb', '12', '10']
import long_horizon_v1 as L
E = L.E
SCH = (1, .85, .7)
TS = [10, 20, 50, 100, 200, 500, 1000, 2000]

if __name__ == "__main__":
    E.set_cfg(homog=True, p_del=0.42)
    cells = [('undamaged', None, None), ('none', 'none', {}), ('damaged, decreasing', 'sched', dict(sched=SCH)),
             ('selective, alpha=1', 'intact', dict(alpha=1.0))]
    print(f"# hb_stationarity_v1 — ilk 4 ağ × 3 tekrar; ortalama overlap m(t)\n")
    print("| TF | hücre | " + " | ".join(f"t={t}" for t in TS) + " |\n|---|---|" + "---|" * len(TS))
    for tf in (0.1, 0.2):
        for lab, cell, prm in cells:
            M = {t: [] for t in TS}
            for seed in E.SEEDS[:4]:
                P, W0 = E.build(seed); nz0 = W0 != 0; T = tf * np.median(np.abs(W0 @ E.cues(P, 0)))
                for rep in range(3):
                    cu = E.cues(P, rep)
                    if cell is None:
                        st = L.hb_steps(W0, cu.copy(), T, 7 + rep, set(TS))
                        for t in TS: M[t].append(E.overlap(st[t], P))
                        continue
                    m = E.colmasks(5000 + rep + 100 * seed); cache = {}
                    for pp in E.PERMS:
                        W = L.W_for(W0, nz0, pp, m, cell, prm, cache)
                        st = L.hb_steps(W, cu.copy(), T, 7 + rep, set(TS))
                        for t in TS: M[t].append(E.overlap(st[t], P))
            print(f"| {tf} | {lab} | " + " | ".join(f"{np.mean(M[t]):.3f}" for t in TS) + " |", flush=True)
