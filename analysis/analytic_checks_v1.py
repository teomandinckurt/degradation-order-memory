"""analytic_checks_v1.py — analitik kontrol (D1 tipi, matris özdeşliği): uniform kural, α = 1 (Sonuç 2, P3'ten).
Kontrol: α = 0.5 (sıfırdan farklı olmalı). 12 ağ × 10 tekrar; altı sıra arasındaki en büyük |ΔW| / maks|W0|.
Kullanım: python analytic_checks_v1.py <analysis klasörü>"""
import sys
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '.'); sys.argv = ['x', '12', '10']
import numpy as np, exp1_v4 as E, exp2_v1 as X
E.set_cfg(homog=True, p_del=0.42)
for a in (1.0, 0.5):
    worst = 0.0
    for seed in E.SEEDS:
        P, W0 = E.build(seed); nz0 = W0 != 0; sc = np.abs(W0).max()
        for rep in range(10):
            m = E.colmasks(5000 + rep + 100 * seed)
            Ws = [X.order_W(W0, nz0, pp, m, 'unif', dict(alpha=a)) for pp in E.PERMS]
            worst = max(worst, max(np.abs(W - Ws[0]).max() for W in Ws) / sc)
    print(f"uniform α = {a}: maks sıralar arası |ΔW| / maks|W0| = {worst:.2e}  ({'özdeş (< 1e-12)' if worst < 1e-12 else 'farklı'})")
