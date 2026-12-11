"""
cycle_sens_v1.py — Ham sıra etkisi Δ, geri çağırmanın nasıl okunduğuna duyarlı mı? (v25, sign dinamiği)
Üç okuma: (a) 50. güncellemedeki durum (ana kod), (b) 49. ve 50. durumların overlap ortalaması
(2'li döngüde döngü ortalaması), (c) 51. güncellemedeki durum (parite).
Ayrıca 'diğer' sınıfının uzun döngü mü geçici mi olduğu: 200 güncellemede periyot ≤ 8 aranır (ilk ağ).
Kullanım: python cycle_sens_v1.py [NNET] [NREP]
"""
import sys
import numpy as np
from scipy import stats
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
_s = sys.argv; sys.argv = ['x', str(NNET), str(NREP), 'none']
import exp1_v4 as E
import exp2_v1 as X
sys.argv = _s
from cycle_count_v1 import run_full
SCH = (1, .85, .7); TKAP = dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)); CAL = dict(dstar=.35, kappa=8)


def ovl_cols(S, P):
    return np.sum(S * P.T, 0) / E.N


if __name__ == "__main__":
    E.set_cfg(homog=True, p_del=0.42)
    cells = [('sched', dict(sched=SCH), 'damaged, decreasing'), ('dglob', CAL, 'damaged, alpha(d)'),
             ('target_row', TKAP, 'cumulative target'), ('intact', dict(alpha=1.0), 'selective, alpha=1'),
             ('const', dict(alpha=1.0), 'damaged, constant alpha=1')]
    n = len(E.SEEDS); tc = stats.t.ppf(0.975, n - 1)
    print(f"# cycle_sens_v1 — homojen, p_del=0.42, sign; {n} ağ × {NREP} tekrar; ham Δ (ağ başına sıralar arası maks−min)\n")
    print("| hücre | Δ (50. adım, ana) | Δ (49–50 ort.) | Δ (51. adım) | ovl (50) | ovl (49–50 ort.) |\n|---|---|---|---|---|---|")
    for cell, prm, lab in cells:
        D = {k: [] for k in ('a', 'b', 'c')}; O = {k: [] for k in ('a', 'b')}
        for seed in E.SEEDS:
            P, W0 = E.build(seed); nz0 = W0 != 0
            res = {k: np.zeros((6, NREP)) for k in ('a', 'b', 'c')}
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                def nocomp(S, W0=W0, m=m, cache=cache):
                    if S not in cache:
                        W = W0.copy()
                        for r in E.REGS:
                            if r in S: W = E.damage_col(W, r, m)
                        cache[S] = W
                    return cache[S]
                pr = dict(prm, nocomp=nocomp)
                for pi, pp in enumerate(E.PERMS):
                    W = X.order_W(W0, nz0, pp, m, cell, pr)
                    h = run_full(W, cu.copy(), it=51)
                    m50 = E.overlap(h[50], P); m49 = E.overlap(h[49], P); m51 = E.overlap(h[51], P)
                    res['a'][pi, rep] = m50; res['b'][pi, rep] = (m49 + m50) / 2; res['c'][pi, rep] = m51
            for k in res:
                c = res[k].mean(1); D[k].append(c.max() - c.min())
            O['a'].append(res['a'].mean()); O['b'].append(res['b'].mean())
        f = lambda x: f"{np.mean(x):.4f} ± {tc * np.std(x, ddof=1) / np.sqrt(n):.4f}"
        print(f"| {lab} | {f(D['a'])} | {f(D['b'])} | {f(D['c'])} | {np.mean(O['a']):.4f} | {np.mean(O['b']):.4f} |", flush=True)
    # 'diğer' sınıfı: uzun döngü mü, geçici mi? (ilk ağ, ilk tekrar, azalan takvim, tüm sıralar)
    P, W0 = E.build(E.SEEDS[0]); nz0 = W0 != 0; m = E.colmasks(5000 + 100 * E.SEEDS[0]); cu = E.cues(P, 0)
    pr = dict(sched=SCH, nocomp=lambda S: None)
    per = {}
    for pp in E.PERMS:
        W = X.order_W(W0, nz0, pp, m, 'sched', dict(sched=SCH))
        h = run_full(W, cu.copy(), it=200)
        for j in range(E.K):
            p = next((q for q in range(1, 9) if np.array_equal(h[200][:, j], h[200 - q][:, j])), None)
            per[p] = per.get(p, 0) + 1
    print(f"\n200 güncellemede periyot dağılımı (ilk ağ, azalan takvim, 6 sıra × {E.K} ipucu): {dict(sorted(per.items(), key=lambda t: (t[0] is None, t[0])))}")
