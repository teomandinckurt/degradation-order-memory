"""
readout_time_v1.py — Fig. S6 verisi: ısı banyosunda sıra izinin okuma zamanına bağımlılığı (v1 öncesi; exploratory).
Homojen, p_del=0.42, 12 ağ × 10 tekrar, ana kodla aynı ağlar/maskeler/ipuçları, T ve RNG tohumları
(50. adımdaki durum X.ret_hb ile her koşuda assert ile karşılaştırılır).
Hücreler: hasarlı-azalan (1, .85, .70) ve seçici α=1 — 6 sıra; hasarlı sabit α=1 ve telafisiz —
sıradan bağımsız (P4 / P1), sıra başına bir koşu (Fig. 5'teki telafi faydası için).
Okuma zamanları t ∈ {20, 50, 100, 200, 500}. Her t'de:
  net iz (500 permütasyon, bütün t'lerde aynı permütasyonlar), ham Δ, ortalama m, ortalama |m|, m<0 oranı,
  en iyi sıranın ağlar üzerindeki dağılımı; telafi faydası m(sabit α=1) − m(telafisiz).
Çıktılar: readout_time_v1_TF<tf>_raw.txt ve readout_time_v1_TF<tf>.npz (figür için).
Kullanım: python readout_time_v1.py <TF>
"""
import sys
import numpy as np
from collections import Counter
from scipy import stats
TF = float(sys.argv[1])
sys.argv = ['x', 'hb', '12', '10']
import long_horizon_v1 as L
E, X = L.E, L.X
SCH = (1, .85, .7); TS = [20, 50, 100, 200, 500]; NREP = 10; NPERM = 500


def colovl(S, P):
    return np.sum(S * P.T, 0) / E.N


if __name__ == "__main__":
    E.set_cfg(homog=True, p_del=0.42); n = len(E.SEEDS); tc = stats.t.ppf(0.975, n - 1)
    ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(n)
    order_cells = [('sched', dict(sched=SCH), 'damaged, decreasing'), ('intact', dict(alpha=1.0), 'selective, alpha=1')]
    gain_cells = [('const', dict(alpha=1.0), 'damaged, constant alpha=1'), ('none', {}, 'no compensation')]
    out = {}
    lines = [f"# readout_time_v1 — ısı banyosu TF={TF}; homojen, p_del=0.42; {n} ağ × {NREP} tekrar; NPERM={NPERM}; exploratory\n"]
    for cell, prm, lab in order_cells:
        rng = np.random.default_rng(123)
        R = {t: np.zeros((n, 6, NREP)) for t in TS}; A = {t: [] for t in TS}; NEG = {t: [] for t in TS}
        for si, seed in enumerate(E.SEEDS):
            P, W0 = E.build(seed); nz0 = W0 != 0; T = TF * np.median(np.abs(W0 @ E.cues(P, 0)))
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                for pi, pp in enumerate(E.PERMS):
                    W = L.W_for(W0, nz0, pp, m, cell, prm, cache)
                    st = L.hb_steps(W, cu.copy(), T, 7 + rep, set(TS))
                    assert np.array_equal(st[50], X.ret_hb(W, cu.copy(), T, 7 + rep))
                    for t in TS:
                        ov = colovl(st[t], P); R[t][si, pi, rep] = ov.mean(); A[t].append(np.abs(ov).mean()); NEG[t].append((ov < 0).mean())
        # net iz: aynı permütasyon indeksleri bütün t'lerde
        net = {t: [] for t in TS}; raw = {t: [] for t in TS}; best = {t: Counter() for t in TS}
        for si in range(n):
            idx = [[rng.permutation(6) for _ in range(NREP)] for _ in range(NPERM)]
            for t in TS:
                res = R[t][si]; c = res.mean(1); d = c.max() - c.min()
                nd = np.empty(NPERM)
                for k in range(NPERM):
                    sh = np.array([res[idx[k][j], j] for j in range(NREP)]).T; cc = sh.mean(1); nd[k] = cc.max() - cc.min()
                raw[t].append(d); net[t].append(d - nd.mean()); best[t]['→'.join(E.PERMS[int(np.argmax(c))])] += 1
        lines.append(f"## {lab}\n\n| t | ham Δ | net iz (± %95 GA) | ort. m | ort. |m| | m<0 oranı | en iyi sıra (ağ sayısı) |\n|---|---|---|---|---|---|---|")
        for t in TS:
            lines.append(f"| {t} | {np.mean(raw[t]):.4f} | {np.mean(net[t]):.4f} ± {ci(net[t]):.4f} | {R[t].mean():.3f} | {np.mean(A[t]):.3f} | "
                         f"{np.mean(NEG[t]):.3%} | {', '.join(f'{k} {v}' for k, v in best[t].most_common())} |")
        lines.append("")
        out[cell] = dict(net=np.array([net[t] for t in TS]), raw=np.array([raw[t] for t in TS]),
                         m=np.array([R[t].mean() for t in TS]), absm=np.array([np.mean(A[t]) for t in TS]), neg=np.array([np.mean(NEG[t]) for t in TS]))
        print(lab, 'bitti', flush=True)
    G = {}
    for cell, prm, lab in gain_cells:
        M = {t: np.zeros((n, NREP)) for t in TS}
        for si, seed in enumerate(E.SEEDS):
            P, W0 = E.build(seed); nz0 = W0 != 0; T = TF * np.median(np.abs(W0 @ E.cues(P, 0)))
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                W = L.W_for(W0, nz0, E.PERMS[0], m, cell, prm, cache)
                st = L.hb_steps(W, cu.copy(), T, 7 + rep, set(TS))
                for t in TS: M[t][si, rep] = E.overlap(st[t], P)
        G[cell] = M
    ben = {t: (G['const'][t] - G['none'][t]).mean(1) for t in TS}
    lines.append("## Telafi faydası: m(hasarlı, sabit α=1) − m(telafisiz)\n\n| t | m(sabit α=1) | m(telafisiz) | fayda (± %95 GA) | faydanın pozitif olduğu ağ |\n|---|---|---|---|---|")
    for t in TS:
        lines.append(f"| {t} | {G['const'][t].mean():.3f} | {G['none'][t].mean():.3f} | {ben[t].mean():+.3f} ± {ci(ben[t]):.3f} | {(ben[t] > 0).sum()}/{n} |")
    out['benefit'] = np.array([ben[t] for t in TS])
    open(f"readout_time_v1_TF{TF}_raw.txt", 'w').write("\n".join(lines) + "\n")
    np.savez(f"readout_time_v1_TF{TF}.npz", TS=np.array(TS), **{f"{c}_{k}": v for c, d in out.items() if isinstance(d, dict) for k, v in d.items()},
             benefit=out['benefit'])
    print("\n".join(lines))
