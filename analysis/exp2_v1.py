"""
exp2_v1.py — exp1 hücreleri kazanca duyarlı dinamikte + denetim düzeltmeleri
=============================================================================
Çekirdek: exp1_v4.py (aynı klasörde olmalı; operatör, telafi kuralları, maskeler oradan).
Dinamik: SENKRON HEAT-BATH (Glauber değil): S_i <- +1 olasılığı 1/(1+exp(-2 h_i / T)), 50 adım, erken durma yok.
  T = TF × (hasarsız ağda, ipucu seti 0 ile medyan |h|). TF ∈ {0.1, 0.2}.
  Rastgele sayılar ipucu tekrarına bağlı (seed 7+rep): altı sıra aynı rastgele akışı kullanır (eşleştirilmiş).
Hücreler (p_del = 0.42, hasarlı kural, kolon bazlı operatör, aksi belirtilmedikçe):
  telafi yok; sabit α=1; sabit α=0.5; azalan α_k; bölgeye özgü α_r; örnek takvim α(d) (d*=0.35, κ=8, lamina III'e uyumlu);
  kümülatif hedef satır (kırpmalı); seçici α=1;
  YENİ: uniform kural (tüm sütunlar) × {sabit α=1, sabit α=0.5, azalan α_k}  -> P2'nin bu dinamikte geçerli olup olmadığı;
  D: eşit boyut + heterojen cs / orijinal boyut + homojen cs (azalan α_k);  E: p_del=0.29 (telafi yok, α=1, azalan α_k).
Ayrıca (sign dinamiği):
  B': freeze düzeltilmiş kırpma testi;  F': kalibrasyon ızgarası d* ∈ {0.30,…,0.42}, etkin α altı sıranın ortalaması;
  T2: iki fazlı + hasarlı α=0.5 için ağ başına F testi (kaç ağda p<0.05).
Kullanım: python exp2_v1.py [NNET] [NREP] [bölümler, ör. 'HB,B,F,T2']
"""
import sys, time
import numpy as np
from collections import Counter
from itertools import permutations
sys.argv = sys.argv[:1] + [a for a in sys.argv[1:]]
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 6
PARTS = sys.argv[3].split(',') if len(sys.argv) > 3 else ['HB', 'B', 'F', 'T2']
_saved = sys.argv; sys.argv = ['x', str(NNET), str(NREP)]
import exp1_v4 as E
sys.argv = _saved
from scipy import stats

SEEDS = E.SEEDS


def ret_hb(W, S, T, seed, it=50):
    rng = np.random.default_rng(seed)
    for _ in range(it):
        h = W @ S; p = 1 / (1 + np.exp(np.clip(-2 * h / T, -50, 50)))
        S = np.where(rng.random(S.shape) < p, 1., -1.)
    return S


def order_W(W0, nz0, pp, m, cell, prm):
    if cell.startswith('unif'):
        W = W0.copy()
        for k, r in enumerate(pp):
            Wp = W; Wd = E.damage_col(W, r, m)
            a = prm['sched'][k] if 'sched' in prm else prm['alpha']
            W = E.comp_block(Wp, Wd, np.arange(E.N), a, r, m)
        return W
    if cell == 'none':
        W = W0.copy()
        for r in pp: W = E.damage_col(W, r, m)
        return W
    return E.run_order(W0, nz0, pp, m, cell, prm)


def run_cell(cell, prm, label, dyn='sign', TF=None):
    t0 = time.time(); deltas, etas, ovls, best, worst, pvals = [], [], [], [], [], []
    for seed in SEEDS:
        P, W0 = E.build(seed); nz0 = W0 != 0
        T = (TF or 1) * np.median(np.abs(W0 @ E.cues(P, 0)))
        res = np.zeros((6, NREP))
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
                W = order_W(W0, nz0, pp, m, cell, pr)
                F = E.retrieve(W, cu.copy()) if dyn == 'sign' else ret_hb(W, cu.copy(), T, 7 + rep)
                res[pi, rep] = E.overlap(F, P)
        c = res.mean(1); deltas.append(c.max() - c.min()); etas.append(E.rm_eta(res)); ovls.append(res.mean())
        best.append(E.NAMES[c.argmax()]); worst.append(E.NAMES[c.argmin()])
        k, n = res.shape; g = res.mean(); SSb = n * np.sum((c - g) ** 2); SSs = k * np.sum((res.mean(0) - g) ** 2)
        SSe = np.sum((res - g) ** 2) - SSb - SSs
        pvals.append(stats.f.sf((SSb / 5) / (SSe / (5 * (n - 1))), 5, 5 * (n - 1)) if SSe > 1e-30 else 1.0)
    d = np.array(deltas); nn = len(d)
    tcrit = stats.t.ppf(0.975, nn - 1) if nn > 1 else np.nan
    ci = tcrit * d.std(ddof=1) / np.sqrt(nn) if nn > 1 else np.nan
    allzero = d.max() < 1e-12
    bw = ('—', '—') if allzero else (Counter(best).most_common(2), Counter(worst).most_common(2))
    return (f"| {label} | {np.mean(ovls):.4f} | {d.mean():.4f} ± {ci:.4f} | [{d.min():.4f}, {d.max():.4f}] (maks {d.max():.1e}) | {np.mean(etas):.3f} | "
            f"{sum(p < 0.05 for p in pvals)}/{nn} | {bw[0]} | {bw[1]} |")


HDR = ("| hücre | ovl | Δ ort ± %95 GA | Δ [min, maks] | η² ort | ağ başına p<0.05 | en iyi (ilk 2) | en kötü (ilk 2) |\n"
       "|---|---|---|---|---|---|---|---|")
SCH = (1, .85, .7)
CAL = dict(dstar=.35, kappa=8)


def cells_main():
    return [('none', {}, 'telafi yok'), ('const', dict(alpha=1.0), 'hasarlı sabit α=1'), ('const', dict(alpha=0.5), 'hasarlı sabit α=0.5'),
            ('sched', dict(sched=SCH), 'hasarlı azalan α_k'), ('region', dict(amap=dict(zip(E.REGS, SCH))), 'hasarlı bölgeye özgü α_r'),
            ('dglob', CAL, 'hasarlı örnek takvim α(d) (lamina III uyumlu)'), ('target_row', dict(dstar=.2, kappa=E.kap(.2)), 'kümülatif hedef satır (kırpmalı)'),
            ('intact', dict(alpha=1.0), 'seçici α=1'),
            ('unif', dict(alpha=1.0), 'UNIFORM sabit α=1'), ('unif', dict(alpha=0.5), 'UNIFORM sabit α=0.5'), ('unif_s', dict(sched=SCH), 'UNIFORM azalan α_k')]


if __name__ == "__main__":
    print(f"# exp2_v1 — {NNET} ağ × {NREP} tekrar; null E[η²]≈{1/NREP:.3f}; bölümler {PARTS}\n")
    if 'HB' in PARTS:
        for TF in (0.1, 0.2):
            print(f"\n## Heat-bath, TF={TF}, p_del=0.42 (varsayılan kurulum)\n"); print(HDR)
            E.set_cfg()
            for cell, prm, lab in cells_main():
                print(run_cell(cell, prm, lab, 'hb', TF), flush=True)
            print(f"\n## Heat-bath, TF={TF}: D ve E\n"); print(HDR)
            for kw, tag in [(dict(sizes=(167, 167, 166)), 'eşit boyut + het. cs'), (dict(homog=True), 'orij. boyut + homojen cs')]:
                E.set_cfg(**kw)
                print(run_cell('sched', dict(sched=SCH), f'{tag}: hasarlı azalan α_k', 'hb', TF), flush=True)
                print(run_cell('unif_s', dict(sched=SCH), f'{tag}: UNIFORM azalan α_k', 'hb', TF), flush=True)
            E.set_cfg(p_del=0.29)
            for cell, prm, lab in [('none', {}, 'p=0.29 telafi yok'), ('const', dict(alpha=1.0), 'p=0.29 hasarlı α=1'),
                                   ('sched', dict(sched=SCH), 'p=0.29 hasarlı azalan α_k'), ('unif_s', dict(sched=SCH), 'p=0.29 UNIFORM azalan α_k')]:
                print(run_cell(cell, prm, lab, 'hb', TF), flush=True)
        # sign referansı: yeni uniform hücreleri
        print("\n## Sign referansı (p_del=0.42): uniform hücreler\n"); print(HDR); E.set_cfg()
        for cell, prm, lab in cells_main()[8:]:
            print(run_cell(cell, prm, lab, 'sign'), flush=True)
    if 'B' in PARTS:
        print("\n## B'. Kırpma testi, freeze düzeltilmiş (sign, kümülatif hedef d*=0.2)\n"); print(HDR)
        for cl in ('clip', 'freeze'):
            E.set_cfg(clip=cl)
            for cell in ('target_glob', 'target_row'):
                print(run_cell(cell, dict(dstar=.2, kappa=E.kap(.2)), f'{cell}/{cl}'), flush=True)
    if 'T2' in PARTS:
        print("\n## T2. İki fazlı + hasarlı α=0.5 (sign): ağ başına anlamlılık\n")
        E.set_cfg()
        pv, et = [], []
        for seed in SEEDS:
            P, W0 = E.build(seed); res = np.zeros((6, NREP))
            for rep in range(NREP):
                rng = np.random.default_rng(5000 + rep + 100 * seed); m = {}
                for r in E.REGS:
                    inc = np.zeros((E.N, E.N), bool); inc[E.R[r], :] = True; inc[:, E.R[r]] = True
                    drop = (rng.random((E.N, E.N)) < 0.42) & inc; drop = np.triu(drop, 1); drop = drop | drop.T
                    mm = np.ones((E.N, E.N), bool); mm[drop] = False; m[r] = mm
                cu = E.cues(P, rep)
                for pi, pp in enumerate(E.PERMS):
                    W = W0.copy()
                    for r in pp:
                        Wp = W; Wd = W.copy(); inc = np.zeros((E.N, E.N), bool); inc[E.R[r], :] = True; inc[:, E.R[r]] = True
                        Wd[inc] *= 0.5; Wd = Wd * m[r]; np.fill_diagonal(Wd, 0)
                        W = E.comp_block(Wp, Wd, E.R[r], 0.5)
                    res[pi, rep] = E.overlap(E.retrieve(W, cu.copy()), P)
            k, n = res.shape; g = res.mean(); c = res.mean(1); SSb = n * np.sum((c - g) ** 2); SSs = k * np.sum((res.mean(0) - g) ** 2)
            SSe = np.sum((res - g) ** 2) - SSb - SSs; F = (SSb / 5) / (SSe / (5 * (n - 1)))
            pv.append(stats.f.sf(F, 5, 5 * (n - 1))); et.append(SSb / (SSb + SSe))
        print(f"ağ başına η²: {np.round(et, 3).tolist()}\nağ başına p: {[f'{x:.2g}' for x in pv]}\n"
              f"p<0.05 olan ağ: {sum(x < 0.05 for x in pv)}/{len(pv)}; η²>null({1/NREP:.2f}) olan ağ: {sum(x > 1/NREP for x in et)}/{len(et)}")
    if 'F' in PARTS:
        print("\n## F'. Kalibrasyon: zayıflatma kapalı, artımlı α(d) global; etkin α altı sıranın ortalaması, 3 ağ\n")
        print("| d* | κ | α_eff @0.29 | @0.35 | @0.42 | SSE (α>1 veri→1) |\n|---|---|---|---|---|---|")
        data = {0.29: 1.0, 0.35: 1.0, 0.42: 0.74}; best = None
        for dstar in (0.30, 0.33, 0.35, 0.37, 0.39, 0.41):
            for kappa in (2, 4, 8, 16, 32, 64):
                vals = {}
                for p in data:
                    E.set_cfg(weak=1.0, p_del=p); ea = []
                    for seed in SEEDS[:3]:
                        P, W0 = E.build(seed); nz0 = W0 != 0; m = E.colmasks(5000 + 100 * seed)
                        Wnc = W0.copy()
                        for r in E.REGS: Wnc = E.damage_col(Wnc, r, m)
                        L0, Lnc = np.abs(W0).sum(), np.abs(Wnc).sum()
                        for pp in E.PERMS:
                            W = E.run_order(W0, nz0, pp, m, 'dglob', dict(dstar=dstar, kappa=kappa))
                            ea.append((np.abs(W).sum() - Lnc) / (L0 - Lnc))
                    vals[p] = np.mean(ea)
                sse = sum((vals[p] - data[p]) ** 2 for p in data)
                if best is None or sse < best[0]: best = (sse, dstar, kappa)
                print(f"| {dstar} | {kappa} | {vals[0.29]:.3f} | {vals[0.35]:.3f} | {vals[0.42]:.3f} | {sse:.4f} |", flush=True)
        print(f"\nEn iyi: d*={best[1]}, κ={best[2]} (SSE {best[0]:.4f}). Uyum fiilen tek noktaya (lamina III) dayanıyor.")
