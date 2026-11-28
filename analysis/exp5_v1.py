"""
exp5_v1.py — Ana tablo, homojen kurulum. Ön kayıt: preregistration/model_dondurma_ve_onkayit_v2.md
(commit 6993c78, 2026-11-28T21:29:02+03:00). Çekirdek: exp1_v4.py, heat-bath: exp2_v1.py (aynı klasör).
Kullanım: python exp5_v1.py [NNET] [NREP] [p_del]
"""
import sys
import numpy as np
from itertools import permutations
from scipy import stats
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
PDEL = float(sys.argv[3]) if len(sys.argv) > 3 else 0.42
_s = sys.argv; sys.argv = ['x', str(NNET), str(NREP), 'none']
import exp1_v4 as E
import exp2_v1 as X
sys.argv = _s
SCH = (1, .85, .7); TKAP = dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)); CAL = dict(dstar=.35, kappa=8)
DYN = [('sign', None), ('hb', 0.1), ('hb', 0.2)]


def cfg(): E.set_cfg(homog=True, p_del=PDEL)


def assign_W(W0, m, a):
    W = W0.copy()
    for r, al in zip(E.REGS, a):
        Wp = W; Wd = E.damage_col(W, r, m); W = E.comp_block(Wp, Wd, E.R[r], al, r, m)
    return W


def retr(W, cu, dyn, T, rep):
    return E.retrieve(W, cu.copy()) if dyn == 'sign' else X.ret_hb(W, cu.copy(), T, 7 + rep)


if __name__ == "__main__":
    cfg(); n = len(E.SEEDS); tc = stats.t.ppf(0.975, n - 1); ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(n)
    print(f"# exp5_v1 — ana tablo, HOMOJEN cs, p_del={PDEL}; {n} ağ × {NREP} tekrar; null E[η²]≈{1/NREP:.3f}\n")
    print("## Referans: hasarsız ağ\n")
    for dyn, TF in DYN:
        v = []
        for seed in E.SEEDS:
            P, W0 = E.build(seed); T = (TF or 1) * np.median(np.abs(W0 @ E.cues(P, 0)))
            for rep in range(NREP): v.append(E.overlap(retr(W0, E.cues(P, rep), dyn, T, rep), P))
        print(f"- {dyn} TF={TF}: {np.mean(v):.4f}")
    cells = [('none', {}, 'telafi yok'),
             ('const', dict(alpha=0.0), 'T1 hasarlı sabit α=0'), ('const', dict(alpha=0.5), 'T1 hasarlı sabit α=0.5'),
             ('const', dict(alpha=1.0), 'T1 hasarlı sabit α=1'), ('region', dict(amap=dict(zip(E.REGS, SCH))), 'T1 hasarlı bölgeye özgü α_r'),
             ('unif', dict(alpha=0.5), 'T2 uniform sabit α=0.5'), ('unif_s', dict(sched=SCH), 'T2 uniform azalan α_k'),
             ('sched', dict(sched=SCH), 'T3b hasarlı azalan α_k'), ('dglob', CAL, 'hasarlı örnek takvim α(d)'),
             ('target_row', TKAP, 'kümülatif hedef satır (kırpmalı)'), ('intact', dict(alpha=1.0), 'T5 seçici α=1')]
    for dyn, TF in DYN:
        print(f"\n## {dyn} TF={TF}\n"); print(X.HDR); cfg()
        for cell, prm, lab in cells:
            print(X.run_cell(cell, prm, lab, dyn, TF), flush=True)
    print("\n## T3a. Eşleşmiş atamalar (atama − aynı etkin α'lı dengeli) ve T4. Tek bölge (telafisize göre)\n")
    perms = list(permutations(SCH)); singles = {'yalnız R1': (1, 0, 0), 'yalnız R2': (0, 1, 0), 'yalnız R3': (0, 0, 1)}
    for dyn, TF in DYN:
        dif = {a: [] for a in perms}; sv = {k: [] for k in singles}; base = []
        for seed in E.SEEDS:
            P, W0 = E.build(seed); T = (TF or 1) * np.median(np.abs(W0 @ E.cues(P, 0)))
            acc = {a: [] for a in perms}; sacc = {k: [] for k in singles}; b = []
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep)
                Wnc = assign_W(W0, m, (0, 0, 0)); L0, Lnc = np.abs(W0).sum(), np.abs(Wnc).sum()
                onc = E.overlap(retr(Wnc, cu, dyn, T, rep), P); b.append(onc)
                for a in perms:
                    W = assign_W(W0, m, a); e = (np.abs(W).sum() - Lnc) / (L0 - Lnc); Wb = assign_W(W0, m, (e,) * 3)
                    acc[a].append(E.overlap(retr(W, cu, dyn, T, rep), P) - E.overlap(retr(Wb, cu, dyn, T, rep), P))
                for k, a in singles.items():
                    sacc[k].append(E.overlap(retr(assign_W(W0, m, a), cu, dyn, T, rep), P) - onc)
            for a in perms: dif[a].append(np.mean(acc[a]))
            for k in singles: sv[k].append(np.mean(sacc[k]))
            base.append(np.mean(b))
        print(f"\n### {dyn} TF={TF} (telafisiz ovl {np.mean(base):.4f})\n\n| atama (R1,R2,R3) | Δ ort | %95 GA | üst sınır | <0 olan ağ |\n|---|---|---|---|---|")
        for a in perms:
            x = np.array(dif[a]); print(f"| {a} | {x.mean():+.4f} | ± {ci(x):.4f} | {x.mean() + ci(x):+.4f} | {(x < 0).sum()}/{n} |")
        print("\n| tek bölge α=1 | telafisize göre | %95 GA | üst sınır | <0 olan ağ |\n|---|---|---|---|---|")
        for k in singles:
            x = np.array(sv[k]); print(f"| {k} | {x.mean():+.4f} | ± {ci(x):.4f} | {x.mean() + ci(x):+.4f} | {(x < 0).sum()}/{n} |", flush=True)
