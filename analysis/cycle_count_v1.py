"""
cycle_count_v1.py — Senkron sign dinamiğinde yakınsama sayımı (hakem/denetçi talebi, v25).
Her ipucu (sütun) için 50 senkron güncelleme sonunda: sabit nokta / 2'li döngü / diğer.
Ana koşu ile aynı ağlar, maskeler, ipuçları ve operatörler (exp5_v1.py, exp2_v1.order_W).
50 güncelleme her zaman koşulur: sabit noktadaki sütunlar sabit kalır, diğerleri ana kodda da
50'ye kadar güncellenirdi; dolayısıyla son durumlar E.retrieve ile aynıdır (aşağıda kontrol edilir).
Kullanım: python cycle_count_v1.py [NNET] [NREP]
"""
import sys
import numpy as np
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
_s = sys.argv; sys.argv = ['x', str(NNET), str(NREP), 'none']
import exp1_v4 as E
import exp2_v1 as X
sys.argv = _s
SCH = (1, .85, .7); TKAP = dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)); CAL = dict(dstar=.35, kappa=8)


def run_full(W, S, it=50):
    rl = np.abs(W).sum(1)[:, None]; hist = [S]
    for _ in range(it):
        h = W @ S; new = np.sign(h); tie = np.abs(h) <= E.TOL * rl
        new[tie] = S[tie] if E.CFG['tie'] == 'keep' else 1
        S = new; hist.append(S)
    return hist


def classify(W, cu):
    hist = run_full(W, cu.copy()); a, b, c = hist[-1], hist[-2], hist[-3]
    fixed = np.all(a == b, 0); cyc2 = (~fixed) & np.all(a == c, 0); other = ~(fixed | cyc2)
    ref = E.retrieve(W, cu.copy()); same = np.array_equal(ref, a)
    return fixed, cyc2, other, a, b, same


if __name__ == "__main__":
    E.set_cfg(homog=True, p_del=0.42)
    cells = [('none', {}, 'no compensation'), ('const', dict(alpha=1.0), 'damaged, constant alpha=1'),
             ('sched', dict(sched=SCH), 'damaged, decreasing'), ('dglob', CAL, 'damaged, alpha(d)'),
             ('target_row', TKAP, 'cumulative target'), ('unif_s', dict(sched=SCH), 'uniform, decreasing'),
             ('intact', dict(alpha=1.0), 'selective, alpha=1')]
    print(f"# cycle_count_v1 — homojen, p_del=0.42, sign dinamiği; {len(E.SEEDS)} ağ × {NREP} tekrar × K={E.K} ipucu\n")
    tot = dict(n=0, fixed=0, cyc=0, other=0)
    # hasarsız ağ
    f = c = o = n = 0
    for seed in E.SEEDS:
        P, W0 = E.build(seed)
        for rep in range(NREP):
            fx, cy, ot, *_ , same = classify(W0, E.cues(P, rep)); assert same
            f += fx.sum(); c += cy.sum(); o += ot.sum(); n += fx.size
    print(f"| hücre | ipucu sayısı | sabit nokta | 2'li döngü | diğer | döngüde |m50−m49| ort |\n|---|---|---|---|---|---|")
    print(f"| undamaged | {n} | {f/n:.4%} | {c/n:.4%} | {o/n:.4%} | — |")
    for cell, prm, lab in cells:
        f = c = o = n = 0; dm = []
        for seed in E.SEEDS:
            P, W0 = E.build(seed); nz0 = W0 != 0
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
                for pp in E.PERMS:
                    W = X.order_W(W0, nz0, pp, m, cell, pr)
                    fx, cy, ot, a, b, same = classify(W, cu); assert same
                    f += fx.sum(); c += cy.sum(); o += ot.sum(); n += fx.size
                    if cy.any():
                        ma = np.sum(a[:, cy] * P.T[:, cy], 0) / E.N; mb = np.sum(b[:, cy] * P.T[:, cy], 0) / E.N
                        dm.extend(np.abs(ma - mb))
        dms = f"{np.mean(dm):.4f}" if dm else "—"
        print(f"| {lab} | {n} | {f/n:.4%} | {c/n:.4%} | {o/n:.4%} | {dms} |", flush=True)
        tot['n'] += n; tot['fixed'] += f; tot['cyc'] += c; tot['other'] += o
    print(f"\nToplam (hasarlı hücreler): {tot['n']} ipucu; sabit nokta {tot['fixed']/tot['n']:.4%}, "
          f"2'li döngü {tot['cyc']/tot['n']:.4%}, diğer {tot['other']/tot['n']:.4%}")
