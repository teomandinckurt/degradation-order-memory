"""audit_exp5_v1.py — exp5 denetimi (sign, homojen, p_del=0.42).
(a) T3b ve diğer iz hücreleri için permütasyon null'ı: her tekrarda 6 sıra etiketi karıştırılır -> gürültü tabanı Δ.
(b) T4 tek bölge: eşleştirilmiş farklar R3−R1, R3−R2, R2−R1 (ağlar üzerinden %95 GA).
Kullanım: python -I audit_exp5_v1.py <repo/analysis yolu> [NREP] [p_del]"""
import sys, time
sys.path.insert(0, sys.argv[1]); NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
PDEL = float(sys.argv[3]) if len(sys.argv) > 3 else 0.42
TF = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
_s = sys.argv; sys.argv = ['x', '12', str(NREP), 'none']
import numpy as np
from scipy import stats
import exp1_v4 as E, exp2_v1 as X
sys.argv = _s
E.set_cfg(homog=True, p_del=PDEL)
SCH = (1, .85, .7); n = len(E.SEEDS); tc = stats.t.ppf(.975, n - 1)
ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(n)
rng = np.random.default_rng(123); NPERM = 500
cells = [('sched', dict(sched=SCH), 'T3b hasarlı azalan α_k'), ('dglob', dict(dstar=.35, kappa=8), 'α(d)'),
         ('target_row', dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)), 'kümülatif hedef'), ('intact', dict(alpha=1.0), 'seçici α=1')]
import os
if os.environ.get('CELLS')=='unif': cells=[('unif', dict(alpha=0.5), 'uniform sabit α=0.5'), ('unif_s', dict(sched=SCH), 'uniform azalan α_k')]
print(f"# null, TF={TF or 'sign'}, p_del={PDEL}, {n} ağ × {NREP}, NPERM={NPERM}\n")
print("| hücre | gözlenen Δ | null Δ ort | gözlenen − null ± GA | gözlenen > null %95 yüzdelik (ağ) |\n|---|---|---|---|---|")
for cell, prm, lab in cells:
    obs, nul, exc = [], [], 0
    for seed in E.SEEDS:
        P, W0 = E.build(seed); nz0 = W0 != 0; res = np.zeros((6, NREP)); T = TF * np.median(np.abs(W0 @ E.cues(P, 0)))
        for rep in range(NREP):
            m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
            def nocomp(S, W0=W0, m=m, cache=cache):
                if S not in cache:
                    W = W0.copy()
                    for r in E.REGS:
                        if r in S: W = E.damage_col(W, r, m)
                    cache[S] = W
                return cache[S]
            for pi, pp in enumerate(E.PERMS):
                Wx = X.order_W(W0, nz0, pp, m, cell, dict(prm, nocomp=nocomp)); res[pi, rep] = E.overlap(E.retrieve(Wx, cu.copy()) if TF == 0 else X.ret_hb(Wx, cu.copy(), T, 7 + rep), P)
        c = res.mean(1); d = c.max() - c.min(); obs.append(d)
        nd = np.empty(NPERM)
        for k in range(NPERM):
            sh = np.array([rng.permutation(res[:, j]) for j in range(NREP)]).T; cc = sh.mean(1); nd[k] = cc.max() - cc.min()
        nul.append(nd.mean()); exc += d > np.quantile(nd, .95)
    o, u = np.array(obs), np.array(nul)
    print(f"| {lab} | {o.mean():.4f} | {u.mean():.4f} | {(o-u).mean():+.4f} ± {ci(o-u):.4f} | {exc}/{n} |", flush=True)
