"""
long_horizon_v1.py — Uzun ufuk kontrolü (v27; hakem 2. tur, denetçi triyaj v2).
Homojen, p_del=0.42, 12 ağ × 10 tekrar, ana koşuyla aynı ağlar/maskeler/ipuçları/tohumlar.
Kipler:
  sign   : 4 hücre (hasarlı-azalan, α(d), kümülatif hedef, seçici α=1), sign dinamiği.
           50 ve 200 senkron güncellemede ham Δ ve net iz (aynı permütasyonlar, 500/ağ),
           ağ başına Δ200−Δ50 (ort ± %95 GA). 50. ve 200. adımda ipucu sınıfları (sabit/2'li döngü/diğer)
           ve sınıf başına ortalama overlap (denetçi önerisi: döngüdekiler örüntüye ne kadar yakın?).
  hb     : hasarlı-azalan, ısı banyosu TF=0.1, 50 ve 200 güncelleme (aynı RNG dizisi; 50. adım ana kodla aynı).
  period : hasarlı-azalan, sign, 500 güncelleme, tekrar 0, 12 ağ × 6 sıra × 60 ipucu; periyot ≤ 10.
  e      : her atamanın gerçek etkin telafisi e (12 ağ × 10 tekrar ortalaması), hasarlı kural.
  hbdrift: ısı banyosu TF=0.1'de ortalama overlap 50/100/200 adımda (hasarlı-azalan, 6 sıra; ve hasarsız ağ),
           ilk 4 ağ × 3 tekrar — 50 adımda durağan değere varılıp varılmadığı.
Kullanım: python long_horizon_v1.py <kip> [NNET] [NREP]
"""
import sys
import numpy as np
from itertools import permutations
from scipy import stats
MODE = sys.argv[1]
NNET = int(sys.argv[2]) if len(sys.argv) > 2 else 12
NREP = int(sys.argv[3]) if len(sys.argv) > 3 else 10
_s = sys.argv; sys.argv = ['x', str(NNET), str(NREP), 'none']
import exp1_v4 as E
import exp2_v1 as X
sys.argv = _s
SCH = (1, .85, .7); TKAP = dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)); CAL = dict(dstar=.35, kappa=8)
NPERM = 500


def sign_steps(W, S, keep):
    """Senkron sign dinamiği (ana koddaki eşitlik kuralı ile); keep içindeki adımlarda durum kaydı."""
    rl = np.abs(W).sum(1)[:, None]; out = {0: S}
    for t in range(1, max(keep) + 1):
        h = W @ S; new = np.sign(h); tie = np.abs(h) <= E.TOL * rl
        new[tie] = S[tie] if E.CFG['tie'] == 'keep' else 1
        S = new
        if t in keep: out[t] = S
    return out


def hb_steps(W, S, T, seed, keep):
    rng = np.random.default_rng(seed); out = {}
    for t in range(1, max(keep) + 1):
        h = W @ S; p = 1 / (1 + np.exp(np.clip(-2 * h / T, -50, 50)))
        S = np.where(rng.random(S.shape) < p, 1., -1.)
        if t in keep: out[t] = S
    return out


def colovl(S, P):
    return np.sum(S * P.T, 0) / E.N


def W_for(W0, nz0, pp, m, cell, prm, cache):
    def nocomp(Sset, W0=W0, m=m, cache=cache):
        if Sset not in cache:
            W = W0.copy()
            for r in E.REGS:
                if r in Sset: W = E.damage_col(W, r, m)
            cache[Sset] = W
        return cache[Sset]
    return X.order_W(W0, nz0, pp, m, cell, dict(prm, nocomp=nocomp))


def net_pair(resA, resB, rng):
    """Aynı permütasyonlarla iki adımın gözlenen Δ'sı ve null ortalaması."""
    out = []
    for res in (resA, resB):
        c = res.mean(1); out.append(c.max() - c.min())
    nd = np.zeros((2, NPERM))
    for k in range(NPERM):
        idx = [rng.permutation(6) for _ in range(NREP)]
        for a, res in enumerate((resA, resB)):
            sh = np.array([res[idx[j], j] for j in range(NREP)]).T; cc = sh.mean(1); nd[a, k] = cc.max() - cc.min()
    return out[0], nd[0].mean(), out[1], nd[1].mean()


if __name__ == "__main__":
    E.set_cfg(homog=True, p_del=0.42); n = len(E.SEEDS); tc = stats.t.ppf(0.975, n - 1)
    ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(n)
    f = lambda x: f"{np.mean(x):+.4f} ± {ci(x):.4f}"
    if MODE in ('sign', 'hb'):
        if MODE == 'sign':
            cells = [('sched', dict(sched=SCH), 'damaged, decreasing'), ('dglob', CAL, 'damaged, alpha(d)'),
                     ('target_row', TKAP, 'cumulative target'), ('intact', dict(alpha=1.0), 'selective, alpha=1')]
        else:
            cells = [('sched', dict(sched=SCH), 'damaged, decreasing (heat-bath TF=0.1)')]
        print(f"# long_horizon_v1 {MODE} — homojen, p_del=0.42; {n} ağ × {NREP} tekrar; NPERM={NPERM}\n")
        print("| hücre | ham Δ50 | ham Δ200 | ham Δ200−Δ50 (ağ başına) | net 50 | net 200 | net 200−50 (ağ başına) |\n|---|---|---|---|---|---|---|")
        cls_rows = []
        for cell, prm, lab in cells:
            rng = np.random.default_rng(123)
            r50, r200, n50, n200 = [], [], [], []
            cls = {t: dict(fixed=[], cyc=[], other=[]) for t in (50, 200)}
            for seed in E.SEEDS:
                P, W0 = E.build(seed); nz0 = W0 != 0
                T = 0.1 * np.median(np.abs(W0 @ E.cues(P, 0)))
                A = np.zeros((6, NREP)); B = np.zeros((6, NREP))
                for rep in range(NREP):
                    m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                    for pi, pp in enumerate(E.PERMS):
                        W = W_for(W0, nz0, pp, m, cell, prm, cache)
                        if MODE == 'sign':
                            st = sign_steps(W, cu.copy(), {48, 49, 50, 198, 199, 200})
                            for t in (50, 200):
                                a, b, c = st[t], st[t - 1], st[t - 2]
                                fx = np.all(a == b, 0); cy = (~fx) & np.all(a == c, 0); ot = ~(fx | cy); ov = colovl(a, P)
                                cls[t]['fixed'].extend(ov[fx]); cls[t]['cyc'].extend(ov[cy]); cls[t]['other'].extend(ov[ot])
                            ref = E.retrieve(W, cu.copy()); assert np.array_equal(ref, st[50])
                        else:
                            st = hb_steps(W, cu.copy(), T, 7 + rep, {50, 200})
                            ref = X.ret_hb(W, cu.copy(), T, 7 + rep); assert np.array_equal(ref, st[50])
                        A[pi, rep] = E.overlap(st[50], P); B[pi, rep] = E.overlap(st[200], P)
                a50, u50, a200, u200 = net_pair(A, B, rng)
                r50.append(a50); r200.append(a200); n50.append(a50 - u50); n200.append(a200 - u200)
            r50, r200, n50, n200 = map(np.array, (r50, r200, n50, n200))
            print(f"| {lab} | {r50.mean():.4f} | {r200.mean():.4f} | {f(r200 - r50)} | {n50.mean():.4f} | {n200.mean():.4f} | {f(n200 - n50)} |", flush=True)
            if MODE == 'sign':
                for t in (50, 200):
                    tot = sum(len(v) for v in cls[t].values())
                    cls_rows.append(f"| {lab} | {t} | " + " | ".join(
                        f"{len(cls[t][k]) / tot:.1%} ({np.mean(cls[t][k]):.3f})" if cls[t][k] else "0% (—)" for k in ('fixed', 'cyc', 'other')) + " |")
        if cls_rows:
            print("\n## İpucu sınıfları: oran (sınıftaki ortalama overlap)\n\n| hücre | adım | sabit nokta | 2'li döngü | diğer |\n|---|---|---|---|---|")
            print("\n".join(cls_rows))
    elif MODE == 'period':
        per = {}
        for seed in E.SEEDS:
            P, W0 = E.build(seed); nz0 = W0 != 0; m = E.colmasks(5000 + 100 * seed); cu = E.cues(P, 0); cache = {}
            for pp in E.PERMS:
                W = W_for(W0, nz0, pp, m, 'sched', dict(sched=SCH), cache)
                st = sign_steps(W, cu.copy(), set(range(489, 501)))
                for j in range(E.K):
                    q = next((q for q in range(1, 11) if np.array_equal(st[500][:, j], st[500 - q][:, j])), None)
                    per[q] = per.get(q, 0) + 1
        tot = sum(per.values())
        print(f"# long_horizon_v1 period — hasarlı-azalan, sign, 500 güncelleme, tekrar 0, {n} ağ × 6 sıra × {E.K} ipucu = {tot}\n")
        for q in sorted(per, key=lambda x: (x is None, x)):
            print(f"- periyot {q if q else '>10 ya da periyodik değil'}: {per[q]} ({per[q] / tot:.2%})")
    elif MODE == 'hbdrift':
        o = {k: [] for k in (50, 100, 200)}; o0 = {k: [] for k in (50, 200)}
        for seed in E.SEEDS[:4]:
            P, W0 = E.build(seed); nz0 = W0 != 0; T = 0.1 * np.median(np.abs(W0 @ E.cues(P, 0)))
            for rep in range(3):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                st0 = hb_steps(W0, cu.copy(), T, 7 + rep, {50, 200})
                for k in (50, 200): o0[k].append(E.overlap(st0[k], P))
                for pp in E.PERMS:
                    W = W_for(W0, nz0, pp, m, 'sched', dict(sched=SCH), cache); st = hb_steps(W, cu.copy(), T, 7 + rep, {50, 100, 200})
                    for k in o: o[k].append(E.overlap(st[k], P))
        print("# long_horizon_v1 hbdrift — ısı banyosu TF=0.1, ilk 4 ağ × 3 tekrar\n")
        print("- hasarlı-azalan, 6 sıra, ortalama overlap: " + ", ".join(f"{k} adım {np.mean(v):.4f}" for k, v in o.items()))
        print("- hasarsız ağ, ortalama overlap: " + ", ".join(f"{k} adım {np.mean(v):.4f}" for k, v in o0.items()))
    elif MODE == 'e':
        print(f"# long_horizon_v1 e — hasarlı kural, her atamanın etkin telafisi e, {n} ağ × {NREP} tekrar\n")
        def assign_W(W0, m, a):
            W = W0.copy()
            for r, al in zip(E.REGS, a):
                Wp = W; Wd = E.damage_col(W, r, m); W = E.comp_block(Wp, Wd, E.R[r], al, r, m)
            return W  # exp5_v1.assign_W ile aynı
        acc = {a: [] for a in permutations(SCH)}
        for seed in E.SEEDS:
            P, W0 = E.build(seed)
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed)
                Wnc = assign_W(W0, m, (0, 0, 0)); L0, Lnc = np.abs(W0).sum(), np.abs(Wnc).sum()
                for a in acc:
                    acc[a].append((np.abs(assign_W(W0, m, a)).sum() - Lnc) / (L0 - Lnc))
        order_of = {}
        for pp in E.PERMS:
            a = [None] * 3
            for k, r in enumerate(pp): a[E.REGS.index(r)] = SCH[k]
            order_of[tuple(a)] = '→'.join(pp)
        for a in sorted(acc, key=lambda a: -np.mean(acc[a])):
            print(f"- {a} ({order_of.get(a, '?')}): e = {np.mean(acc[a]):.4f}")
