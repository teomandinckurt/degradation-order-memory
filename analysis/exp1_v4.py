"""
exp1_v4.py — İlk deney + kontroller (freeze düzeltildi), tek dosya (exp1_v1 ana hücreleri + exp1_v2 kontrolleri + kalibre hücre)
=============================================================================
Çekirdek exp1_v1 ile aynı. Ayarlanabilir: bölge boyutları, bağlantı ölçeklemesi (cs) heterojen/homojen,
zayıflatma (WEAK), silme oranı (P_DEL), eşitlik kuralı (TIE: 'plus1' | 'keep'),
açık tanımı (DEF: 'total' = silme+zayıflatma L1 kaybı | 'del' = yalnız silmeden gelen L1 kaybı),
kümülatif hedefte kırpma (CLIP: 'clip' f>=1, yani kırpılan satırın bloğu hasarlı değerinde |
'free' f<1 serbest, negatif telafi; f>=0 ile işaret korunur | 'freeze' kırpılan satırın bloğu W0*maske değerinde sabit; silinen sinapslar dirilmez).

Bölümler:
  A  Eşitlik kuralı: 'keep' ile ana hücreler
  B  Kırpma testi: kümülatif hedef × {clip, free, freeze}; kırpılan satırların bölge/evre dağılımı
  C  Açık tanımı: yalnız silmeden gelen açık
  D  Boyut / bağlantı ayrıştırması: eşit boyut + heterojen cs; orijinal boyut + homojen cs
  E  Hafif hasar: p_del = 0.29 (lamina V)
  F  α(d) kalibrasyonu (b): zayıflatma kapalı, etkin α'nın üç veri noktasına uyumu
Kullanım: python exp1_v2.py [NNET] [NREP]
"""
import numpy as np
from itertools import permutations
from collections import Counter
import sys, time

N = 500; K = 60; NOISE = 0.10; TOL = 1e-12
REGS = ['R1', 'R2', 'R3']
PERMS = list(permutations(REGS)); NAMES = ['→'.join(p) for p in PERMS]
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
SEEDS = [42] + list(range(1, NNET))
CSV = {('R1', 'R1'): 2.0, ('R2', 'R2'): 1.5, ('R3', 'R3'): 0.8, ('R1', 'R2'): 1.8, ('R1', 'R3'): 1.2, ('R2', 'R3'): 0.6}

CFG = {}


def set_cfg(sizes=(75, 175, 250), homog=False, weak=0.5, p_del=0.42, tie='plus1', defn='total', clip='clip'):
    global R
    a, b, _ = sizes
    R = {'R1': np.arange(0, a), 'R2': np.arange(a, a + b), 'R3': np.arange(a + b, N)}
    CFG.update(sizes=sizes, homog=homog, weak=weak, p_del=p_del, tie=tie, defn=defn, clip=clip)


def build(seed):
    rng = np.random.RandomState(seed)
    P = np.sign(rng.randn(K, N)); P[P == 0] = 1
    cs = np.ones((N, N))
    if not CFG['homog']:
        for (a, b), x in CSV.items():
            cs[np.ix_(R[a], R[b])] = x; cs[np.ix_(R[b], R[a])] = x
    W0 = (P.T @ P) / N * cs; np.fill_diagonal(W0, 0)
    return P, W0


def cues(P, rep):
    rng = np.random.RandomState(1000 + rep); c = P.copy(); c[rng.rand(K, N) < NOISE] *= -1
    return c.T.astype(float)


def retrieve(W, S, it=50):
    rl = np.abs(W).sum(1)[:, None]
    for _ in range(it):
        h = W @ S; new = np.sign(h); tie = np.abs(h) <= TOL * rl
        new[tie] = S[tie] if CFG['tie'] == 'keep' else 1
        if np.array_equal(new, S):
            return new
        S = new
    return S


def overlap(F, P):
    return float(np.mean(np.sum(F * P.T, 0) / (np.linalg.norm(F, axis=0) * np.sqrt(N))))


def colmasks(seed):
    rng = np.random.default_rng(seed); out = {}
    for r in REGS:
        m = np.ones((N, len(R[r])), bool); m[rng.random(m.shape) < CFG['p_del']] = False; out[r] = m
    return out


def rm_eta(res):
    k, n = res.shape; g = res.mean()
    SSb = n * np.sum((res.mean(1) - g) ** 2); SSs = k * np.sum((res.mean(0) - g) ** 2)
    SSe = np.sum((res - g) ** 2) - SSb - SSs
    return SSb / (SSb + SSe) if SSe > 1e-30 else 0.0


def damage_col(W, r, m, weak=None):
    weak = CFG['weak'] if weak is None else weak
    Wd = W.copy(); c = R[r]; Wd[:, c] = Wd[:, c] * weak * m[r]; np.fill_diagonal(Wd, 0); return Wd


def comp_block(Wp, Wd, cols, alpha, r=None, m=None):
    if CFG['defn'] == 'del' and r is not None:      # açık yalnız silmeden: zayıflatılmış-ama-silinmemiş blokla fark
        Wweak = Wp.copy(); Wweak[:, R[r]] *= CFG['weak']; np.fill_diagonal(Wweak, 0)
        d = np.abs(Wweak).sum(1) - np.abs(Wd).sum(1)
    else:
        d = np.abs(Wp).sum(1) - np.abs(Wd).sum(1)
    s = np.abs(Wd[:, cols]).sum(1)
    alpha = np.broadcast_to(alpha, (N,)); f = np.ones(N); ok = (s > 0) & (d > 0)
    f[ok] = 1 + alpha[ok] * d[ok] / s[ok]
    Wc = Wd.copy(); Wc[:, cols] *= f[:, None]; np.fill_diagonal(Wc, 0); return Wc


def alpha_fun(d, dstar, kappa):
    return np.clip(1 - kappa * (d - dstar), 0, 1)


def del_frac(nz0, m, damaged):
    lost = np.zeros(N)
    for r in damaged:
        lost += (nz0[:, R[r]] & ~m[r]).sum(1)
    return lost / nz0.sum(1)


def run_order(W0, nz0, perm, m, cell, prm, log=None):
    W = W0.copy(); done = []
    for k, r in enumerate(perm):
        Wp = W; Wd = damage_col(W, r, m); done.append(r)
        if cell == 'region':
            W = comp_block(Wp, Wd, R[r], prm['amap'][r], r, m)
        elif cell == 'const':
            W = comp_block(Wp, Wd, R[r], prm['alpha'], r, m)
        elif cell == 'sched':
            W = comp_block(Wp, Wd, R[r], prm['sched'][k], r, m)
        elif cell == 'intact':
            W = comp_block(Wp, Wd, np.setdiff1d(np.arange(N), R[r]), prm['alpha'], r, m)
        elif cell in ('dglob', 'drow'):
            dfr = del_frac(nz0, m, done); d = np.full(N, dfr.mean()) if cell == 'dglob' else dfr
            W = comp_block(Wp, Wd, R[r], alpha_fun(d, prm['dstar'], prm['kappa']), r, m)
        elif cell in ('target_glob', 'target_row'):
            dfr = del_frac(nz0, m, done); d = np.full(N, dfr.mean()) if cell == 'target_glob' else dfr
            al = alpha_fun(d, prm['dstar'], prm['kappa'])
            L0 = np.abs(W0).sum(1); Lnc = np.abs(prm['nocomp'](frozenset(done))).sum(1)
            T = L0 - (1 - al) * (L0 - Lnc)
            s = np.abs(Wd[:, R[r]]).sum(1); other = np.abs(Wd).sum(1) - s
            f = np.ones(N); ok = s > 0; f[ok] = (T[ok] - other[ok]) / s[ok]
            low = ok & (f < 1)
            if log is not None:
                log[(r, k)] += int(low.sum())
            W = Wd.copy()
            if CFG['clip'] == 'clip':
                f = np.maximum(f, 1)
            elif CFG['clip'] == 'free':
                f = np.maximum(f, 0)              # negatif telafi serbest (işaret değişimi yok)
            W[:, R[r]] *= f[:, None]
            if CFG['clip'] == 'freeze':
                W[np.ix_(low, R[r])] = (W0[:, R[r]] * m[r])[low]      # kırpılan satır: blok, silinmiş sinapslar hariç W0 değerinde (maske korunur)
                W[np.ix_(~low, R[r])] = Wd[np.ix_(~low, R[r])] * f[~low, None]
            np.fill_diagonal(W, 0)
    return W


def run_cell(cell, prm, label):
    t0 = time.time(); deltas, etas, ovls, best, worst, effa = [], [], [], [], [], []
    log = Counter()
    for seed in SEEDS:
        P, W0 = build(seed); nz0 = W0 != 0; res = np.zeros((6, NREP))
        for rep in range(NREP):
            m = colmasks(5000 + rep + 100 * seed); cu = cues(P, rep); cache = {}
            def nocomp(S, W0=W0, m=m, cache=cache):
                if S not in cache:
                    W = W0.copy()
                    for r in REGS:
                        if r in S: W = damage_col(W, r, m)
                    cache[S] = W
                return cache[S]
            pr = dict(prm, nocomp=nocomp)
            for pi, pp in enumerate(PERMS):
                W = run_order(W0, nz0, pp, m, cell, pr, log)
                if rep == 0 and pi == 0:
                    Wnc = nocomp(frozenset(REGS)); L0 = np.abs(W0).sum(); Lnc = np.abs(Wnc).sum()
                    effa.append((np.abs(W).sum() - Lnc) / (L0 - Lnc))
                res[pi, rep] = overlap(retrieve(W, cu.copy()), P)
        c = res.mean(1); deltas.append(c.max() - c.min()); etas.append(rm_eta(res)); ovls.append(res.mean())
        best.append(NAMES[c.argmax()]); worst.append(NAMES[c.argmin()])
    deltas = np.array(deltas); n = len(deltas)
    tcrit = {12: 2.201, 6: 2.571, 4: 3.182, 3: 4.303, 2: 12.706}.get(n, 1.96)
    ci = tcrit * deltas.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
    o = dict(label=label, ovl=np.mean(ovls), dmean=deltas.mean(), dci=ci, dmin=deltas.min(), dmax=deltas.max(),
             eta=np.mean(etas), best=Counter(best).most_common(2), worst=Counter(worst).most_common(2),
             effa=np.mean(effa), sec=time.time() - t0, log=log)
    return o


HDR = ("| hücre | ovl | Δ ort ± %95 GA | Δ [min, maks] | η² ort | en iyi (ilk 2) | en kötü (ilk 2) | etkin α (doku) |\n"
       "|---|---|---|---|---|---|---|---|")


def fmt(o):
    return (f"| {o['label']} | {o['ovl']:.4f} | {o['dmean']:.4f} ± {o['dci']:.4f} | [{o['dmin']:.4f}, {o['dmax']:.4f}] | "
            f"{o['eta']:.3f} | {o['best']} | {o['worst']} | {o['effa']:.3f} |")


def kap(dstar, p=0.42, target=0.74):
    return (1 - target) / (p - dstar)


if __name__ == "__main__":
    print(f"# exp1_v4 — ilk deney + kontroller. {NNET} ağ × {NREP} tekrar; null E[η²]≈{1/NREP:.3f}. "
          f"Varsayılan: boyut 75/175/250, heterojen cs, zayıflatma 0.5, p_del 0.42, eşitlik '+1', açık 'total'.\n")

    # ---------------- 0  ana hücreler
    print("## 0. Ana hücreler (eşitlik '+1')\n"); print(HDR)
    set_cfg()
    for cell, prm, lab in [('const', dict(alpha=0.0), 'telafi yok'), ('const', dict(alpha=1.0), 'sabit α=1'),
                           ('const', dict(alpha=0.5), 'sabit α=0.5'), ('sched', dict(sched=(1, .85, .7)), 'azalan α_k'),
                           ('region', dict(amap={'R1': 1.0, 'R2': .85, 'R3': .7}), 'bölgeye özgü α_r sabit')]:
        print(fmt(run_cell(cell, prm, lab)), flush=True)
    for dstar in (0.10, 0.20, 0.30):
        for cell in ('dglob', 'drow'):
            print(fmt(run_cell(cell, dict(dstar=dstar, kappa=kap(dstar)), f'artımlı α(d) {cell} d*={dstar}')), flush=True)
    print(fmt(run_cell('intact', dict(alpha=1.0), 'seçici α=1')), flush=True)
    P, W0 = build(42); nz0 = W0 != 0; m = colmasks(5000 + 100 * 42)
    regW = [run_order(W0, nz0, PERMS[0], m, 'region', dict(amap=dict(zip(REGS, v)))) for v in permutations((1, .85, .7))]
    schW = [run_order(W0, nz0, pp, m, 'sched', dict(sched=(1, .85, .7))) for pp in PERMS]
    print("\nAzalan α_k ↔ α_r permütasyonları, her sıra için en yakın matrise maks |ΔW|: "
          + ", ".join(f"{min(np.max(np.abs(a - b)) for b in regW):.1e}" for a in schW))
    print("\n## 0b. Veriye kalibre α(d) (d*=0.35, κ=8; F bölümünden)\n"); print(HDR)
    for weak in (0.5, 1.0):
        for cell in ('dglob', 'drow'):
            set_cfg(weak=weak); print(fmt(run_cell(cell, dict(dstar=.35, kappa=8), f'kalibre {cell}, zayıflatma={weak}')), flush=True)

    # ---------------- A
    print("## A. Eşitlik kuralı = 'durumu koru' (keep)\n"); print(HDR)
    set_cfg(tie='keep')
    for cell, prm, lab in [('const', dict(alpha=1.0), 'sabit α=1'), ('sched', dict(sched=(1, .85, .7)), 'azalan α_k'),
                           ('dglob', dict(dstar=.2, kappa=kap(.2)), 'artımlı α(d) global d*=0.2'),
                           ('drow', dict(dstar=.2, kappa=kap(.2)), 'artımlı α(d_i) satır d*=0.2'),
                           ('intact', dict(alpha=1.0), 'seçici α=1')]:
        print(fmt(run_cell(cell, prm, lab)), flush=True)

    # ---------------- B
    print("\n## B. Kırpma testi (kümülatif hedef, d*=0.2, eşitlik '+1')\n"); print(HDR)
    logs = {}
    for cl in ['clip', 'free', 'freeze']:
        set_cfg(clip=cl)
        for cell in ['target_glob', 'target_row']:
            o = run_cell(cell, dict(dstar=.2, kappa=kap(.2)), f'{cell} / {cl}'); print(fmt(o), flush=True)
            if cl == 'clip': logs[cell] = o['log']
    for cell, lg in logs.items():
        tot = sum(lg.values()) or 1
        print(f"\n{cell}: hedefin altında kalan (f<1) satır sayısı, bölge×evre (toplam, tüm sıralar/ağlar/tekrarlar): "
              + ", ".join(f"{r}@evre{k+1}: {v}" for (r, k), v in sorted(lg.items(), key=lambda x: (x[0][1], x[0][0]))))

    # ---------------- C
    print("\n## C. Açık yalnız silmeden (zayıflatma telafi edilmiyor)\n"); print(HDR)
    set_cfg(defn='del')
    for cell, prm, lab in [('sched', dict(sched=(1, .85, .7)), 'azalan α_k / açık=silme'),
                           ('dglob', dict(dstar=.2, kappa=kap(.2)), 'artımlı α(d) global d*=0.2 / açık=silme')]:
        print(fmt(run_cell(cell, prm, lab)), flush=True)

    # ---------------- D
    print("\n## D. Boyut / bağlantı ayrıştırması\n"); print(HDR)
    for sizes, homog, tag in [((167, 167, 166), False, 'eşit boyut + heterojen cs'), ((75, 175, 250), True, 'orijinal boyut + homojen cs')]:
        set_cfg(sizes=sizes, homog=homog)
        for cell, prm, lab in [('sched', dict(sched=(1, .85, .7)), 'azalan α_k'),
                               ('dglob', dict(dstar=.2, kappa=kap(.2)), 'artımlı α(d) global d*=0.2'),
                               ('intact', dict(alpha=1.0), 'seçici α=1')]:
            print(fmt(run_cell(cell, prm, f'{tag}: {lab}')), flush=True)

    # ---------------- E
    print("\n## E. Hafif hasar p_del = 0.29\n"); print(HDR)
    set_cfg(p_del=0.29)
    for cell, prm, lab in [('const', dict(alpha=0.0), 'telafi yok'), ('const', dict(alpha=1.0), 'sabit α=1'),
                           ('sched', dict(sched=(1, .85, .7)), 'azalan α_k'),
                           ('dglob', dict(dstar=.1, kappa=kap(.1, p=0.29, target=0.74)), 'artımlı α(d) global d*=0.1'),
                           ('target_row', dict(dstar=.1, kappa=kap(.1, p=0.29, target=0.74)), 'kümülatif hedef satır d*=0.1'),
                           ('intact', dict(alpha=1.0), 'seçici α=1')]:
        print(fmt(run_cell(cell, prm, lab)), flush=True)

    # ---------------- F
    print("\n## F. α(d) kalibrasyonu (b): zayıflatma kapalı, artımlı α(d) global; doku düzeyi etkin α\n")
    print("Veri: (d=0.29, α≈1.07) lamina V; (0.35, ≈1.14) biyopsi; (0.42, ≈0.74) lamina III.\n")
    print("| d* | κ | etkin α @ p=0.29 | @ p=0.35 | @ p=0.42 | kare hata (α>1 veri 1'e kırpılmış) |\n|---|---|---|---|---|---|")
    data = {0.29: 1.0, 0.35: 1.0, 0.42: 0.74}
    best = None
    for dstar in (0.25, 0.30, 0.35):
        for kappa in (1, 2, 4, 8, 16):
            vals = {}
            for p in (0.29, 0.35, 0.42):
                set_cfg(weak=1.0, p_del=p); ea = []
                for seed in SEEDS[:3]:
                    P, W0 = build(seed); nz0 = W0 != 0; m = colmasks(5000 + 100 * seed)
                    W = run_order(W0, nz0, PERMS[0], m, 'dglob', dict(dstar=dstar, kappa=kappa))
                    Wnc = W0.copy()
                    for r in REGS: Wnc = damage_col(Wnc, r, m)
                    L0, Lnc = np.abs(W0).sum(), np.abs(Wnc).sum(); ea.append((np.abs(W).sum() - Lnc) / (L0 - Lnc))
                vals[p] = np.mean(ea)
            sse = sum((vals[p] - data[p]) ** 2 for p in vals)
            if best is None or sse < best[0]: best = (sse, dstar, kappa)
            print(f"| {dstar} | {kappa} | {vals[0.29]:.3f} | {vals[0.35]:.3f} | {vals[0.42]:.3f} | {sse:.4f} |", flush=True)
    print(f"\nEn iyi uyum: d*={best[1]}, κ={best[2]} (SSE {best[0]:.4f}). Not: etkin α sıraya bağlı; burada R1→R2→R3 sırası, 3 ağ.")
