"""
exp1_v1.py — Ortak çekirdek + ilk deney (L8 v4, §6)
=====================================================
Model: N=500, K=60, bölgeler R1=75 / R2=175 / R3=250, v3'teki bağlantı ölçekleme matrisi cs.
Dinamik: senkron sign, eşitlikte +1, toleranslı eşitlik kuralı (|h| <= 1e-12 * ||W_i||_1 -> eşitlik).
Operatör: kolon bazlı (presinaptik, FAS): evre r'de W[:, r] *= 0.5 ve r sütunlarında olasılık p ile silme.
Kompensasyon (hasarlı bölme kuralı): evre r'de yalnız r sütunları ölçeklenir,
    f_i = 1 + alpha * (b_i - a_i) / s_i,   b = evre öncesi satır L1, a = hasar sonrası satır L1, s = r bloğunun L1'i.

Hücreler:
  C0  sabit alpha (1.0 ve 0.5)                      -> P4 gereği tahmin Δ = 0
  C1  azalan alpha_k = (1, .85, .70)                 -> + alpha_r permütasyonlarıyla matris eşitliği kontrolü
  C2  artımlı alpha(d), global d ve satır bazlı d_i (MERKEZ)
      alpha(d) = clip(1 - kappa*(d - d*), 0, 1),  d = kümülatif silinen sinaps oranı (sayım), d* ∈ {0.10, 0.20, 0.30}
  C3  kümülatif hedef (kontrol): r bloğu, satır L1'i = |W0_i|_1 * [1 - (1-alpha(d)) * lossfrac] olacak şekilde ölçeklenir;
      f >= 1 ile kırpılır; kırpılan satır sayısı raporlanır
  C4  karşılaştırma: seçici (sağlam-kaynak) kural alpha=1; iki fazlı operatör + hasarlı kural alpha=0.5

Çıktı: her hücre için ağ başına Δ (en iyi - en kötü sıra ortalaması), ağlar arası ortalama ve %95 GA,
en iyi / en kötü sıra frekansı, ortalama RM-η² (null beklenti 1/n_rep), ortalama overlap,
simülasyondaki kümülatif etkin alpha (doku düzeyi, kayıpla ağırlıklı).
"""
import numpy as np
from itertools import permutations
import sys, time

N = 500; K = 60; NOISE = 0.10
n1, n2 = 75, 175
R = {'R1': np.arange(0, n1), 'R2': np.arange(n1, n1 + n2), 'R3': np.arange(n1 + n2, N)}
REGS = ['R1', 'R2', 'R3']
PERMS = list(permutations(REGS)); NAMES = ['→'.join(p) for p in PERMS]
TOL = 1e-12
P_DEL = 0.42          # Scheff: ITG / lamina III kaybı ~%36-42; nihai silinen sinaps oranı
WEAK = 0.5            # FAS zayıflatması (işlevsel; sinaps sayısına dahil değil)
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
SEEDS = [42] + list(range(1, NNET))
TIE = sys.argv[3] if len(sys.argv) > 3 else 'plus1'   # 'plus1': eşitlikte +1 | 'keep': eşitlikte mevcut durumu koru


# ---------------------------------------------------------------- çekirdek
def build(seed):
    rng = np.random.RandomState(seed)
    P = np.sign(rng.randn(K, N)); P[P == 0] = 1
    cs = np.ones((N, N))
    v = {('R1', 'R1'): 2.0, ('R2', 'R2'): 1.5, ('R3', 'R3'): 0.8, ('R1', 'R2'): 1.8, ('R1', 'R3'): 1.2, ('R2', 'R3'): 0.6}
    for (a, b), x in v.items():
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
        if TIE == 'keep':
            new[tie] = S[tie]
        else:
            new[tie] = 1
        if np.array_equal(new, S):
            return new
        S = new
    return S


def overlap(F, P):
    return float(np.mean(np.sum(F * P.T, 0) / (np.linalg.norm(F, axis=0) * np.sqrt(N))))


def colmasks(seed):
    rng = np.random.default_rng(seed); out = {}
    for r in REGS:
        m = np.ones((N, len(R[r])), bool); m[rng.random(m.shape) < P_DEL] = False; out[r] = m
    return out


def rm_eta(res):
    k, n = res.shape; g = res.mean()
    SSb = n * np.sum((res.mean(1) - g) ** 2); SSs = k * np.sum((res.mean(0) - g) ** 2)
    SSe = np.sum((res - g) ** 2) - SSb - SSs
    return SSb / (SSb + SSe) if SSe > 1e-30 else 0.0


# ---------------------------------------------------------------- operatörler
def damage_col(W, r, m):
    Wd = W.copy(); c = R[r]
    Wd[:, c] = Wd[:, c] * WEAK * m[r]; np.fill_diagonal(Wd, 0); return Wd


def damage_twophase(W, r, m2):
    Wd = W.copy(); c = R[r]
    inc = np.zeros((N, N), bool); inc[c, :] = True; inc[:, c] = True
    Wd[inc] *= WEAK; Wd = Wd * m2[r]; np.fill_diagonal(Wd, 0); return Wd


def comp_block(Wp, Wd, cols, alpha):
    """alpha skaler ya da satır vektörü; yalnız cols sütunları ölçeklenir."""
    b = np.abs(Wp).sum(1); a = np.abs(Wd).sum(1); s = np.abs(Wd[:, cols]).sum(1); d = b - a
    alpha = np.broadcast_to(alpha, (N,)); f = np.ones(N); ok = (s > 0) & (d > 0)
    f[ok] = 1 + alpha[ok] * d[ok] / s[ok]
    Wc = Wd.copy(); Wc[:, cols] *= f[:, None]; np.fill_diagonal(Wc, 0); return Wc


def alpha_fun(d, dstar, kappa):
    return np.clip(1 - kappa * (d - dstar), 0, 1) if kappa > 0 else np.ones_like(d)


# deleted-count fraction per row after a set of regions damaged (column op): sayım bazlı
def del_frac(nz0, m, damaged):
    """nz0: W0 != 0 (N x N bool). Satır başına silinen / orijinal sıfır-dışı."""
    lost = np.zeros(N)
    for r in damaged:
        lost += (nz0[:, R[r]] & ~m[r]).sum(1)
    return lost / nz0.sum(1)


def run_order(W0, nz0, perm, m, cell, prm):
    W = W0.copy(); done = []; clipped = 0
    for k, r in enumerate(perm):
        Wp = W
        if cell == 'twophase':
            Wd = damage_twophase(W, r, m)
            W = comp_block(Wp, Wd, R[r], prm['alpha']); done.append(r); continue
        Wd = damage_col(W, r, m); done.append(r)
        if cell == 'const':
            W = comp_block(Wp, Wd, R[r], prm['alpha'])
        elif cell == 'sched':
            W = comp_block(Wp, Wd, R[r], prm['sched'][k])
        elif cell == 'region':
            W = comp_block(Wp, Wd, R[r], prm['amap'][r])
        elif cell == 'intact':
            cols = np.setdiff1d(np.arange(N), R[r]); W = comp_block(Wp, Wd, cols, prm['alpha'])
        elif cell in ('dglob', 'drow'):
            dfr = del_frac(nz0, m, done)
            d = np.full(N, dfr.mean()) if cell == 'dglob' else dfr
            W = comp_block(Wp, Wd, R[r], alpha_fun(d, prm['dstar'], prm['kappa']))
        elif cell in ('target_glob', 'target_row'):
            dfr = del_frac(nz0, m, done)
            d = np.full(N, dfr.mean()) if cell == 'target_glob' else dfr
            al = alpha_fun(d, prm['dstar'], prm['kappa'])
            L0 = np.abs(W0).sum(1)
            # hedef: kümülatif kayıp (telafisiz) Lnc_k; hedef L1 = L0 - (1-al)*(L0 - Lnc_k)
            Lnc_k = np.abs(prm['nocomp_partial'](frozenset(done))).sum(1)
            T = L0 - (1 - al) * (L0 - Lnc_k)
            other = np.abs(Wd).sum(1) - np.abs(Wd[:, R[r]]).sum(1); s = np.abs(Wd[:, R[r]]).sum(1)
            f = np.ones(N); ok = s > 0; f[ok] = (T[ok] - other[ok]) / s[ok]
            clipped += int((f[ok] < 1).sum()); f = np.maximum(f, 1)
            W = Wd.copy(); W[:, R[r]] *= f[:, None]; np.fill_diagonal(W, 0)
        else:
            raise ValueError(cell)
    return W, clipped


def eff_alpha(W0, Wfin, Wnc):
    L0 = np.abs(W0).sum(); Lf = np.abs(Wfin).sum(); Lnc = np.abs(Wnc).sum()
    return (Lf - Lnc) / (L0 - Lnc)


# ---------------------------------------------------------------- hücre koşucusu
def run_cell(cell, prm, label):
    t0 = time.time()
    deltas, etas, ovls, best, worst, effa, clips, eqchk = [], [], [], [], [], [], [], []
    for seed in SEEDS:
        P, W0 = build(seed); nz0 = (W0 != 0)
        res = np.zeros((6, NREP))
        for rep in range(NREP):
            ms = 5000 + rep + 100 * seed
            if cell == 'twophase':
                rng = np.random.default_rng(ms); m = {}
                for r in REGS:
                    inc = np.zeros((N, N), bool); inc[R[r], :] = True; inc[:, R[r]] = True
                    drop = (rng.random((N, N)) < P_DEL) & inc; drop = np.triu(drop, 1); drop = drop | drop.T
                    mm = np.ones((N, N), bool); mm[drop] = False; m[r] = mm
            else:
                cm = colmasks(ms); m = cm
            if cell.startswith('target'):
                cache = {}
                def nocomp_partial(S, W0=W0, m=m, cache=cache):
                    if S not in cache:
                        W = W0.copy()
                        for r in REGS:
                            if r in S: W = damage_col(W, r, m)
                        cache[S] = W
                    return cache[S]
                prm = dict(prm, nocomp_partial=nocomp_partial)
            cu = cues(P, rep)
            Wnc = None
            for pi, pp in enumerate(PERMS):
                W, cl = run_order(W0, nz0, pp, m, cell, prm)
                clips.append(cl)
                if rep == 0 and pi == 0 and cell != 'twophase':
                    Wnc = W0.copy()
                    for r in REGS: Wnc = damage_col(Wnc, r, m)
                    effa.append(eff_alpha(W0, W, Wnc))
                if rep == 0 and cell == 'sched' and seed == 42:
                    eqchk.append(W)
                res[pi, rep] = overlap(retrieve(W, cu.copy()), P)
        c = res.mean(1)
        deltas.append(c.max() - c.min()); etas.append(rm_eta(res)); ovls.append(res.mean())
        best.append(NAMES[c.argmax()]); worst.append(NAMES[c.argmin()])
    deltas = np.array(deltas); n = len(deltas)
    ci = 2.201 * deltas.std(ddof=1) / np.sqrt(n) if n == 12 else 1.96 * deltas.std(ddof=1) / np.sqrt(n)
    from collections import Counter
    out = dict(label=label, ovl=np.mean(ovls), dmean=deltas.mean(), dci=ci, dmin=deltas.min(), dmax=deltas.max(),
               eta=np.mean(etas), best=Counter(best).most_common(2), worst=Counter(worst).most_common(2),
               effa=(np.mean(effa) if effa else np.nan), clip=(np.mean(clips) if clips else 0), sec=time.time() - t0)
    return out, eqchk


def fmt(o):
    return (f"| {o['label']} | {o['ovl']:.4f} | {o['dmean']:.4f} ± {o['dci']:.4f} | [{o['dmin']:.4f}, {o['dmax']:.4f}] | "
            f"{o['eta']:.3f} | {o['best']} | {o['worst']} | {o['effa']:.3f} | {o['clip']:.1f} |")


if __name__ == "__main__":
    print(f"# exp1_v1 sonuçları — {NNET} ağ × {NREP} ipucu/maske tekrarı; p_del={P_DEL}, zayıflatma={WEAK}; "
          f"eşitlik kuralı={TIE} (tolerans {TOL:g}·||W_i||_1); null E[η²]≈{1/NREP:.3f}\n")
    print("| hücre | ovl | Δ ort ± %95 GA | Δ [min, maks] | η² ort | en iyi (ilk 2) | en kötü (ilk 2) | etkin α (doku) | kırpılan satır/sıra |")
    print("|---|---|---|---|---|---|---|---|---|")
    rows = []
    o, _ = run_cell('const', dict(alpha=0.0), 'C0 telafi yok (α=0)'); print(fmt(o), flush=True)
    o, _ = run_cell('const', dict(alpha=1.0), 'C0 sabit α=1'); print(fmt(o), flush=True)
    o, _ = run_cell('const', dict(alpha=0.5), 'C0 sabit α=0.5'); print(fmt(o), flush=True)
    o, eq = run_cell('sched', dict(sched=(1.0, 0.85, 0.70)), 'C1 azalan α_k (1,.85,.70)'); print(fmt(o), flush=True)
    # eşitlik kontrolü: azalan takvim sıraları vs α_r permütasyonları (seed 42, rep 0)
    P, W0 = build(42); nz0 = W0 != 0; m = colmasks(5000 + 0 + 100 * 42)
    regW = []
    for vals in permutations((1.0, 0.85, 0.70)):
        amap = dict(zip(REGS, vals)); Wr, _ = run_order(W0, nz0, PERMS[0], m, 'region', dict(amap=amap)); regW.append(Wr)
    match = [min(np.max(np.abs(Ws - Wr)) for Wr in regW) for Ws in eq]
    o2, _ = run_cell('region', dict(amap={'R1': 1.0, 'R2': 0.85, 'R3': 0.70}), 'C1 bölgeye özgü α_r sabit (kontrol)'); print(fmt(o2), flush=True)
    for dstar in (0.10, 0.20, 0.30):
        kappa = (1 - 0.74) / max(P_DEL - dstar, 1e-9)        # örnek takvim: α(0.42) = 0.74
        o, _ = run_cell('dglob', dict(dstar=dstar, kappa=kappa), f'C2 artımlı α(d) global, d*={dstar}, κ={kappa:.2f}'); print(fmt(o), flush=True)
        o, _ = run_cell('drow', dict(dstar=dstar, kappa=kappa), f'C2 artımlı α(d_i) satır, d*={dstar}, κ={kappa:.2f}'); print(fmt(o), flush=True)
    for dstar in (0.20,):
        kappa = (1 - 0.74) / (P_DEL - dstar)
        o, _ = run_cell('target_glob', dict(dstar=dstar, kappa=kappa), f'C3 kümülatif hedef global, d*={dstar}'); print(fmt(o), flush=True)
        o, _ = run_cell('target_row', dict(dstar=dstar, kappa=kappa), f'C3 kümülatif hedef satır, d*={dstar}'); print(fmt(o), flush=True)
    o, _ = run_cell('intact', dict(alpha=1.0), 'C4 seçici (sağlam-kaynak) α=1'); print(fmt(o), flush=True)
    o, _ = run_cell('twophase', dict(alpha=0.5), 'C4 iki fazlı + hasarlı α=0.5'); print(fmt(o), flush=True)
    print(f"\nC1 eşitlik kontrolü (seed 42, rep 0): her sıranın matrisi için en yakın α_r-permütasyon matrisine maks |ΔW| = "
          f"{', '.join(f'{x:.1e}' for x in match)}")
