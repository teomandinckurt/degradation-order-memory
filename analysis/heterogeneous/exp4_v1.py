"""
exp4_v1.py — Ön kayıtlı SNR tahminlerinin testi (exp4_onkayit_v1.md: H1–H4 + heat-bath keşifsel).
Çekirdek exp1_v4.py, heat-bath exp2_v1.py, analitik SNR audit_snr_v1.py (aynı klasör).
Kolon op., p=0.42, zayıflatma 0.5, hasarlı kural. P4 gereği atama = nihai W (sıradan bağımsız).
Kullanım: python exp4_v1.py [NNET] [NREP]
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
_snr_src = open('audit_snr_v1.py').read().split('M1={')[0]; _ns = {}; exec(_snr_src, _ns); snr_an = _ns['snr']

A = {'telafi yok': (0, 0, 0), 'hepsi α=1': (1, 1, 1), 'yalnız R1': (1, 0, 0), 'yalnız R2': (0, 1, 0), 'yalnız R3': (0, 0, 1),
     'SNR-en iyi (.5,.9,1)': (.5, .9, 1), 'M1-en iyi (.7,.85,1)': (.7, .85, 1), 'SNR-en kötü (1,1,.6)': (1, 1, .6),
     'kısıtsız SNR-maks (.1,.3,.5)': (.1, .3, .5)}
PAIRED = ['SNR-en iyi (.5,.9,1)', 'M1-en iyi (.7,.85,1)', 'SNR-en kötü (1,1,.6)']
DYN = [('sign', None), ('hb', 0.1), ('hb', 0.2)]


def assign_W(W0, m, a):
    W = W0.copy()
    for r, al in zip(E.REGS, a):
        Wp = W; Wd = E.damage_col(W, r, m); W = E.comp_block(Wp, Wd, E.R[r], al, r, m)
    return W


def retr(W, cu, dyn, T, rep):
    return E.retrieve(W, cu.copy()) if dyn == 'sign' else X.ret_hb(W, cu.copy(), T, 7 + rep)


def emp_snr(W, P):
    H = W @ P.T; s = P.T * H                      # N x K: xi_i^mu h_i^mu
    mu, sd = s.mean(1), s.std(1); ok = sd > 0
    return float(np.mean((mu[ok] / sd[ok]) ** 2))


if __name__ == "__main__":
    E.set_cfg()
    keys = list(A) + [k + ' :: dengeli' for k in PAIRED]
    ov = {d: {k: [] for k in keys} for d in DYN}; dif = {d: {k: [] for k in PAIRED} for d in DYN}
    vsnone = {d: {k: [] for k in A} for d in DYN}; esn = {k: [] for k in A}; eff = {k: [] for k in A}
    for seed in E.SEEDS:
        P, W0 = E.build(seed)
        Ts = {TF: TF * np.median(np.abs(W0 @ E.cues(P, 0))) for _, TF in DYN if TF}
        acc = {d: {k: [] for k in keys} for d in DYN}; es = {k: [] for k in A}; ef = {k: [] for k in A}
        for rep in range(NREP):
            m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep)
            Wnc = assign_W(W0, m, (0, 0, 0)); L0, Lnc = np.abs(W0).sum(), np.abs(Wnc).sum()
            Ws = {}
            for k, a in A.items():
                Ws[k] = assign_W(W0, m, a); e = (np.abs(Ws[k]).sum() - Lnc) / (L0 - Lnc); ef[k].append(e)
                if rep == 0: es[k].append(emp_snr(Ws[k], P))
                if k in PAIRED: Ws[k + ' :: dengeli'] = assign_W(W0, m, (e,) * 3)
            for d in DYN:
                T = Ts.get(d[1]); 
                for k, W in Ws.items():
                    acc[d][k].append(E.overlap(retr(W, cu, d[0], T, rep), P))
        for d in DYN:
            for k in keys: ov[d][k].append(np.mean(acc[d][k]))
            for k in PAIRED: dif[d][k].append(np.mean(acc[d][k]) - np.mean(acc[d][k + ' :: dengeli']))
            for k in A: vsnone[d][k].append(np.mean(acc[d][k]) - np.mean(acc[d]['telafi yok']))
        for k in A: esn[k].append(np.mean(es[k])); eff[k].append(np.mean(ef[k]))
        print(f"ağ {seed} tamam", flush=True)
    n = len(E.SEEDS); tc = stats.t.ppf(0.975, n - 1)
    ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(n)
    print(f"\n# exp4_v1 — {n} ağ × {NREP} tekrar\n")
    for d in DYN:
        print(f"\n## {d[0]} TF={d[1]}\n\n| atama (R1,R2,R3) | etkin α | analitik SNR | ovl | telafisize göre ± GA | >0 olan ağ |\n|---|---|---|---|---|---|")
        for k, a in A.items():
            x = np.array(vsnone[d][k])
            print(f"| {k} | {np.mean(eff[k]):.3f} | {snr_an(dict(zip(E.REGS, a))):.1f} | {np.mean(ov[d][k]):.4f} | {x.mean():+.4f} ± {ci(x):.4f} | {(x > 0).sum()}/{n} |")
        print("\n| eşleşmiş: atama − dengeli (aynı etkin α) | Δ ± GA | <0 olan ağ |\n|---|---|---|")
        for k in PAIRED:
            x = np.array(dif[d][k]); print(f"| {k} | {x.mean():+.4f} ± {ci(x):.4f} | {(x < 0).sum()}/{n} |")
    an = [snr_an(dict(zip(E.REGS, a))) for a in A.values()]; em = [np.mean(esn[k]) for k in A]
    rho = stats.spearmanr(an, em)
    print("\n## H4. Analitik SNR ↔ gerçek matriste ölçülen SNR (ilk adım alanı, ipucu = desen)\n\n| atama | analitik | ölçülen |\n|---|---|---|")
    for k, x, y in zip(A, an, em): print(f"| {k} | {x:.1f} | {y:.2f} |")
    print(f"\nSpearman ρ = {rho.correlation:.3f} (p = {rho.pvalue:.2g}), n = {len(A)} atama")
