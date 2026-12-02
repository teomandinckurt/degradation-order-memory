"""
exp3_v1.py — Mekanizma testi + AUDIT_EXP2 ölçümleri. Çekirdek: exp1_v4.py, heat-bath: exp2_v1.py.
  M1  Aynı ortalama α, farklı bölgesel dağılım (hasarlı kural, kolon op., p=0.42). P4 gereği nihai W yalnız
      bölge→α atamasına bağlı; bu yüzden sıra yerine doğrudan atama koşulur (1 matris / atama).
      Atamalar: (1,.85,.70)'in 6 permütasyonu; dengeli (.85,.85,.85); ve etkin α'sı her permütasyonunkine eşit
      dengeli bir α* (doku düzeyi L1 geri kazanımı eşitlenerek bulunur). sign + heat-bath TF 0.1/0.2.
      Soru: eşit toplam telafide dengesizlik mi zarar veriyor, yoksa hangi bölgenin ne kadar aldığı mı?
  M2  Uniform kuralda satır kazancı c_i(π)'nin sıralar arası göreli yayılımı (kolon op., azalan α_k ve sabit α=.5).
  M3  Hasarsız referans, 12 ağ (sign, heat-bath 0.1/0.2).
  M4  Heat-bath'te seçici kural D ayrıştırması.
  M5  T ∝ ortalama|h| kontrolü: gürültü, hasarlı/telafili ağın kendi alan büyüklüğüyle ölçeklenir.
Kullanım: python exp3_v1.py [NNET] [NREP] [bölümler]
"""
import sys, time
import numpy as np
from itertools import permutations
NNET = int(sys.argv[1]) if len(sys.argv) > 1 else 12
NREP = int(sys.argv[2]) if len(sys.argv) > 2 else 10
PARTS = sys.argv[3].split(',') if len(sys.argv) > 3 else ['M1', 'M2', 'M3', 'M4', 'M5']
_s = sys.argv; sys.argv = ['x', str(NNET), str(NREP), 'none']
import exp1_v4 as E
import exp2_v1 as X
sys.argv = _s
from scipy import stats
SEEDS = E.SEEDS
SCH = (1, .85, .7)


def assign_W(W0, m, amap, order=('R1', 'R2', 'R3')):
    W = W0.copy()
    for r in order:
        Wp = W; Wd = E.damage_col(W, r, m); W = E.comp_block(Wp, Wd, E.R[r], amap[r], r, m)
    return W


def effa(W0, W, Wnc):
    return (np.abs(W).sum() - np.abs(Wnc).sum()) / (np.abs(W0).sum() - np.abs(Wnc).sum())


def retr(W, cu, dyn, T, rep):
    return E.retrieve(W, cu.copy()) if dyn == 'sign' else X.ret_hb(W, cu.copy(), T, 7 + rep)


if __name__ == "__main__":
    E.set_cfg()
    print(f"# exp3_v1 — {NNET} ağ × {NREP} tekrar; bölümler {PARTS}\n")
    if 'M3' in PARTS or 'M1' in PARTS:
        print("## M3. Hasarsız referans\n")
        for dyn, TF in [('sign', None), ('hb', 0.1), ('hb', 0.2)]:
            v = []
            for seed in SEEDS:
                P, W0 = E.build(seed); T = (TF or 1) * np.median(np.abs(W0 @ E.cues(P, 0)))
                for rep in range(NREP):
                    v.append(E.overlap(retr(W0, E.cues(P, rep), dyn, T, rep), P))
            print(f"- {dyn} TF={TF}: {np.mean(v):.4f} ± {np.std(v, ddof=1):.4f}")
    if 'M1' in PARTS:
        print("\n## M1. Aynı toplam telafi, farklı bölgesel dağılım (hasarlı kural, kolon op., p=0.42)\n")
        perms = list(permutations(SCH))
        for dyn, TF in [('sign', None), ('hb', 0.1), ('hb', 0.2)]:
            print(f"\n### {dyn} TF={TF}\n")
            print("| atama (R1,R2,R3) | etkin α | ovl (atama) | ovl (dengeli, aynı etkin α) | fark (atama − dengeli) ± %95 GA | ağ başına fark<0 |")
            print("|---|---|---|---|---|---|")
            rows = {a: dict(ea=[], ov=[], ovb=[], dif=[]) for a in perms + [(.85, .85, .85)]}
            for seed in SEEDS:
                P, W0 = E.build(seed); T = (TF or 1) * np.median(np.abs(W0 @ E.cues(P, 0)))
                acc = {a: [[], [], []] for a in rows}
                for rep in range(NREP):
                    m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep)
                    Wnc = W0.copy()
                    for r in E.REGS: Wnc = E.damage_col(Wnc, r, m)
                    for a in rows:
                        W = assign_W(W0, m, dict(zip(E.REGS, a))); ea = effa(W0, W, Wnc)
                        # dengeli α*: aynı etkin α'yı veren tek α (etkin α, α'da doğrusal: P4 + L1 geri kazanımı)
                        W1 = assign_W(W0, m, dict(zip(E.REGS, (1, 1, 1)))); e1 = effa(W0, W1, Wnc)
                        ast = ea / e1
                        Wb = assign_W(W0, m, dict(zip(E.REGS, (ast,) * 3)))
                        o = E.overlap(retr(W, cu, dyn, T, rep), P); ob = E.overlap(retr(Wb, cu, dyn, T, rep), P)
                        acc[a][0].append(ea); acc[a][1].append(o); acc[a][2].append(ob)
                for a in rows:
                    rows[a]['ea'].append(np.mean(acc[a][0])); rows[a]['ov'].append(np.mean(acc[a][1]))
                    rows[a]['ovb'].append(np.mean(acc[a][2])); rows[a]['dif'].append(np.mean(acc[a][1]) - np.mean(acc[a][2]))
            tc = stats.t.ppf(0.975, len(SEEDS) - 1)
            for a, v in rows.items():
                d = np.array(v['dif']); ci = tc * d.std(ddof=1) / np.sqrt(len(d))
                print(f"| {a} | {np.mean(v['ea']):.3f} | {np.mean(v['ov']):.4f} | {np.mean(v['ovb']):.4f} | {d.mean():+.4f} ± {ci:.4f} | {(d < 0).sum()}/{len(d)} |", flush=True)
    if 'M2' in PARTS:
        print("\n## M2. Uniform kural: satır kazancı c_i(π) yayılımı (kolon op., p=0.42, 12 ağ × rep 0)\n")
        for lab, prm in [('azalan α_k', dict(sched=SCH)), ('sabit α=0.5', dict(alpha=0.5))]:
            med, mx = [], []
            for seed in SEEDS:
                P, W0 = E.build(seed); nz0 = W0 != 0; m = E.colmasks(5000 + 100 * seed)
                Wnc = W0.copy()
                for r in E.REGS: Wnc = E.damage_col(Wnc, r, m)
                C = []
                for pp in E.PERMS:
                    W = X.order_W(W0, nz0, pp, m, 'unif_s' if 'sched' in prm else 'unif', prm)
                    nz = Wnc != 0
                    C.append(np.array([np.median(W[i, nz[i]] / Wnc[i, nz[i]]) for i in range(E.N)]))
                C = np.array(C); sp = (C.max(0) - C.min(0)) / C.mean(0)
                med.append(np.median(sp)); mx.append(sp.max())
            print(f"- {lab}: sıralar arası göreli yayılım, ağ medyanlarının ortalaması {np.mean(med):.4f}, maksimum {np.max(mx):.4f}")
    if 'M4' in PARTS:
        print("\n## M4. Heat-bath: seçici kural D ayrıştırması\n"); print(X.HDR)
        for TF in (0.1, 0.2):
            for kw, tag in [({}, 'orijinal'), (dict(sizes=(167, 167, 166)), 'eşit boyut + het. cs'), (dict(homog=True), 'orij. boyut + homojen cs')]:
                E.set_cfg(**kw); print(X.run_cell('intact', dict(alpha=1.0), f'TF={TF} {tag}: seçici α=1', 'hb', TF), flush=True)
        E.set_cfg()
    if 'M5' in PARTS:
        print("\n## M5. T ∝ ortalama|h| kontrolü (gürültü ağın kendi alanıyla ölçeklenir), TF=0.1\n")
        orig = X.ret_hb
        def ret_scaled(W, S, T, seed, it=50, _o=orig):
            Tn = 0.1 * np.median(np.abs(W @ S))
            return _o(W, S, Tn, seed, it)
        X.ret_hb = ret_scaled
        print(X.HDR)
        for cell, prm, lab in [('none', {}, 'telafi yok'), ('const', dict(alpha=1.0), 'hasarlı sabit α=1'),
                               ('sched', dict(sched=SCH), 'hasarlı azalan α_k')]:
            print(X.run_cell(cell, prm, lab, 'hb', 0.1), flush=True)
        X.ret_hb = orig
