"""exp6_v1.py — ön kayıtlı taramalar (preregistration/exp6_onkayit_v1.md, commit 6d1a70e).
Kullanım:  python exp6_v1.py run  [NPROC]   -> exp6_raw.jsonl (iş başına ağ başına sayılar)
           python exp6_v1.py analyze         -> D1, K1/K2, N1–N6 tabloları ve hükümler (stdout)
Çekirdek: exp1_v4.py (hasar/telafi), exp2_v1.py (order_W, ret_hb). Dondurulmuş model: homojen cs."""
import sys, os, json, time
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
_a = sys.argv; sys.argv = ['x', '12', '10']
import numpy as np
from scipy import stats
import exp1_v4 as E, exp2_v1 as X
sys.argv = _a
NREP, NPERM, OUT = 10, 500, 'exp6_raw.jsonl'
DYN = [('sign', 0.0), ('hb', 0.1), ('hb', 0.2)]
BASE = dict(sizes=(75, 175, 250), weak=0.5, K=60)
SCH = (1, .85, .7)


def setup(cfg):
    E.K = cfg['K']; E.set_cfg(sizes=cfg['sizes'], homog=True, weak=cfg['weak'], p_del=0.42)


def comp_f(Wp, Wd, cols, alpha):
    d = np.abs(Wp).sum(1) - np.abs(Wd).sum(1); s = np.abs(Wd[:, cols]).sum(1)
    alpha = np.broadcast_to(alpha, (E.N,)); f = np.ones(E.N); ok = (s > 0) & (d > 0)
    f[ok] = 1 + alpha[ok] * d[ok] / s[ok]; return f


def delayed_W(W0, pp, m, cell, prm):
    """Gecikmeli telafi: evre k'nin f'si kendi (Wp, Wd) çiftinden hesaplanıp saklanır, evre k+1'in hasarından sonra uygulanır."""
    W = W0.copy(); pend = None
    for k, r in enumerate(pp):
        Wp = W; Wd = E.damage_col(W, r, m); W = Wd
        if pend is not None:
            cols, f = pend; W = W.copy(); W[:, cols] *= f[:, None]; np.fill_diagonal(W, 0)
        if cell == 'intact':
            cols = np.setdiff1d(np.arange(E.N), E.R[r]); a = prm['alpha']
        else:
            cols = E.R[r]; a = prm['sched'][k] if cell == 'sched' else prm['alpha']
        pend = (cols, comp_f(Wp, Wd, cols, a))
    cols, f = pend; W = W.copy(); W[:, cols] *= f[:, None]; np.fill_diagonal(W, 0); return W


def build_mats(W0, nz0, m, cell, prm, delay):
    cache = {}
    def nocomp(S):
        if S not in cache:
            W = W0.copy()
            for r in E.REGS:
                if r in S: W = E.damage_col(W, r, m)
            cache[S] = W
        return cache[S]
    pr = dict(prm, nocomp=nocomp)
    return [delayed_W(W0, pp, m, cell, prm) if delay else X.order_W(W0, nz0, pp, m, cell, pr) for pp in E.PERMS], nocomp(frozenset(E.REGS))


def job(spec):
    """spec: name, cfg, cell, prm, mode ('ret' | 'wdiff' | 'gain'), dyns, delay"""
    cfg = dict(BASE, **spec.get('cfg', {})); setup(cfg); t0 = time.time(); rng = np.random.default_rng(123)
    out = dict(name=spec['name'], cfg=cfg, cell=spec['cell'], prm={k: v for k, v in spec['prm'].items()}, mode=spec['mode'],
               delay=spec.get('delay', False), nets=[])
    for seed in E.SEEDS:
        P, W0 = E.build(seed); nz0 = W0 != 0; T0 = np.median(np.abs(W0 @ E.cues(P, 0)))
        L0 = np.abs(W0).sum(); rec = dict(seed=seed)
        if spec['mode'] == 'wdiff':      # D1: altı sıranın matrisleri (ve gecikme ↔ gecikmesiz) özdeş mi
            dmax, ddel, ee = 0.0, 0.0, []
            for rep in range(NREP):
                m = E.colmasks(5000 + rep + 100 * seed)
                Ws, Wnc = build_mats(W0, nz0, m, spec['cell'], spec['prm'], spec.get('delay', False))
                Lnc = np.abs(Wnc).sum(); ee += [(np.abs(W).sum() - Lnc) / (L0 - Lnc) for W in Ws]
                dmax = max(dmax, max(np.abs(W - Ws[0]).max() for W in Ws))
                if spec.get('vs_nodelay'):
                    Wn, _ = build_mats(W0, nz0, m, spec['cell'], spec['prm'], False)
                    ddel = max(ddel, max(np.abs(a - b).max() for a, b in zip(Ws, Wn)))
            rec.update(order_maxdiff=float(dmax), delay_maxdiff=float(ddel), e=float(np.mean(ee))); out['nets'].append(rec); continue
        res = {f'{d}{tf}': np.zeros((6, NREP)) for d, tf in spec['dyns']}; nc = {k: [] for k in res}; ee = []
        for rep in range(NREP):
            m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep)
            Ws, Wnc = build_mats(W0, nz0, m, spec['cell'], spec['prm'], spec.get('delay', False))
            Lnc = np.abs(Wnc).sum(); ee += [(np.abs(W).sum() - Lnc) / (L0 - Lnc) for W in Ws]
            for d, tf in spec['dyns']:
                key = f'{d}{tf}'; ret = (lambda W: E.retrieve(W, cu.copy())) if d == 'sign' else (lambda W, tf=tf: X.ret_hb(W, cu.copy(), tf * T0, 7 + rep))
                nc[key].append(E.overlap(ret(Wnc), P))
                if spec['mode'] == 'gain':
                    res[key][:, rep] = E.overlap(ret(Ws[0]), P)
                else:
                    for pi, W in enumerate(Ws): res[key][pi, rep] = E.overlap(ret(W), P)
        rec['e'] = float(np.mean(ee))
        for key, r in res.items():
            c = r.mean(1); obs = c.max() - c.min()
            nd = np.empty(NPERM)
            for k in range(NPERM):
                sh = np.array([rng.permutation(r[:, j]) for j in range(NREP)]).T; cc = sh.mean(1); nd[k] = cc.max() - cc.min()
            rec[key] = dict(obs=float(obs), null=float(nd.mean()), q95=float(np.quantile(nd, .95)), ovl=float(r.mean()),
                            nc=float(np.mean(nc[key])), best=E.NAMES[int(c.argmax())], means=c.tolist())
        out['nets'].append(rec)
    out['sec'] = round(time.time() - t0, 1); return out


def specs():
    S = []; D = DYN
    def add(name, cell, prm, cfg=None, mode='ret', dyns=D, **kw):
        S.append(dict(name=name, cell=cell, prm=prm, cfg=cfg or {}, mode=mode, dyns=dyns, **kw))
    # D1 (matris özdeşliği; Δ = 0 bütün dinamiklerde bundan çıkar)
    for w in (0.3, 0.5, 0.7, 1.0):
        for a in (0, .25, .5, .75, 1):
            add(f'D1a w{w} a{a}', 'const', dict(alpha=a), dict(weak=w), 'wdiff')
    for K in (25, 40):
        for a in (0, .25, .5, .75, 1):
            add(f'D1a K{K} a{a}', 'const', dict(alpha=a), dict(K=K), 'wdiff')
    add('D1b intact a0', 'intact', dict(alpha=0.0), mode='wdiff')
    for ab in (.85, .70):
        add(f'D1c eps0 ab{ab}', 'sched', dict(sched=(ab, ab, ab)), mode='wdiff')
    add('D1d delay const1', 'const', dict(alpha=1.0), mode='wdiff', delay=True, vs_nodelay=True)
    add('D1d delay sched', 'sched', dict(sched=SCH), mode='wdiff', delay=True, vs_nodelay=True)
    # F3a
    for a in (.25, .5, .75, 1.0): add(f'F3a intact a{a}', 'intact', dict(alpha=a))
    for ds in (0, .1, .2, .3, .4): add(f'F3a target d{ds}', 'target_row', dict(dstar=ds, kappa=E.kap(ds)))
    # F3b
    for ab, eps in [(.85, e) for e in (.05, .10, .15)] + [(.70, e) for e in (.05, .10, .15, .20, .25, .30)]:
        add(f'F3b ab{ab} e{eps:.2f}', 'sched', dict(sched=(ab + eps, ab, ab - eps)))
    # S1 (+ S1-0 betimsel)
    for w in (0.0, 0.3, 0.7, 1.0):
        add(f'S1 w{w} const1', 'const', dict(alpha=1.0), dict(weak=w))
        add(f'S1 w{w} sched', 'sched', dict(sched=SCH), dict(weak=w))
        add(f'S1 w{w} intact1', 'intact', dict(alpha=1.0), dict(weak=w))
        add(f'S1 w{w} target.2', 'target_row', dict(dstar=.2, kappa=E.kap(.2)), dict(weak=w))
    add('S1 w0.5 const1', 'const', dict(alpha=1.0))
    # S6
    for K in (25, 40):
        add(f'S6 K{K} const1', 'const', dict(alpha=1.0), dict(K=K))
        add(f'S6 K{K} sched', 'sched', dict(sched=SCH), dict(K=K))
        add(f'S6 K{K} intact1', 'intact', dict(alpha=1.0), dict(K=K))
        add(f'S6 K{K} target.2', 'target_row', dict(dstar=.2, kappa=E.kap(.2)), dict(K=K))
    # S2, S5, S7
    for ds in (.2, .25, .3, .35): add(f'S2 dglob d{ds}', 'dglob', dict(dstar=ds, kappa=8))
    add('S5 delay intact1', 'intact', dict(alpha=1.0), delay=True)
    add('S7 equal intact1', 'intact', dict(alpha=1.0), dict(sizes=(167, 167, 166)))
    # F5 (sıra ortalaması gerekmez: hasarlı sabit α ve telafisiz sıradan bağımsız)
    TFs = [('sign', 0.0)] + [('hb', t) for t in (.05, .1, .15, .2, .3)]
    add('F5 const1', 'const', dict(alpha=1.0), mode='gain', dyns=TFs)
    return S


if __name__ == '__main__' and sys.argv[1] == 'run':
    from multiprocessing import Pool
    done = set()
    if os.path.exists(OUT):
        done = {json.loads(l)['name'] for l in open(OUT)}
    todo = [s for s in specs() if s['name'] not in done]
    todo.sort(key=lambda s: s['mode'] != 'wdiff')
    print(f'{len(todo)} iş', flush=True)
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as pool, open(OUT, 'a') as fo:
        for r in pool.imap_unordered(job, todo):
            fo.write(json.dumps(r) + '\n'); fo.flush(); print(r['name'], r['sec'], flush=True)


# ---------------------------------------------------------------- analiz
EXP5 = {  # exp5_p042_raw.txt (4 ondalık): gözlenen Δ ortalaması; F5 için ovl
    'sched': {'sign0.0': .0315, 'hb0.1': .0261, 'hb0.2': .0243}, 'intact': {'sign0.0': .2612, 'hb0.1': .1899, 'hb0.2': .1179},
    'target': {'sign0.0': .0485, 'hb0.1': .0383, 'hb0.2': .0314},
    'gain': {'hb0.1': (.4767, .2435), 'hb0.2': (.3575, .1582)}}


def analyze():
    J = {}
    for l in open(OUT):
        r = json.loads(l); J[r['name']] = r
    keys = ['sign0.0', 'hb0.1', 'hb0.2']; n = 12; tc = stats.t.ppf(.975, n - 1)
    ci = lambda x: tc * np.std(x, ddof=1) / np.sqrt(len(x))
    def net(name, k): return np.array([x[k]['obs'] - x[k]['null'] for x in J[name]['nets']])
    def obs(name, k): return np.array([x[k]['obs'] for x in J[name]['nets']])
    def exc(name, k): return sum(x[k]['obs'] > x[k]['q95'] for x in J[name]['nets'])
    def e(name): return np.mean([x['e'] for x in J[name]['nets']])
    def fmt(x): return f"{x.mean():+.4f} ± {ci(x):.4f}"
    V = {}
    print("# exp6 sonuçları (ham analiz)\n\n## D1 analitik kontroller\n\n| iş | sıra maks fark | gecikme maks fark | geçti |\n|---|---|---|---|")
    ok = True
    for nm, r in J.items():
        if r['mode'] != 'wdiff': continue
        om = max(x['order_maxdiff'] for x in r['nets']); dm = max(x['delay_maxdiff'] for x in r['nets'])
        chk = dm < 1e-12 if nm.startswith('D1d') else om < 1e-12; ok &= chk
        print(f"| {nm} | {om:.1e} | {dm:.1e} | {'✓' if chk else '✗'} |")
    print(f"\nD1 toplam: {'GEÇTİ' if ok else 'BAŞARISIZ'} (matris özdeşliği → her dinamikte Δ = 0 tam)\n")
    print("## K1/K2 kod tutarlılığı (exp5 4 ondalıkla basılmış; ölçüt |fark| ≤ 5e-5)\n\n| nokta | dinamik | exp6 | exp5 | fark |\n|---|---|---|---|---|")
    for lab, nm in [('sched', 'F3b ab0.85 e0.15'), ('intact', 'F3a intact a1.0'), ('target', 'F3a target d0.2')]:
        for k in keys:
            a = obs(nm, k).mean(); b = EXP5[lab][k]; print(f"| {nm} | {k} | {a:.5f} | {b:.4f} | {a - b:+.1e} |")
    for k in ('hb0.1', 'hb0.2'):
        x = J['F5 const1']['nets']; a = np.mean([y[k]['ovl'] for y in x]); c = np.mean([y[k]['nc'] for y in x]); b = EXP5['gain'][k]
        print(f"| F5 fayda | {k} | {a:.5f} / {c:.5f} | {b[0]:.4f} / {b[1]:.4f} | {a - b[0]:+.1e} / {c - b[1]:+.1e} |")
    # N1
    print("\n## N1 F3b (sabit ᾱ, ε değişimi)\n\n| aile | dinamik | " + " | ".join(['ε=0']) + " … net iz (ε sırasıyla) | Spearman ρ | ✓ |\n|---|---|---|---|---|")
    fam = {'A ᾱ=0.85': (.85, (0, .05, .10, .15)), 'B ᾱ=0.70': (.70, (0, .05, .10, .15, .20, .25, .30))}; c1 = 0
    for fl, (ab, es) in fam.items():
        for k in keys:
            m = [0.0] + [net(f'F3b ab{ab} e{x:.2f}', k).mean() for x in es[1:]]
            rho = stats.spearmanr(es, m)[0]; good = rho >= .9; c1 += good
            print(f"| {fl} | {k} | {', '.join(f'{v:+.4f}' for v in m)} | {rho:.2f} | {'✓' if good else '✗'} |")
    V['N1'] = 'doğrulandı' if c1 == 6 else 'kısmen' if c1 >= 4 else 'çürütüldü'; print(f"\nN1: {c1}/6 → **{V['N1']}**")
    # N2
    print("\n## N2 F3a seçici kural (miktar)\n\n| dinamik | (e, net iz) α = 0, .25, .5, .75, 1 | ρ |\n|---|---|---|")
    rhos = []
    for k in keys:
        es = [0.0] + [e(f'F3a intact a{a}') for a in (.25, .5, .75, 1.0)]; m = [0.0] + [net(f'F3a intact a{a}', k).mean() for a in (.25, .5, .75, 1.0)]
        rho = stats.spearmanr(es, m)[0]; rhos.append(rho)
        print(f"| {k} | {'; '.join(f'({x:.2f}, {y:+.4f})' for x, y in zip(es, m))} | {rho:.2f} |")
    V['N2'] = 'doğrulandı' if min(rhos) >= .9 else 'çürütüldü' if min(rhos) < .7 else 'kısmen'; print(f"\nN2 → **{V['N2']}**")
    # N3 / N4
    def pair(nm_i, nm_s, k): return int(sum(net(nm_i, k) > net(nm_s, k)))
    def verdict(cnts):
        if not cnts: return 'değerlendirilemedi'
        return 'doğrulandı' if min(cnts) >= 10 else 'çürütüldü' if min(cnts) <= 6 else 'kısmen'
    print("\n## N3 S1 zayıflatma çarpanı: seçici α=1 > hasarlı azalan (eşleştirilmiş, ağ sayısı)\n\n| çarpan | dinamik | seçici net | hasarlı azalan net | kümülatif hedef net | seçici>hasarlı |\n|---|---|---|---|---|---|")
    cn = []
    for w in (0.3, 0.5, 0.7, 1.0):
        ni, ns, nt = (('F3a intact a1.0', 'F3b ab0.85 e0.15', 'F3a target d0.2') if w == 0.5 else (f'S1 w{w} intact1', f'S1 w{w} sched', f'S1 w{w} target.2'))
        for k in keys:
            c = pair(ni, ns, k); cn.append(c)
            print(f"| {w} | {k} | {fmt(net(ni, k))} | {fmt(net(ns, k))} | {fmt(net(nt, k))} | {c}/12 |")
    V['N3'] = verdict(cn); print(f"\nN3 → **{V['N3']}** (min {min(cn)}/12)")
    print("\n### S1-0 (çarpan 0, betimsel)\n\n| hücre | dinamik | ovl | net iz |\n|---|---|---|---|")
    for c in ('const1', 'sched', 'intact1', 'target.2'):
        for k in keys:
            nm = f'S1 w0.0 {c}'; print(f"| {c} | {k} | {np.mean([x[k]['ovl'] for x in J[nm]['nets']]):.4f} | {fmt(net(nm, k))} |")
    print("\n## N4 S6 yük\n\n| K/N | dinamik | telafisiz ovl | tavan? | seçici net | hasarlı azalan net | seçici>hasarlı |\n|---|---|---|---|---|---|---|")
    cn = []; evald = 0
    for K in (25, 40, 60):
        ni, ns = ('F3a intact a1.0', 'F3b ab0.85 e0.15') if K == 60 else (f'S6 K{K} intact1', f'S6 K{K} sched')
        for k in keys:
            ncv = np.mean([x[k]['nc'] for x in J[ns]['nets']]); ceil = ncv >= .98
            c = pair(ni, ns, k)
            if not ceil: cn.append(c); evald += 1
            print(f"| {K / 500:.2f} | {k} | {ncv:.4f} | {'tavan' if ceil else '—'} | {fmt(net(ni, k))} | {fmt(net(ns, k))} | {c}/12 |")
    V['N4'] = verdict(cn) if evald >= 6 else 'değerlendirilemedi'; print(f"\nN4 → **{V['N4']}** ({evald} kombinasyon değerlendirildi)")
    print("\n## N5 S7 eşit boyut, seçici α=1\n\n| dinamik | en sık en iyi sıra | net iz | null aşan |\n|---|---|---|---|")
    from collections import Counter
    prim, sec = True, True
    for k in keys:
        bc = Counter(x[k]['best'] for x in J['S7 equal intact1']['nets']).most_common(2); nn = net('S7 equal intact1', k)
        prim &= bc[0][1] <= 6; sec &= nn.mean() <= .03
        print(f"| {k} | {bc} | {fmt(nn)} | {exc('S7 equal intact1', k)}/12 |")
    V['N5'] = 'çürütüldü' if not prim else 'doğrulandı' if sec else 'kısmen'; print(f"\nN5 → **{V['N5']}**")
    print("\n## N6 F5 telafi faydası (hasarlı α=1 − telafisiz)\n\n| TF | fayda ± GA | >0 olan ağ |\n|---|---|---|")
    x = J['F5 const1']['nets']; TFk = ['sign0.0', 'hb0.05', 'hb0.1', 'hb0.15', 'hb0.2', 'hb0.3']; gm = []
    for k in TFk:
        g = np.array([y[k]['ovl'] - y[k]['nc'] for y in x]); gm.append(g.mean()); print(f"| {k} | {fmt(g)} | {(g > 0).sum()}/12 |")
    g05 = np.array([y['hb0.05']['ovl'] - y['hb0.05']['nc'] for y in x]); a = (g05 > 0).sum() >= 10; b = TFk[int(np.argmax(gm))] in ('hb0.05', 'hb0.1', 'hb0.15')
    V['N6'] = 'doğrulandı' if a and b else 'kısmen' if a or b else 'çürütüldü'; print(f"\nN6 (a {a}, b {b}) → **{V['N6']}**")
    print("\n## Keşifsel\n\n| iş | e | sign net | HB0.1 net | HB0.2 net |\n|---|---|---|---|---|")
    for nm in [f'F3a target d{d}' for d in (0, .1, .2, .3, .4)] + [f'S2 dglob d{d}' for d in (.2, .25, .3, .35)] + ['S5 delay intact1', 'F3a intact a1.0'] + \
              [f'S1 w{w} const1' for w in (0.3, 0.7, 1.0)] + [f'S6 K{K} target.2' for K in (25, 40)]:
        print(f"| {nm} | {e(nm):.3f} | " + " | ".join(fmt(net(nm, k)) for k in keys) + " |")
    print("\n## Hüküm özeti\n\n" + "\n".join(f"- {k}: {v}" for k, v in V.items()))


if __name__ == '__main__' and sys.argv[1] == 'analyze':
    analyze()
