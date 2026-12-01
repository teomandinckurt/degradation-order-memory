"""audit_exp6_v1.py — exp6 denetimi.
k1  : K1'i 1e-12 düzeyinde kontrol (exp5 kodu ile ağ başına gözlenen Δ, sign; exp6_raw.jsonl 'obs' ile karşılaştırma).
load: (a) sıranın W'deki yapısal farkı K/N ile değişiyor mu; (b) net iz ile telafisiz overlap ilişkisi.
Kullanım: python -I audit_exp6_v1.py <analysis yolu> k1|load"""
import sys
PART = sys.argv[2]
if PART == 'k1':
    import sys, json
    sys.path.insert(0, sys.argv[1]); _s = sys.argv; sys.argv = ['x', '12', '10', 'none']
    import numpy as np, exp1_v4 as E, exp2_v1 as X
    sys.argv = _s; E.set_cfg(homog=True, p_del=0.42)
    J = {json.loads(l)['name']: json.loads(l) for l in open(sys.argv[1] + '/exp6_raw.jsonl')}
    for cell, prm, key in [('sched', dict(sched=(1, .85, .7)), 'F3b ab0.85 e0.15'), ('intact', dict(alpha=1.0), 'F3a intact a1.0'),
                           ('target_row', dict(dstar=.2, kappa=(1 - .74) / (.42 - .2)), 'F3a target d0.2')]:
        dif = []
        for k, seed in enumerate(E.SEEDS):
            P, W0 = E.build(seed); nz0 = W0 != 0; res = np.zeros((6, 10))
            for rep in range(10):
                m = E.colmasks(5000 + rep + 100 * seed); cu = E.cues(P, rep); cache = {}
                def nocomp(S, W0=W0, m=m, cache=cache):
                    if S not in cache:
                        W = W0.copy()
                        for r in E.REGS:
                            if r in S: W = E.damage_col(W, r, m)
                        cache[S] = W
                    return cache[S]
                for pi, pp in enumerate(E.PERMS):
                    res[pi, rep] = E.overlap(E.retrieve(X.order_W(W0, nz0, pp, m, cell, dict(prm, nocomp=nocomp)), cu.copy()), P)
            c = res.mean(1); net = [n for n in J[key]['nets'] if n['seed'] == seed][0]
            dif.append(abs((c.max() - c.min()) - net['sign0.0']['obs']))
        print(f"{key}: maks |exp5 kodu − exp6 obs| = {max(dif):.2e} (12 ağ)", flush=True)
else:
    import sys, json
    sys.path.insert(0, sys.argv[1]); _s = sys.argv; sys.argv = ['x', '12', '10', 'none']
    import numpy as np, exp1_v4 as E, exp2_v1 as X
    sys.argv = _s
    print("(a) yapısal fark: max_{sıra çifti} ||W_a − W_b||_F / ||W||_F, 12 ağ × 3 maske ortalaması")
    for K in (25, 40, 60):
        E.K = K; E.set_cfg(homog=True, p_del=0.42); v = []
        for seed in E.SEEDS:
            P, W0 = E.build(seed); nz0 = W0 != 0
            assert P.shape[0] == K or P.shape[1] == K
            for rep in range(3):
                m = E.colmasks(5000 + rep + 100 * seed)
                Ws = [X.order_W(W0, nz0, pp, m, 'sched', dict(sched=(1, .85, .7))) for pp in E.PERMS]
                n = np.mean([np.linalg.norm(W) for W in Ws])
                v.append(max(np.linalg.norm(a - b) for a in Ws for b in Ws) / n)
        print(f"  K/N={K/500:.2f}: {np.mean(v):.4f} ± {np.std(v):.4f}")
    print("\n(b) hasarlı azalan α_k: telafisiz overlap → net iz")
    J = [json.loads(l) for l in open(sys.argv[1] + '/exp6_raw.jsonl')]
    for d in J:
        if d['cell'] == 'sched' and (d['name'].startswith('S6') or d['name'] == 'F3b ab0.85 e0.15'):
            for dyn in ('sign0.0', 'hb0.1', 'hb0.2'):
                nc = np.mean([n[dyn]['nc'] for n in d['nets']]); net = np.mean([n[dyn]['obs'] - n[dyn]['null'] for n in d['nets']])
                print(f"  {d['name']:<20} {dyn:<8} nc={nc:.3f} net={net:+.4f}")
