"""figures_v5.py — makale figürleri (F1, F3, F4, F5, F6, ekler S1, S2, S6, S7).
v4 → v5 (dergi kuralları: Springer artwork; Wong 2011; Crameri ve ark. 2020; Rougier ve ark. 2014):
  - panel harfleri tek ayar (PANEL_CASE; Springer: küçük harf a, b, c)
  - bütün metin ≥ 8 pt
  - her rengin tek anlamı: dinamik (sign siyah, HB 0.1 mavi, HB 0.2 yeşil); kural (hasarlı siyah, seçici kırmızı-turuncu, kümülatif hedef mor)
  - renkler Okabe–Ito tonlarının koyulaştırılmış hali; beyaz zeminde kontrast ≥ 4.5:1 (kodla denetlenir)
  - Fig1: bölgeler gri tonlu, telafi sarı; Fig6: gri skala yumuşatıldı
v2 → v3: tek font ailesi (matematik dahil), figürler tam hedef boyutta (174 / 84 mm; constrained layout, kırpma yok).
v1 → v2: font ≥ 8 pt (Springer 8–12 pt); kümülatif hedef F3'ten eke taşındı; alt sıra ayrı renk, aileler dolu/boş işaretçi; F5 y etiketi sadeleşti.
Kullanım: python figures_v1.py <analysis klasörü> [çıktı klasörü]
Girdi: exp6_raw.jsonl (repo: analysis/). Çıktı: her figür için PDF + EPS (vektör), TIFF 600 dpi, PNG 300 dpi.
Stil: Springer ölçüleri (tek sütun 84 mm, tam genişlik 174 mm), Arial/Helvetica 7–8 pt, çizgi ≥ 0.5 pt,
renk körlüğüne uygun palet (Okabe–Ito), sıralı parametreler tek ton, analitik sonuç kesikli çizgi, ölçüm = işaretçi + %95 GA.
Colab'da çalışır (matplotlib, numpy, scipy yeterli)."""
import sys, os, json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

SRC = sys.argv[1] if len(sys.argv) > 1 else '.'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'figures'
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4
mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'legend.frameon': False, 'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': False,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold',
    'mathtext.default': 'it', 'axes.titlelocation': 'center', 'figure.constrained_layout.use': True, 'savefig.dpi': 600, 'figure.dpi': 150})
# Okabe–Ito
PANEL_CASE = 'lower'          # Springer: 'lower' (a, b, c); gerekirse 'upper'
C = dict(damaged='#000000', selective='#B34F00', target='#A8558A', fam='#000000', gain='#000000', grey='#999999', note='#555555')
DCOL = {'sign0.0': '#000000', 'hb0.1': '#0072B2', 'hb0.2': '#007A5A'}


def _lum(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]; c = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


for _h in list(C.values()) + list(DCOL.values()):
    if _h not in (C['grey'],):
        assert 1.05 / (_lum(_h) + 0.05) >= 4.5, f'kontrast < 4.5:1: {_h}'
DYN = [('sign0.0', 'sign'), ('hb0.1', 'heat-bath, TF = 0.1'), ('hb0.2', 'heat-bath, TF = 0.2')]

J = {}
for l in open(os.path.join(SRC, 'exp6_raw.jsonl')):
    r = json.loads(l); J[r['name']] = r
TC = stats.t.ppf(.975, 11)


def ci(x): x = np.asarray(x); return TC * x.std(ddof=1) / np.sqrt(len(x))
def net(nm, k): return np.array([n[k]['obs'] - n[k]['null'] for n in J[nm]['nets']])
def evals(nm): return np.array([n['e'] for n in J[nm]['nets']])


def PL(s): return s.lower() if PANEL_CASE == 'lower' else s.upper()


def label(ax, s, **_):
    s = PL(s)
    ax.set_title(s, loc='left', fontsize=10, fontweight='bold', x=-0.02 if ax.get_subplotspec().colspan.start else -0.22)


def save(fig, name):
    for ext, kw in [('pdf', {}), ('eps', {}), ('png', dict(dpi=300)), ('tiff', dict(dpi=600, pil_kwargs={'compression': 'tiff_lzw'}))]:
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), **kw)
    plt.close(fig)


# ------------------------------------------------------------------ F3: miktar (üst sıra) ve değişim (alt sıra)
def fig3():
    fig, axs = plt.subplots(2, 3, figsize=(174 * MM, 108 * MM), sharey='row')
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.04, wspace=0.04, hspace=0.06)
    for j, (k, title) in enumerate(DYN):
        ax = axs[0, j]
        # hasarlı sabit α: analitik sıfır (P4) + ölçülen e noktaları (Δ = 0 tam, D1a)
        ed = [0.0] + [evals(f'D1a w0.5 a{a}').mean() for a in (.25, .5, .75, 1)]
        ax.axhline(0, color=C['damaged'], lw=0.8, ls='--', zorder=1)
        ax.plot(ed, np.zeros(len(ed)), 'o', ms=3, mfc='white', mec=C['damaged'], mew=0.8, zorder=3)
        # seçici kural, α ∈ {0, .25, .5, .75, 1}
        nms = [f'F3a intact a{a}' for a in (.25, .5, .75, 1.0)]
        ex = np.r_[0, [evals(n).mean() for n in nms]]; exe = np.r_[0, [ci(evals(n)) for n in nms]]
        y = np.r_[0, [net(n, k).mean() for n in nms]]; ye = np.r_[0, [ci(net(n, k)) for n in nms]]
        ax.errorbar(ex, y, yerr=ye, xerr=exe, color=C['selective'], marker='s', ms=3, lw=1, elinewidth=0.6, capsize=0)
        ax.set_title(title, pad=3); ax.set_xlim(-0.04, 1.08); ax.set_ylim(-0.015, 0.215); ax.set_xlabel('effective compensation $e$')
        if j == 0:
            ax.set_ylabel('net order trace')
            ax.text(0.58, 0.165, 'selective', color=C['selective'], ha='right')
            ax.text(1.03, 0.010, 'damaged, constant $\\alpha$\n(exact 0, P4)', color=C['damaged'], ha='right', va='bottom', linespacing=1.0)
        label(ax, 'ABC'[j], dx=-0.18 if j else -0.30)
        # alt sıra: değişim
        ax = axs[1, j]
        for ab, es, mfc in [(.85, (0, .05, .10, .15), 'white'), (.70, (0, .05, .10, .15, .20, .25, .30), C['fam'])]:
            col = C['fam']
            nms = [f'F3b ab{ab} e{e:.2f}' for e in es[1:]]
            y = np.r_[0, [net(n, k).mean() for n in nms]]; ye = np.r_[0, [ci(net(n, k)) for n in nms]]
            ax.errorbar(es, y, yerr=ye, color=col, mfc=mfc, mec=col, mew=0.8, marker='o', ms=3.5, lw=1, elinewidth=0.6, capsize=0, ls='-' if mfc != 'white' else '--')
            if j == 0:
                ax.text(es[-1] + 0.012, y[-1] - (0.004 if ab == .85 else 0), f'$\\bar\\alpha$ = {ab}' + (' (open)' if ab == .85 else ''), color=col, va='top' if ab == .85 else 'center')
        ax.axhline(0, color=C['grey'], lw=0.5, ls=':', zorder=0)
        ax.set_xlabel('stage-to-stage variation $\\varepsilon$'); ax.set_xlim(-0.015, 0.40)
        if j == 0: ax.set_ylabel('net order trace')
        label(ax, 'DEF'[j], dx=-0.18 if j else -0.30)
    save(fig, 'Fig3_amount_vs_variation')


# ------------------------------------------------------------------ F5: telafi faydası – TF
def fig5():
    x = J['F5 const1']['nets']; keys = ['sign0.0', 'hb0.05', 'hb0.1', 'hb0.15', 'hb0.2', 'hb0.3']; tf = [0, .05, .1, .15, .2, .3]
    g = [np.array([n[k]['ovl'] - n[k]['nc'] for n in x]) for k in keys]
    fig, ax = plt.subplots(figsize=(84 * MM, 55 * MM))
    ax.axhline(0, color=C['grey'], lw=0.5, ls=':')
    ax.errorbar(tf, [v.mean() for v in g], yerr=[ci(v) for v in g], color=C['gain'], marker='o', ms=3.5, lw=1, elinewidth=0.6, capsize=0)
    ax.annotate('sign (TF = 0)', xy=(0, g[0].mean()), xytext=(0.035, 0.035), arrowprops=dict(arrowstyle='-', lw=0.5))
    ax.set_xlabel('noise level TF'); ax.set_ylabel('compensation benefit\n($\\Delta$ overlap)')
    ax.set_xlim(-0.01, 0.31)
    save(fig, 'Fig5_benefit_vs_noise')


# ------------------------------------------------------------------ Ek: kümülatif hedef, d* ekseni
def figS_target():
    ds = (0, .1, .2, .3, .4); mk = dict(zip([k for k, _ in DYN], ['o', 's', '^']))
    fig, ax = plt.subplots(figsize=(84 * MM, 58 * MM))
    shades = DCOL
    for k, title in DYN:
        y = [net(f'F3a target d{d}', k).mean() for d in ds]; ye = [ci(net(f'F3a target d{d}', k)) for d in ds]
        ax.errorbar(np.array(ds) + {'sign0.0': -.006, 'hb0.1': 0, 'hb0.2': .006}[k], y, yerr=ye, color=shades[k], marker=mk[k], ms=3.5,
                    lw=1, elinewidth=0.6, capsize=0, label=title)
    ax.axhline(0, color=C['grey'], lw=0.5, ls=':')
    ax.set_xlabel('target onset $d^*$'); ax.set_ylabel('net order trace'); ax.legend(loc='upper left', handlelength=1.5)
    save(fig, 'FigS_cumulative_target')


import re
from collections import Counter
DMK = {'sign0.0': 'o', 'hb0.1': 's', 'hb0.2': '^'}
DLAB = dict(DYN)


def dyn_legend(ax, **kw):
    for k, t in DYN:
        ax.errorbar([], [], yerr=[], color=DCOL[k], marker=DMK[k], ms=3.5, ls='none', label=t)
    ax.legend(handletextpad=0.3, **kw)


# ------------------------------------------------------------------ F4: net iz (permütasyon null'ı)
def parse_nulls(path):
    out = {}; cur = None
    for l in open(path):
        m = re.match(r'# null, TF=(\S+), p_del=(\S+),', l)
        if m: cur = ({'sign': 'sign0.0', '0.1': 'hb0.1', '0.2': 'hb0.2'}[m.group(1)], m.group(2)); continue
        m = re.match(r'\| (.+?) \| ([\d.]+) \| ([\d.]+) \| ([+-][\d.]+) ± ([\d.]+) \| (\d+)/12 \|', l)
        if m and cur: out[(cur, m.group(1).strip())] = (float(m.group(4)), float(m.group(5)))
    return out


def fig4():
    CELLS = [('damaged, decreasing $\\alpha_k$', 'F3b ab0.85 e0.15', 'T3b hasarlı azalan α_k'),
             ('damaged, $\\alpha(d)$', 'S2 dglob d0.35', 'α(d)'),
             ('cumulative target', 'F3a target d0.2', 'kümülatif hedef'),
             ('selective, $\\alpha$ = 1', 'F3a intact a1.0', 'seçici α=1')]
    N29 = parse_nulls(os.path.join(SRC, 'exp5_nulls_raw.txt'))
    fig = plt.figure(figsize=(174 * MM, 62 * MM)); gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.15, 1.15])
    # A: kavram — 12 ağda gözlenen Δ ve null (ortalama → %95), örnek hücre
    ax = fig.add_subplot(gs[0]); nets = J['F3b ab0.85 e0.15']['nets']; k = 'sign0.0'
    order = np.argsort([n[k]['obs'] for n in nets])
    for i, j in enumerate(order):
        n = nets[j][k]; ax.plot([n['null'], n['q95']], [i, i], color='#BBBBBB', lw=3, solid_capstyle='butt')
        ax.plot(n['obs'], i, 'o', color='black' if n['obs'] > n['q95'] else 'white', mec='black', ms=3.5, mew=0.8)
    ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xlabel('order effect $\\Delta$')
    ax.set_ylabel('network'); ax.set_xlim(0, None)
    ax.plot([], [], color='#BBBBBB', lw=3, label='null: mean–95th pct.')
    ax.plot([], [], 'o', color='black', ms=3.5, label='observed > 95th')
    ax.plot([], [], 'o', color='white', mec='black', ms=3.5, mew=0.8, label='observed ≤ 95th')
    ax.legend(loc='upper left', fontsize=8, handlelength=1.2, borderaxespad=0.1); ax.set_ylim(-0.7, 15.2)
    label(ax, 'A')
    # B, C: net iz, p = 0.42 (ağ başına, exp6) ve p = 0.29 (exp5 özet)
    for pi, (p, title) in enumerate([('0.42', '$p_{del}$ = 0.42 (lamina III)'), ('0.29', '$p_{del}$ = 0.29 (lamina V)')]):
        ax = fig.add_subplot(gs[pi + 1])
        for ci_, (lab, nm, key) in enumerate(CELLS):
            for di, (dk, _) in enumerate(DYN):
                y = ci_ + (di - 1) * 0.22
                if p == '0.42': v = net(nm, dk); m, e = v.mean(), ci(v)
                else: m, e = N29.get(((dk, p), key), (np.nan, np.nan))
                ax.errorbar(m, y, xerr=e, color=DCOL[dk], marker=DMK[dk], ms=3.5, elinewidth=0.6, capsize=0)
        ax.axvline(0, color=C['grey'], lw=0.5, ls=':')
        ax.set_yticks(range(len(CELLS))); ax.set_yticklabels([c[0] for c in CELLS] if pi == 0 else [])
        ax.invert_yaxis(); ax.set_xlabel('net order trace'); ax.set_title(title, pad=3); ax.set_xlim(-0.01, 0.2)
        if pi == 0:
            dyn_legend(ax, loc='upper right', fontsize=8)
        if pi == 1:
            ax.text(0.03, 1.8, '$\\alpha(d)$: $d$ never\nreaches $d^*$', fontsize=8, va='center', color=C['note'])
        label(ax, 'BC'[pi])
    save(fig, 'Fig4_net_trace')


# ------------------------------------------------------------------ F6: en iyi sıra (keşifsel)
def fig6():
    nets = J['F3b ab0.85 e0.15']['nets']
    orders = ['R1→R2→R3', 'R1→R3→R2', 'R2→R1→R3', 'R2→R3→R1', 'R3→R1→R2', 'R3→R2→R1']
    M = np.array([[Counter(n[k]['best'] for n in nets).get(o, 0) for k, _ in DYN] for o in orders])
    sch = (1, .85, .7)
    def assign(o):
        rs = o.split('→'); a = {r: sch[i] for i, r in enumerate(rs)}; return f"({a['R1']:.2f}, {a['R2']:.2f}, {a['R3']:.2f})".replace('1.00', '1')
    fig, ax = plt.subplots(figsize=(84 * MM, 62 * MM))
    cm6 = mpl.colors.LinearSegmentedColormap.from_list('g6', ['#FFFFFF', '#4D4D4D'])
    im = ax.imshow(M, cmap=cm6, vmin=0, vmax=12, aspect='auto')
    for i in range(6):
        for j in range(3):
            ax.text(j, i, M[i, j], ha='center', va='center', color='white' if M[i, j] > 6 else 'black', fontsize=8)
    ax.set_xticks(range(3)); ax.set_xticklabels(['sign', 'HB 0.1', 'HB 0.2'])
    ax.set_yticks(range(6)); ax.set_yticklabels([f'{o.replace("→", " → ")}   {assign(o)}' for o in orders])
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]
    ax.set_xlabel('dynamics'); ax.set_title('order   ($\\alpha_{R1}$, $\\alpha_{R2}$, $\\alpha_{R3}$)', loc='left', x=-0.82, fontsize=8, pad=4)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.03); cb.set_label('networks with best order'); cb.outline.set_linewidth(0.5)
    save(fig, 'Fig6_best_order')


# ------------------------------------------------------------------ Ekler
def figS1_weakening():
    ws = (0.3, 0.5, 0.7, 1.0)
    def nm(w, c):
        base = {'sched': 'F3b ab0.85 e0.15', 'intact1': 'F3a intact a1.0', 'target.2': 'F3a target d0.2'}
        return base[c] if w == 0.5 else f'S1 w{w} {c}'
    fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 55 * MM), sharey=True)
    for j, (k, t) in enumerate(DYN):
        ax = axs[j]
        for c, col, mk, lab in [('intact1', C['selective'], 's', 'selective, $\\alpha$ = 1'), ('target.2', C['target'], '^', 'cumulative target'),
                                ('sched', C['damaged'], 'o', 'damaged, decreasing $\\alpha_k$')]:
            y = [net(nm(w, c), k).mean() for w in ws]; e = [ci(net(nm(w, c), k)) for w in ws]
            ax.errorbar(ws, y, yerr=e, color=col, marker=mk, ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=lab)
        ax.axvline(0.5, color=C['grey'], lw=0.5, ls=':'); ax.set_title(t, pad=3); ax.set_xlabel('weakening factor (1 = deletion only)')
        if j == 0: ax.set_ylabel('net order trace')
        if j == 1: ax.legend(loc='upper right', fontsize=8)
        label(ax, 'ABC'[j])
    save(fig, 'FigS1_weakening_factor')


def figS6_load():
    KN = [(25, .05), (40, .08), (60, .12)]
    def nm(K, c): return ({'sched': 'F3b ab0.85 e0.15', 'intact1': 'F3a intact a1.0'}[c] if K == 60 else f'S6 K{K} {c}')
    fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 58 * MM))
    hs = []
    for pi, (c, title) in enumerate([('intact1', 'selective, $\\alpha$ = 1'), ('sched', 'damaged, decreasing $\\alpha_k$')]):
        ax = axs[pi]
        for k, t in DYN:
            y = [net(nm(K, c), k).mean() for K, _ in KN]; e = [ci(net(nm(K, c), k)) for K, _ in KN]
            h = ax.errorbar([x for _, x in KN], y, yerr=e, color=DCOL[k], marker=DMK[k], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)
            if pi == 0: hs.append(h)
            ceil = [np.mean([n[k]['nc'] for n in J[nm(K, c)]['nets']]) >= .98 for K, _ in KN]
            for (K, x), cl, yy in zip(KN, ceil, y):
                if cl: ax.plot(x, yy, marker=DMK[k], ms=7, mfc='none', mec=C['grey'], mew=0.6, ls='none')
        ax.axhline(0, color=C['grey'], lw=0.5, ls=':'); ax.set_xticks([.05, .08, .12]); ax.set_xlabel('load $K/N$')
        ax.set_title(title, pad=3)
        if pi == 0: ax.set_ylabel('net order trace')
        label(ax, 'AB'[pi])
    ax = axs[2]
    for k, t in DYN:
        for K, x in KN:
            v = net(nm(K, 'sched'), k); ncv = np.mean([n[k]['nc'] for n in J[nm(K, 'sched')]['nets']])
            ax.errorbar(ncv, v.mean(), yerr=ci(v), color=DCOL[k], marker=DMK[k], ms=3.5, ls='none', elinewidth=0.6, capsize=0)
            if ncv < .98:
                off = {('hb0.2', 25): (6, 0, 'left'), ('hb0.2', 40): (7, -9, 'left'), ('hb0.2', 60): (-5, 0, 'right'),
                       ('hb0.1', 40): (6, 0, 'left'), ('hb0.1', 60): (6, 0, 'left'), ('sign0.0', 60): (6, 0, 'left')}.get((k, K), (6, 0, 'left'))
                ax.annotate(f'{x:.2f}', (ncv, v.mean()), xytext=off[:2], textcoords='offset points', ha=off[2], va='center', fontsize=8, color=DCOL[k])
    ax.axhline(0, color=C['grey'], lw=0.5, ls=':'); ax.set_xlabel('recall without compensation'); ax.set_xlim(0.0, 1.05)
    ax.set_title('damaged, decreasing $\\alpha_k$', pad=3)
    ax.text(0.03, 0.97, 'exploratory', transform=ax.transAxes, fontsize=8, style='italic', va='top', color=C['note'])
    label(ax, 'C')
    from matplotlib.lines import Line2D
    ring = Line2D([], [], marker='o', ms=7, mfc='none', mec=C['grey'], mew=0.6, ls='none', label='ceiling (no-compensation recall ≥ 0.98)')
    fig.legend(handles=hs + [ring], loc='outside upper center', ncol=4, fontsize=8, columnspacing=1.2, handlelength=1.4)
    save(fig, 'FigS6_load_visibility')


def figS7_equal_size():
    orders = ['R1→R2→R3', 'R1→R3→R2', 'R2→R1→R3', 'R2→R3→R1', 'R3→R1→R2', 'R3→R2→R1']
    fig, axs = plt.subplots(1, 2, figsize=(174 * MM, 55 * MM), gridspec_kw=dict(width_ratios=[1.6, 1]))
    ax = axs[0]; w = 0.13
    for i, (k, t) in enumerate(DYN):
        light = tuple(0.35 * np.array(mpl.colors.to_rgb(DCOL[k])) + 0.65)
        for nm, off, col in [('F3a intact a1.0', -w / 2, DCOL[k]), ('S7 equal intact1', w / 2, light)]:
            cnt = Counter(n[k]['best'] for n in J[nm]['nets'])
            xs = np.arange(6) + (i - 1) * 2.2 * w + off
            ax.bar(xs, [cnt.get(o, 0) for o in orders], width=w, color=col, lw=0)
    ax.set_xticks(range(6)); ax.set_xticklabels([o.replace('→', '→\n') for o in orders], fontsize=8, linespacing=0.9)
    ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(integer=True)); ax.set_ylabel('networks with best order'); ax.axhline(7, color=C['grey'], lw=0.5, ls=':')
    ax.text(4.45, 7.3, 'chance $P(\\geq 7) \\approx 0.008$', fontsize=8, ha='right', color=C['note'])
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=C['note'], label='sizes 75/175/250'), Patch(color='#CFCFCF', label='equal sizes')], loc='upper left', fontsize=8); label(ax, 'A')
    ax = axs[1]
    for i, (k, t) in enumerate(DYN):
        for x, nm, mfc in [(0, 'F3a intact a1.0', DCOL[k]), (1, 'S7 equal intact1', 'white')]:
            v = net(nm, k); ax.errorbar(x + (i - 1) * 0.12, v.mean(), yerr=ci(v), color=DCOL[k], marker=DMK[k], mfc=mfc, ms=3.5, elinewidth=0.6, capsize=0)
    ax.set_xticks([0, 1]); ax.set_xticklabels(['75/175/250', 'equal']); ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel('net order trace (selective)'); ax.axhline(0, color=C['grey'], lw=0.5, ls=':'); dyn_legend(ax, loc='upper right', fontsize=8)
    label(ax, 'B')
    save(fig, 'FigS7_equal_sizes')


def figS2_alpha_d():
    ds = (.2, .25, .3, .35)
    fig, ax = plt.subplots(figsize=(84 * MM, 55 * MM))
    for k, t in DYN:
        y = [net(f'S2 dglob d{d}', k).mean() for d in ds]; e = [ci(net(f'S2 dglob d{d}', k)) for d in ds]
        ax.errorbar(np.array(ds) + {'sign0.0': -.003, 'hb0.1': 0, 'hb0.2': .003}[k], y, yerr=e, color=DCOL[k], marker=DMK[k], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)
    ax.set_xlabel('$\\alpha(d)$ onset $d^*$ ($\\kappa$ = 8)'); ax.set_ylabel('net order trace'); ax.set_xticks(ds); ax.legend(loc='upper left', fontsize=8)
    ax.set_ylim(0, None)
    save(fig, 'FigS2_alpha_d')


# ------------------------------------------------------------------ F1: model şeması (kodla çizilir)
def fig1():
    from matplotlib.patches import Circle, Rectangle, FancyArrowPatch, FancyBboxPatch
    fig = plt.figure(figsize=(174 * MM, 62 * MM), layout='none')
    RC = {'R1': '#E6E6E6', 'R2': '#BDBDBD', 'R3': '#8C8C8C'}
    # A: ağ ve bölgeler
    ax = fig.add_axes([0.01, 0.02, 0.25, 0.86]); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis('off'); ax.set_aspect('equal', adjustable='datalim')
    pos = {'R1': (2.6, 7.9), 'R2': (7.2, 7.4), 'R3': (4.8, 4.1)}; n = {'R1': 75, 'R2': 175, 'R3': 250}
    rad = {r: 0.115 * np.sqrt(n[r]) for r in n}
    for a in pos:
        for b in pos:
            if a < b:
                ax.plot(*zip(pos[a], pos[b]), color='#888888', lw=0.8, zorder=0)
    for r, (x, y) in pos.items():
        ax.add_patch(Circle((x, y), rad[r], fc=RC[r], ec='black', lw=0.6, alpha=1, zorder=2))
        ax.text(x, y, f'{r}\n$n$ = {n[r]}', ha='center', va='center', fontsize=8.5, zorder=3, linespacing=1.0)
    ax.text(5, 1.4, '$N$ = 500, $K$ = 60, Hebbian $W_0$\nhomogeneous coupling', ha='center', va='center', fontsize=8.5, linespacing=1.1)
    fig.text(0.005, 0.95, PL('A'), fontsize=10, fontweight='bold', va='top')
    # B: bir evre — kolon hasarı ve iki telafi kuralı (W matrisi, sütunlar = presinaptik)
    sizes = [75, 175, 250]; edges = np.r_[0, np.cumsum(sizes)] / 500
    def wmat(ax, x0, y0, L, dmg, comp, title):
        ax.add_patch(Rectangle((x0, y0), L, L, fc='#F2F2F2', ec='black', lw=0.6))
        for e in edges[1:-1]:
            ax.plot([x0 + e * L] * 2, [y0, y0 + L], color='#AAAAAA', lw=0.4); ax.plot([x0, x0 + L], [y0 + L - e * L] * 2, color='#AAAAAA', lw=0.4)
        for c in comp:
            ax.add_patch(Rectangle((x0 + edges[c] * L, y0), (edges[c + 1] - edges[c]) * L, L, fc='#F0E442', alpha=1, ec='none', zorder=1))
        if dmg is not None:
            ax.add_patch(Rectangle((x0 + edges[dmg] * L, y0), (edges[dmg + 1] - edges[dmg]) * L, L, fc='#F0E442' if dmg in comp else 'white',
                                   ec='black', hatch='////', lw=0.6, zorder=2))
        for i, r in enumerate(['R1', 'R2', 'R3']):
            ax.text(x0 + (edges[i] + edges[i + 1]) / 2 * L, y0 + L + 0.25, r, ha='center', va='bottom', fontsize=8, color='black')
        ax.text(x0 + L / 2, y0 - 0.35, title, ha='center', va='top', fontsize=8.5, linespacing=1.1)
    ax = fig.add_axes([0.28, 0.02, 0.40, 0.86]); ax.set_xlim(0, 16); ax.set_ylim(0, 10); ax.axis('off')
    wmat(ax, 0.3, 3.0, 3.8, 1, [], 'damage (stage R2)')
    wmat(ax, 6.0, 3.0, 3.8, 1, [1], 'damaged rule')
    wmat(ax, 11.7, 3.0, 3.8, 1, [0, 2], 'selective rule')
    for x in (4.4, 10.1):
        ax.add_patch(FancyArrowPatch((x, 4.9), (x + 1.3, 4.9), arrowstyle='-|>', mutation_scale=7, lw=0.8, color='black'))
    ax.text(10.75, 5.45, 'or', ha='center', fontsize=8.5)
    ax.text(0.3, 9.3, 'hatched: weakened × 0.5, then deleted with prob. $p_{del}$\nyellow: rescaled, row $i$ by $f_i = 1 + \\alpha\\, d_i/s_i$', fontsize=8, ha='left', va='top', linespacing=1.2)
    fig.text(0.285, 0.95, PL('B'), fontsize=10, fontweight='bold', va='top')
    # C: protokol
    ax = fig.add_axes([0.70, 0.02, 0.30, 0.86]); ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis('off')
    steps = [('damage $R_{\\pi(1)}$ + compensate ($\\alpha_1$)', 8.2), ('damage $R_{\\pi(2)}$ + compensate ($\\alpha_2$)', 6.2),
             ('damage $R_{\\pi(3)}$ + compensate ($\\alpha_3$)', 4.2), ('recall: overlap with stored patterns', 2.2)]
    for i, (t, y) in enumerate(steps):
        ax.add_patch(FancyBboxPatch((0.4, y - 0.65), 9.2, 1.3, boxstyle='round,pad=0.02,rounding_size=0.25', fc='white' if i < 3 else '#F2F2F2', ec='black', lw=0.6))
        ax.text(5, y, t, ha='center', va='center', fontsize=8.5)
        if i < 3:
            ax.add_patch(FancyArrowPatch((5, y - 0.68), (5, y - 1.32), arrowstyle='-|>', mutation_scale=9, lw=0.9, color='black'))
    ax.text(5, 0.9, 'all 6 orders $\\pi$, same final damage;\norder effect $\\Delta$ = max − min over orders', ha='center', va='center', fontsize=8.5, linespacing=1.1)
    fig.text(0.70, 0.95, PL('C'), fontsize=10, fontweight='bold', va='top')
    save(fig, 'Fig1_model')


if __name__ == '__main__':
    fig1(); fig3(); fig4(); fig5(); fig6(); figS_target(); figS1_weakening(); figS2_alpha_d(); figS6_load(); figS7_equal_size(); print('ok', sorted(os.listdir(OUT)))
