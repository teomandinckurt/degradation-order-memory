"""figures_v3.py — makale figürleri (bu sürüm: F3, F5, S-target).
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
C = dict(damaged='#000000', selective='#D55E00', target='#0072B2', fam='#CC79A7', gain='#009E73', grey='#999999')
DYN = [('sign0.0', 'sign'), ('hb0.1', 'heat-bath, TF = 0.1'), ('hb0.2', 'heat-bath, TF = 0.2')]

J = {}
for l in open(os.path.join(SRC, 'exp6_raw.jsonl')):
    r = json.loads(l); J[r['name']] = r
TC = stats.t.ppf(.975, 11)


def ci(x): x = np.asarray(x); return TC * x.std(ddof=1) / np.sqrt(len(x))
def net(nm, k): return np.array([n[k]['obs'] - n[k]['null'] for n in J[nm]['nets']])
def evals(nm): return np.array([n['e'] for n in J[nm]['nets']])


def label(ax, s, **_):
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
                ax.text(es[-1] + 0.012, y[-1], f'$\\bar\\alpha$ = {ab}', color=col, va='center')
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
    shades = dict(zip([k for k, _ in DYN], ['#000000', '#0072B2', '#56B4E9']))
    for k, title in DYN:
        y = [net(f'F3a target d{d}', k).mean() for d in ds]; ye = [ci(net(f'F3a target d{d}', k)) for d in ds]
        ax.errorbar(np.array(ds) + {'sign0.0': -.006, 'hb0.1': 0, 'hb0.2': .006}[k], y, yerr=ye, color=shades[k], marker=mk[k], ms=3.5,
                    lw=1, elinewidth=0.6, capsize=0, label=title)
    ax.axhline(0, color=C['grey'], lw=0.5, ls=':')
    ax.set_xlabel('target onset $d^*$'); ax.set_ylabel('net order trace'); ax.legend(loc='upper left', handlelength=1.5)
    save(fig, 'FigS_cumulative_target')


if __name__ == '__main__':
    fig3(); fig5(); figS_target(); print('ok', sorted(os.listdir(OUT)))
