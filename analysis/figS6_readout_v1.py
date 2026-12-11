"""figS6_readout_v1.py — Ek figür S6: ısı banyosunda sıra izinin ve telafi faydasının okuma zamanına bağımlılığı.
Girdi: readout_time_v1_TF0.1.npz, readout_time_v1_TF0.2.npz (readout_time_v1.py). Çıktı: figures/FigS6_readout_time.{pdf,png,eps,tiff}.
Stil figures_v11.py ile aynı (Springer ölçüleri, 8 pt, Okabe–Ito; renk = dinamik: TF 0.1 mavi, TF 0.2 yeşil).
Panel: (a) hasarlı kural, azalan takvim; (b) seçici kural α=1; (c) telafi faydası m(sabit α=1) − m(telafisiz).
Kesikli dikey çizgi: ön-kayıtlı okuma zamanı (50 güncelleme). Hata çubukları: 12 ağ üzerinden %95 GA.
Kullanım: python figS6_readout_v1.py [analysis klasörü] [çıktı klasörü]"""
import sys, os
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

SRC = sys.argv[1] if len(sys.argv) > 1 else '.'
OUT = sys.argv[2] if len(sys.argv) > 2 else '../figures'
MM = 1 / 25.4
mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'legend.frameon': False, 'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': False,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold',
    'mathtext.default': 'it', 'figure.constrained_layout.use': True, 'savefig.dpi': 600, 'figure.dpi': 150})
DCOL = {0.1: '#0072B2', 0.2: '#007A5A'}
TC = stats.t.ppf(.975, 11)
ci = lambda x: TC * np.std(x, ddof=1, axis=-1) / np.sqrt(x.shape[-1])

D = {tf: np.load(os.path.join(SRC, f'readout_time_v1_TF{tf}.npz')) for tf in (0.1, 0.2)}
fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 55 * MM))
panels = [('sched_net', 'Damaged rule, decreasing', 'Net order trace (overlap)'),
          ('intact_net', 'Selective rule, $\\alpha=1$', 'Net order trace (overlap)'),
          ('benefit', 'Compensation benefit', 'Recall with minus without\ncompensation (overlap)')]
for ax, (key, title, ylab), lab in zip(axs, panels, 'abc'):
    for tf, d in D.items():
        ts = d['TS']; y = d[key]
        ax.errorbar(ts, y.mean(1), yerr=ci(y), color=DCOL[tf], marker='o', ms=3, lw=1.0, capsize=2, elinewidth=0.6,
                    label=f'TF = {tf}')
    ax.axvline(50, color='#555555', ls='--', lw=0.6)
    ax.axhline(0, color='#999999', lw=0.5)
    ax.set_xscale('log'); ax.set_xticks([20, 50, 100, 200, 500]); ax.set_xticklabels(['20', '50', '100', '200', '500'])
    ax.minorticks_off(); ax.set_xlabel('Readout time (updates)'); ax.set_ylabel(ylab); ax.set_title(title)
    ax.set_title(lab, loc='left', fontsize=10, fontweight='bold')
    ax.set_ylim(bottom=min(0, ax.get_ylim()[0]))
axs[0].set_ylim(top=0.028)
axs[0].legend(loc='upper right', title='heat-bath', title_fontsize=8, handlelength=1.5)
os.makedirs(OUT, exist_ok=True)
for ext, kw in (('pdf', {}), ('eps', {}), ('png', dict(dpi=300)), ('tiff', dict(dpi=600, pil_kwargs={'compression': 'tiff_lzw'}))):
    fig.savefig(os.path.join(OUT, f'FigS6_readout_time.{ext}'), **kw)
print('FigS6 kaydedildi')
