"""audit_fig_neg_v1.py — figures_v7 anahtarlı denetimine konum/etiket/renk/hata çubuğu negatif testleri.
Her test figures_v7.py'nin bir kopyasını tek satır bozarak üretir ve koşar; denetim yakalarsa çıkış kodu 1 olmalı.
Kullanım: python audit_fig_neg_v1.py <figures_v7.py> <analysis klasörü>"""
import sys, subprocess, tempfile, os
src = open(sys.argv[1]).read(); A = sys.argv[2]
T = {
 'Fig5: TF ekseni ters sırada': ("tf = [0, .05, .1, .15, .2, .3]", "tf = [.3, .2, .15, .1, .05, 0]"),
 'Fig4: satır etiketleri kaydırıldı': ("ax.set_yticklabels([c[0] for c in CELLS] if pi == 0 else [])",
                                       "ax.set_yticklabels([c[0] for c in CELLS[1:]+CELLS[:1]] if pi == 0 else [])"),
 'S2: dinamik renkleri takas': ("y, yerr=e, color=DCOL[k], marker=DMK[k], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)\n    ax.set_xlabel", "y, yerr=e, color=DCOL[DK[2-DK.index(k)]], marker=DMK[k], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)\n    ax.set_xlabel"),
 'Fig3: hata çubuğu 2 kat': ("ye = np.r_[0, [ci(net(n, k)) for n in nms]]\n        ax.errorbar(ex", "ye = np.r_[0, [2*ci(net(n, k)) for n in nms]]\n        ax.errorbar(ex"),
}
for name, (a, b) in T.items():
    assert src.count(a) == 1, name
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'f.py'); open(p, 'w').write(src.replace(a, b))
        r = subprocess.run([sys.executable, p, A, os.path.join(d, 'out')], capture_output=True, text=True)
        crash = 'Traceback' in r.stderr
        print(f"{name:<36} çıkış {r.returncode}  {'ÇÖKTÜ (test geçersiz)' if crash else ('YAKALANDI' if r.returncode else 'YAKALANMADI')}")
