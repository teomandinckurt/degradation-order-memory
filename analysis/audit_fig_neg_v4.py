"""audit_fig_neg_v4.py — figures_v9: lejant/halka/ısı haritası negatif testleri."""
import sys, subprocess, tempfile, os
src = open(sys.argv[1]).read(); A = sys.argv[2]
T = {
 'S6: tavan halkası eşiği 0.50': ("                if ncv >= .98: ax.plot(x, yy, marker='o', ms=8", "                if ncv >= .50: ax.plot(x, yy, marker='o', ms=8"),
 'Fig6: ısı haritası satırları kaydı': ("im = ax.imshow(M, cmap=cm6", "im = ax.imshow(np.roll(M, 1, 0), cmap=cm6"),
 'Fig4a: lejant dolgu takası': ("ax.plot([], [], 'o', color='black', ms=3.5, label='observed > 95th')", "ax.plot([], [], 'o', color='white', mec='black', ms=3.5, label='observed > 95th')"),
}
for name, (a, b) in T.items():
    assert src.count(a) == 1, (name, src.count(a))
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'f.py'); open(p, 'w').write(src.replace(a, b))
        r = subprocess.run([sys.executable, p, A, os.path.join(d, 'out')], capture_output=True, text=True)
        crash = 'Traceback' in r.stderr
        print(f"{name:<38} çıkış {r.returncode}  {'ÇÖKTÜ (test geçersiz)' if crash else ('YAKALANDI' if r.returncode else 'YAKALANMADI')}")
