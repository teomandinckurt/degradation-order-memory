"""Ek negatif testler (figures_v8): her biri tek satır bozar; denetim yakalarsa çıkış 1."""
import sys, subprocess, tempfile, os
src = open(sys.argv[1]).read(); A = sys.argv[2]
T = {
 'S1: panel başlıkları kaydırıldı': ("ax.set_title(t, pad=3); ax.set_xlabel('weakening factor", "ax.set_title(DYN[(j + 1) % 3][1], pad=3); ax.set_xlabel('weakening factor"),
 'Fig4: dinamik kaydırmaları takas': ("y = ci_ + (di - 1) * 0.22", "y = ci_ + (1 - di) * 0.22"),
 'S6: kural panelleri takas': ("for pi, (c, title) in enumerate([('intact1', 'selective, $\\\\alpha$ = 1'), ('sched', 'damaged, decreasing $\\\\alpha_k$')]):",
                               "for pi, (c, title) in enumerate([('sched', 'selective, $\\\\alpha$ = 1'), ('intact1', 'damaged, decreasing $\\\\alpha_k$')]):"),
 'S7b: boyut sütunları takas': ("for x, nm, mfc, key in [(0, 'F3a intact a1.0'", "for x, nm, mfc, key in [(1, 'F3a intact a1.0'"),
 'S1: kural renkleri takas': ("[('intact1', C['selective'], 's',", "[('intact1', C['target'], 's',"),
 'Fig3: ε ekseni kayık (ε yerine ε+0.05)': ("ax.errorbar(es, y, yerr=ye, color=col, mfc=mfc", "ax.errorbar(np.array(es) + 0.05, y, yerr=ye, color=col, mfc=mfc"),
}
for name, (a, b) in T.items():
    assert src.count(a) == 1, (name, src.count(a))
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'f.py'); open(p, 'w').write(src.replace(a, b))
        r = subprocess.run([sys.executable, p, A, os.path.join(d, 'out')], capture_output=True, text=True)
        crash = 'Traceback' in r.stderr
        print(f"{name:<40} çıkış {r.returncode}  {'ÇÖKTÜ (test geçersiz)' if crash else ('YAKALANDI' if r.returncode else 'YAKALANMADI')}")
