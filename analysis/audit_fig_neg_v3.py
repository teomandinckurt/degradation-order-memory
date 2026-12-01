"""audit_fig_neg_v3.py — figures_v8 için ikinci sınıf negatif testler: değer, konum ve kenar rengi doğru,
ama anlam taşıyan başka bir kodlama (dolgu, işaretçi şekli, lejant metni, çubuk dolgusu) bozuk.
Kullanım: python audit_fig_neg_v3.py <figures_v8.py> <analysis klasörü>"""
import sys, subprocess, tempfile, os
src = open(sys.argv[1]).read(); A = sys.argv[2]
T = {
 'Fig4a: dolu/boş (>95. yüzdelik) ters': ("color='black' if n['obs'] > n['q95'] else 'white'", "color='white' if n['obs'] > n['q95'] else 'black'"),
 'Fig3: ᾱ aileleri dolgu takası': ("[(.85, (0, .05, .10, .15), 'white'), (.70, (0, .05, .10, .15, .20, .25, .30), C['fam'])]",
                                   "[(.85, (0, .05, .10, .15), C['fam']), (.70, (0, .05, .10, .15, .20, .25, .30), 'white')]"),
 'S2: işaretçi şekli takası': ("y, yerr=e, color=DCOL[k], marker=DMK[k], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)\n    ax.set_xlabel",
                               "y, yerr=e, color=DCOL[k], marker=DMK[DK[2-DK.index(k)]], ms=3.5, lw=1, elinewidth=0.6, capsize=0, label=t)\n    ax.set_xlabel"),
 'S1: lejant metinleri takası': ("('intact1', C['selective'], 's', 'selective, $\\\\alpha$ = 1')", "('intact1', C['selective'], 's', 'damaged, decreasing $\\\\alpha_k$')"),
 'S7a: dolu/boş çubuk takası': ("[('F3a intact a1.0', -w / 2, True), ('S7 equal intact1', w / 2, False)]", "[('F3a intact a1.0', -w / 2, False), ('S7 equal intact1', w / 2, True)]"),
 'S7b: dolu/boş işaretçi takası': ("[(0, 'F3a intact a1.0', DCOL[k],", "[(0, 'F3a intact a1.0', 'white',"),
}
for name, (a, b) in T.items():
    assert src.count(a) == 1, (name, src.count(a))
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'f.py'); open(p, 'w').write(src.replace(a, b))
        r = subprocess.run([sys.executable, p, A, os.path.join(d, 'out')], capture_output=True, text=True)
        crash = 'Traceback' in r.stderr
        print(f"{name:<38} çıkış {r.returncode}  {'ÇÖKTÜ (test geçersiz)' if crash else ('YAKALANDI' if r.returncode else 'YAKALANMADI')}")
