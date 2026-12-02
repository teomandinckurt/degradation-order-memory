import sys; sys.argv=['x','12','10']
sys.path.insert(0,'/home/claude/exp1')
import exp1_v2 as E
print(E.HDR)
for weak in (0.5,1.0):
    for cell in ('dglob','drow'):
        E.set_cfg(weak=weak)
        print(E.fmt(E.run_cell(cell, dict(dstar=0.35,kappa=8), f'kalibre α(d) d*=0.35 κ=8, {cell}, zayıflatma={weak}')), flush=True)
    E.set_cfg(weak=weak)
    print(E.fmt(E.run_cell('const', dict(alpha=0.0), f'telafi yok, zayıflatma={weak}')), flush=True)
