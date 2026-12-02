import numpy as np, itertools
exec(open('audit_snr_v1.py').read().split('M1={')[0])
grid=np.round(np.arange(0,1.01,0.1),2)
# deficit-weighted effective alpha (same weights auditor used)
wts={r:n[r]*np.mean([cc(x,r)*n[x] for x in R]) for r in R}; W=sum(wts.values())
best_u=max(itertools.product(grid,repeat=3),key=lambda a:snr(dict(zip(R,a))))
print('unconstrained max', best_u, snr(dict(zip(R,best_u))))
cands=[a for a in itertools.product(grid,repeat=3) if abs(sum(a[i]*wts[R[i]] for i in range(3))/W-0.85)<0.02]
b=max(cands,key=lambda a:snr(dict(zip(R,a)))); w=min(cands,key=lambda a:snr(dict(zip(R,a))))
print('eff~0.85 best',b,snr(dict(zip(R,b))),' worst',w,snr(dict(zip(R,w))))
print('ref (.7,.85,1)',snr(dict(zip(R,(.7,.85,1)))))
