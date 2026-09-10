"""
06_compensation_exhaustion.py
=============================
Limited compensation capacity (Cmax ceiling): does order determine
survival vs collapse when homeostatic resources are finite?

Fine-grained Cmax × severity grid.
"""
import numpy as np
from itertools import permutations
from scipy import stats

N=500; K=60; noise_level=0.10; comp=1.0; n_rep=50
n1=75; n2=175; n3=N-n1-n2
R1=np.arange(0,n1); R2=np.arange(n1,n1+n2); R3=np.arange(n1+n2,N)
region_map={'R1':R1,'R2':R2,'R3':R3}

np.random.seed(42)
patterns=np.sign(np.random.randn(K,N)); patterns[patterns==0]=1
W0=(1.0/N)*(patterns.T@patterns); np.fill_diagonal(W0,0)
cs=np.ones((N,N))
cs[np.ix_(R1,R1)]=2.0; cs[np.ix_(R2,R2)]=1.5; cs[np.ix_(R3,R3)]=0.8
cs[np.ix_(R1,R2)]=1.8; cs[np.ix_(R2,R1)]=1.8
cs[np.ix_(R1,R3)]=1.2; cs[np.ix_(R3,R1)]=1.2
cs[np.ix_(R2,R3)]=0.6; cs[np.ix_(R3,R2)]=0.6
W0=W0*cs; np.fill_diagonal(W0,0)
W_baseline=W0.copy()

def retrieve(W, state, max_iter=50):
    for t in range(max_iter):
        new=np.sign(W@state); new[new==0]=1
        if np.array_equal(new,state): return new
        state=new
    return state

def degrade_compensate_capped(W, W_ref, region, severity, comp_str, Cmax, W_base):
    Wd=W.copy()
    Wd[:,region]*=(1-severity); Wd[region,:]*=(1-severity)
    for i in range(len(Wd)):
        tb=np.abs(W_ref[i,:]).sum(); ta=np.abs(Wd[i,:]).sum()
        if ta>0 and tb>0:
            lost=1.0-(ta/tb); surviving=np.ones(len(Wd)); surviving[region]=0
            Wd[i,:]*=(1.0+surviving*lost*comp_str)
    if Cmax is not None:
        ceiling=np.abs(W_base)*Cmax
        pos_mask=W_base>0; neg_mask=W_base<0
        Wd[pos_mask]=np.minimum(Wd[pos_mask], ceiling[pos_mask])
        Wd[neg_mask]=np.maximum(Wd[neg_mask], -ceiling[neg_mask])
    np.fill_diagonal(Wd,0); return Wd

def eval_overlap_fixed_noise(W, patterns, noisy_cues):
    overlaps=[]
    for mu in range(len(patterns)):
        final=retrieve(W, noisy_cues[mu].copy())
        overlaps.append(np.dot(final,patterns[mu])/(np.linalg.norm(final)*np.linalg.norm(patterns[mu])))
    return np.mean(overlaps), np.array(overlaps)

def rm_anova(results, n_rep):
    k=len(results); grand_mean=results.mean()
    cond_means=results.mean(axis=1); subj_means=results.mean(axis=0)
    SS_between=n_rep*np.sum((cond_means-grand_mean)**2)
    SS_subjects=k*np.sum((subj_means-grand_mean)**2)
    SS_total=np.sum((results-grand_mean)**2)
    SS_error=SS_total-SS_between-SS_subjects
    if SS_error>0:
        F=(SS_between/(k-1))/(SS_error/((k-1)*(n_rep-1)))
        p=1-stats.f.cdf(F,k-1,(k-1)*(n_rep-1))
        eta=SS_between/(SS_between+SS_error)
    else: F=np.nan; p=np.nan; eta=np.nan
    return F, p, eta

all_perms=list(permutations(['R1','R2','R3']))
perm_names=['→'.join(p) for p in all_perms]

all_noisy_cues=[]
for rep in range(n_rep):
    np.random.seed(1000+rep)
    cues=np.zeros_like(patterns)
    for mu in range(K):
        cue=patterns[mu].copy(); cue[np.random.rand(N)<noise_level]*=-1; cues[mu]=cue
    all_noisy_cues.append(cues)

cmax_values=[1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 2.0, None]
sev_values=[0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95]

print("="*105)
print("COMPENSATION EXHAUSTION: Cmax × severity grid")
print(f"N={N}, K={K}, comp={comp}, n_rep={n_rep}")
print("="*105)

print(f"\n{'Cmax':>6s} {'Sev':>5s} | {'Best_ov':>8s} {'Worst_ov':>8s} {'Δ':>8s} {'η²':>7s} {'F':>8s} | {'Best':>10s} {'Worst':>10s}")
print("-"*90)

for Cmax in cmax_values:
    cmax_label=f"{Cmax:.2f}" if Cmax is not None else "inf"
    for sev in sev_values:
        results=np.zeros((6,n_rep))
        for rep in range(n_rep):
            cues=all_noisy_cues[rep]
            for pi, perm in enumerate(all_perms):
                W_c=W0.copy()
                for stage in perm:
                    W_c=degrade_compensate_capped(W_c, W_c.copy(), region_map[stage], sev, comp, Cmax, W_baseline)
                m, _=eval_overlap_fixed_noise(W_c, patterns, cues)
                results[pi,rep]=m

        cond_means=results.mean(axis=1)
        F_rm, p_rm, eta = rm_anova(results, n_rep)
        best_idx=cond_means.argmax(); worst_idx=cond_means.argmin()
        delta=cond_means[best_idx]-cond_means[worst_idx]
        sig="***" if p_rm<0.001 else "**" if p_rm<0.01 else "*" if p_rm<0.05 else "ns"

        print(f"{cmax_label:>6s} {sev:5.2f} | {cond_means[best_idx]:8.4f} {cond_means[worst_idx]:8.4f} {delta:8.4f} {eta:7.4f} {F_rm:8.2f} | {perm_names[best_idx]:>10s} {perm_names[worst_idx]:>10s} {sig}")
    print()
