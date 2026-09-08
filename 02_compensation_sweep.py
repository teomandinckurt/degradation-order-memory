"""
02_compensation_sweep.py
========================
Mechanism proof: order effect grows monotonically with compensation strength.
comp=0 → no effect, comp=1.5 → maximum effect.
"""
import numpy as np
from itertools import permutations, combinations
from scipy import stats

N=500; K=60; noise_level=0.10; sev=0.5; n_rep=50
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

def retrieve(W, state, max_iter=50):
    for t in range(max_iter):
        new=np.sign(W@state); new[new==0]=1
        if np.array_equal(new,state): return new
        state=new
    return state

def degrade_and_compensate(W, W_ref, region, severity, comp_str):
    Wd=W.copy()
    Wd[:,region]*=(1-severity); Wd[region,:]*=(1-severity)
    for i in range(len(Wd)):
        tb=np.abs(W_ref[i,:]).sum(); ta=np.abs(Wd[i,:]).sum()
        if ta>0 and tb>0:
            lost=1.0-(ta/tb)
            surviving=np.ones(len(Wd)); surviving[region]=0
            Wd[i,:]*=(1.0+surviving*lost*comp_str)
    np.fill_diagonal(Wd,0); return Wd

def eval_overlap_fixed_noise(W, patterns, noisy_cues):
    overlaps=[]
    for mu in range(len(patterns)):
        final=retrieve(W, noisy_cues[mu].copy())
        overlaps.append(np.dot(final,patterns[mu])/(np.linalg.norm(final)*np.linalg.norm(patterns[mu])))
    return np.mean(overlaps)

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

comp_values=[0.0, 0.25, 0.50, 0.75, 1.00, 1.50]

print("="*80)
print("COMPENSATION STRENGTH SWEEP")
print(f"N={N}, K={K}, sev={sev}, noise={noise_level}, n_rep={n_rep}")
print("="*80)

for comp_val in comp_values:
    results=np.zeros((6,n_rep))
    for rep in range(n_rep):
        cues=all_noisy_cues[rep]
        for pi, perm in enumerate(all_perms):
            W_c=W0.copy()
            for stage in perm:
                W_c=degrade_and_compensate(W_c, W_c.copy(), region_map[stage], sev, comp_val)
            results[pi,rep]=eval_overlap_fixed_noise(W_c, patterns, cues)

    cond_means=results.mean(axis=1)
    F_rm, p_rm, eta = rm_anova(results, n_rep)
    best_idx=cond_means.argmax(); worst_idx=cond_means.argmin()
    delta=cond_means[best_idx]-cond_means[worst_idx]

    pairs=list(combinations(range(6),2))
    alpha_corr=0.05/len(pairs)
    sig_count=sum(1 for i,j in pairs if stats.ttest_rel(results[i],results[j])[1]<alpha_corr)

    print(f"\n--- comp = {comp_val:.2f} ---")
    for pi, name in enumerate(perm_names):
        print(f"  {name}: {cond_means[pi]:.5f}")
    print(f"  Best: {perm_names[best_idx]}, Worst: {perm_names[worst_idx]}")
    print(f"  Δ = {delta:.5f}")
    if not np.isnan(F_rm):
        sig="***" if p_rm<0.001 else "**" if p_rm<0.01 else "*" if p_rm<0.05 else "ns"
        print(f"  RM-ANOVA: F={F_rm:.2f}, p={p_rm:.2e}, partial η²={eta:.4f} {sig}")
    else:
        print(f"  RM-ANOVA: N/A (zero variance)")
    print(f"  Bonferroni significant pairs: {sig_count}/15")

# Summary
print(f"\n{'='*80}")
print("SUMMARY")
print(f"{'Comp':>6s} | {'Δ':>10s} | {'η²':>8s} | {'Sig pairs':>10s}")
print("-"*45)
for comp_val in comp_values:
    results=np.zeros((6,n_rep))
    for rep in range(n_rep):
        cues=all_noisy_cues[rep]
        for pi, perm in enumerate(all_perms):
            W_c=W0.copy()
            for stage in perm:
                W_c=degrade_and_compensate(W_c,W_c.copy(),region_map[stage],sev,comp_val)
            results[pi,rep]=eval_overlap_fixed_noise(W_c,patterns,cues)
    cond_means=results.mean(axis=1)
    F_rm,p_rm,eta=rm_anova(results,n_rep)
    delta=cond_means.max()-cond_means.min()
    sig_count=sum(1 for i,j in combinations(range(6),2) if stats.ttest_rel(results[i],results[j])[1]<0.05/15)
    print(f"{comp_val:6.2f} | {delta:10.6f} | {eta if not np.isnan(eta) else 0:8.4f} | {sig_count:>7d}/15")
