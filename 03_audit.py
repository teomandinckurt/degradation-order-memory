"""
03_audit.py
===========
Methodological audit: Do symmetry-breaking and double-multiplication
within-region affect the existence of order dependence?

Four variants tested:
1. Original (current implementation)
2. Symmetrized (force W symmetric after compensation)
3. Single-multiplication (each connection degraded once, not twice within-region)
4. Single-mult + Symmetrized (both corrections)
"""
import numpy as np
from itertools import permutations, combinations
from scipy import stats

N=500; K=60; noise_level=0.10; sev=0.5; comp=1.0; n_rep=50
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

# --- Four degradation variants ---
def degrade_original(W, W_ref, region, severity, comp_str):
    Wd=W.copy()
    Wd[:,region]*=(1-severity); Wd[region,:]*=(1-severity)
    for i in range(len(Wd)):
        tb=np.abs(W_ref[i,:]).sum(); ta=np.abs(Wd[i,:]).sum()
        if ta>0 and tb>0:
            lost=1.0-(ta/tb); surviving=np.ones(len(Wd)); surviving[region]=0
            Wd[i,:]*=(1.0+surviving*lost*comp_str)
    np.fill_diagonal(Wd,0); return Wd

def degrade_symmetrized(W, W_ref, region, severity, comp_str):
    Wd=degrade_original(W, W_ref, region, severity, comp_str)
    Wd=(Wd+Wd.T)/2.0; np.fill_diagonal(Wd,0); return Wd

def degrade_single_mult(W, W_ref, region, severity, comp_str):
    N_w=len(W); Wd=W.copy()
    involved=np.zeros(N_w, dtype=bool); involved[region]=True
    for i in range(N_w):
        for j in range(N_w):
            if involved[i] or involved[j]:
                Wd[i,j]*=(1-severity)
    for i in range(N_w):
        tb=np.abs(W_ref[i,:]).sum(); ta=np.abs(Wd[i,:]).sum()
        if ta>0 and tb>0:
            lost=1.0-(ta/tb); surviving=np.ones(N_w); surviving[region]=0
            Wd[i,:]*=(1.0+surviving*lost*comp_str)
    np.fill_diagonal(Wd,0); return Wd

def degrade_single_mult_sym(W, W_ref, region, severity, comp_str):
    Wd=degrade_single_mult(W, W_ref, region, severity, comp_str)
    Wd=(Wd+Wd.T)/2.0; np.fill_diagonal(Wd,0); return Wd

# Pre-generate noisy cues
all_perms=list(permutations(['R1','R2','R3']))
perm_names=['→'.join(p) for p in all_perms]
all_noisy_cues=[]
for rep in range(n_rep):
    np.random.seed(1000+rep)
    cues=np.zeros_like(patterns)
    for mu in range(K):
        cue=patterns[mu].copy(); cue[np.random.rand(N)<noise_level]*=-1; cues[mu]=cue
    all_noisy_cues.append(cues)

variants = {
    'Original':         degrade_original,
    'Symmetrized':      degrade_symmetrized,
    'Single-mult':      degrade_single_mult,
    'Single-mult+Sym':  degrade_single_mult_sym,
}

print("="*85)
print("METHODOLOGICAL AUDIT")
print(f"N={N}, K={K}, sev={sev}, comp={comp}, n_rep={n_rep}")
print("="*85)

for var_name, degrade_fn in variants.items():
    results=np.zeros((6,n_rep))
    for rep in range(n_rep):
        cues=all_noisy_cues[rep]
        for pi, perm in enumerate(all_perms):
            W_c=W0.copy()
            for stage in perm:
                W_c=degrade_fn(W_c, W_c.copy(), region_map[stage], sev, comp)
            results[pi,rep]=eval_overlap_fixed_noise(W_c, patterns, cues)

    cond_means=results.mean(axis=1)
    F_rm, p_rm, eta = rm_anova(results, n_rep)
    best_idx=cond_means.argmax(); worst_idx=cond_means.argmin()
    delta=cond_means[best_idx]-cond_means[worst_idx]
    t_key,p_key=stats.ttest_rel(results[best_idx],results[worst_idx])
    diff=results[best_idx]-results[worst_idx]
    d_key=diff.mean()/diff.std(ddof=1)

    print(f"\n--- {var_name} ---")
    for pi in range(6):
        print(f"  {perm_names[pi]}: {cond_means[pi]:.5f}")
    print(f"  Best: {perm_names[best_idx]}, Worst: {perm_names[worst_idx]}")
    print(f"  Δ={delta:.5f}, F={F_rm:.2f}, p={p_rm:.2e}, η²={eta:.4f}")
    print(f"  Key paired: t={t_key:.2f}, p={p_key:.2e}, d={d_key:.3f}")
