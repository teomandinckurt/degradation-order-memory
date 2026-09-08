"""
04_n_sweep.py
=============
Scale independence test: N = 300, 500, 1000 at constant K/N = 0.12
Both Original and Single-mult formulations tested.
"""
import numpy as np
from itertools import permutations
from scipy import stats

noise_level=0.10; sev=0.5; comp=1.0; n_rep=50

def make_network_scaled(N, K, seed=42):
    n1=int(0.15*N); n2=int(0.35*N); n3=N-n1-n2
    R1=np.arange(0,n1); R2=np.arange(n1,n1+n2); R3=np.arange(n1+n2,N)
    np.random.seed(seed)
    patterns=np.sign(np.random.randn(K,N)); patterns[patterns==0]=1
    W=(1.0/N)*(patterns.T@patterns); np.fill_diagonal(W,0)
    cs=np.ones((N,N))
    cs[np.ix_(R1,R1)]=2.0; cs[np.ix_(R2,R2)]=1.5; cs[np.ix_(R3,R3)]=0.8
    cs[np.ix_(R1,R2)]=1.8; cs[np.ix_(R2,R1)]=1.8
    cs[np.ix_(R1,R3)]=1.2; cs[np.ix_(R3,R1)]=1.2
    cs[np.ix_(R2,R3)]=0.6; cs[np.ix_(R3,R2)]=0.6
    W=W*cs; np.fill_diagonal(W,0)
    return patterns, W, R1, R2, R3

def retrieve(W, state, max_iter=50):
    for t in range(max_iter):
        new=np.sign(W@state); new[new==0]=1
        if np.array_equal(new,state): return new
        state=new
    return state

def degrade_original(W, W_ref, region, severity, comp_str):
    Wd=W.copy()
    Wd[:,region]*=(1-severity); Wd[region,:]*=(1-severity)
    for i in range(len(Wd)):
        tb=np.abs(W_ref[i,:]).sum(); ta=np.abs(Wd[i,:]).sum()
        if ta>0 and tb>0:
            lost=1.0-(ta/tb); surviving=np.ones(len(Wd)); surviving[region]=0
            Wd[i,:]*=(1.0+surviving*lost*comp_str)
    np.fill_diagonal(Wd,0); return Wd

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

def run_experiment(N, K, degrade_fn, label):
    patterns, W0, R1, R2, R3 = make_network_scaled(N, K, seed=42)
    region_map_local={'R1':R1,'R2':R2,'R3':R3}
    all_perms=list(permutations(['R1','R2','R3']))
    perm_names=['→'.join(p) for p in all_perms]
    cues_list=[]
    for rep in range(n_rep):
        np.random.seed(1000+rep)
        cues=np.zeros_like(patterns)
        for mu in range(K):
            cue=patterns[mu].copy(); cue[np.random.rand(N)<noise_level]*=-1; cues[mu]=cue
        cues_list.append(cues)
    results=np.zeros((6,n_rep))
    for rep in range(n_rep):
        for pi, perm in enumerate(all_perms):
            W_c=W0.copy()
            for stage in perm:
                W_c=degrade_fn(W_c, W_c.copy(), region_map_local[stage], sev, comp)
            results[pi,rep]=eval_overlap_fixed_noise(W_c, patterns, cues_list[rep])
    cond_means=results.mean(axis=1)
    F_rm, p_rm, eta = rm_anova(results, n_rep)
    best_idx=cond_means.argmax(); worst_idx=cond_means.argmin()
    delta=cond_means[best_idx]-cond_means[worst_idx]
    t_key,p_key=stats.ttest_rel(results[best_idx],results[worst_idx])
    diff=results[best_idx]-results[worst_idx]
    d_key=diff.mean()/diff.std(ddof=1) if diff.std()>0 else 0
    return {'label':label,'N':N,'K':K,'delta':delta,'eta':eta,
            'F':F_rm,'p':p_rm,'d':d_key,
            'best':perm_names[best_idx],'worst':perm_names[worst_idx]}

configs = [(300,36), (500,60), (1000,120)]
formulations = [('Original', degrade_original), ('Single-mult', degrade_single_mult)]

print("="*90)
print("N-SWEEP: Scale independence test (K/N=0.12 constant)")
print(f"sev={sev}, comp={comp}, noise={noise_level}, n_rep={n_rep}")
print("="*90)

for form_name, form_fn in formulations:
    print(f"\n{'─'*90}")
    print(f"Formulation: {form_name}")
    print(f"{'─'*90}")
    print(f"{'N':>6s} {'K':>4s} | {'Δ':>8s} {'η²':>8s} {'F':>8s} {'p':>12s} {'d':>8s} | {'Best':>10s} {'Worst':>10s}")
    print("-"*85)
    for N_val, K_val in configs:
        r=run_experiment(N_val, K_val, form_fn, form_name)
        sig="***" if r['p']<0.001 else "**" if r['p']<0.01 else "*" if r['p']<0.05 else "ns"
        print(f"{r['N']:6d} {r['K']:4d} | {r['delta']:8.5f} {r['eta']:8.4f} {r['F']:8.2f} {r['p']:12.2e}{sig:>3s} {r['d']:8.3f} | {r['best']:>10s} {r['worst']:>10s}")
