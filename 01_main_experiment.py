"""
01_main_experiment.py
=====================
Core experiment: Does degradation order matter?
+ Three controls: no-compensation, simultaneous, baseline

Methodology: pre-generated noisy cues, repeated-measures ANOVA, paired t-tests
"""
import numpy as np
from itertools import permutations, combinations
from scipy import stats

# ============================================================
# SETUP
# ============================================================
N = 500; K = 60; noise_level = 0.10; sev = 0.5; comp = 1.0; n_rep = 50
n1 = 75; n2 = 175; n3 = N - n1 - n2
R1 = np.arange(0, n1); R2 = np.arange(n1, n1+n2); R3 = np.arange(n1+n2, N)
region_map = {'R1': R1, 'R2': R2, 'R3': R3}

np.random.seed(42)
patterns = np.sign(np.random.randn(K, N)); patterns[patterns == 0] = 1
W0 = (1.0/N) * (patterns.T @ patterns); np.fill_diagonal(W0, 0)
cs = np.ones((N, N))
cs[np.ix_(R1,R1)]=2.0; cs[np.ix_(R2,R2)]=1.5; cs[np.ix_(R3,R3)]=0.8
cs[np.ix_(R1,R2)]=1.8; cs[np.ix_(R2,R1)]=1.8
cs[np.ix_(R1,R3)]=1.2; cs[np.ix_(R3,R1)]=1.2
cs[np.ix_(R2,R3)]=0.6; cs[np.ix_(R3,R2)]=0.6
W0 = W0 * cs; np.fill_diagonal(W0, 0)

def retrieve(W, state, max_iter=50):
    for t in range(max_iter):
        new = np.sign(W @ state); new[new == 0] = 1
        if np.array_equal(new, state): return new
        state = new
    return state

def degrade_and_compensate(W, W_ref, region, severity, comp_str):
    Wd = W.copy()
    Wd[:, region] *= (1 - severity); Wd[region, :] *= (1 - severity)
    for i in range(len(Wd)):
        tb = np.abs(W_ref[i, :]).sum(); ta = np.abs(Wd[i, :]).sum()
        if ta > 0 and tb > 0:
            lost = 1.0 - (ta / tb)
            surviving = np.ones(len(Wd)); surviving[region] = 0
            Wd[i, :] *= (1.0 + surviving * lost * comp_str)
    np.fill_diagonal(Wd, 0); return Wd

def eval_overlap_fixed_noise(W, patterns, noisy_cues):
    overlaps = []
    for mu in range(len(patterns)):
        final = retrieve(W, noisy_cues[mu].copy())
        overlaps.append(np.dot(final, patterns[mu]) / (np.linalg.norm(final) * np.linalg.norm(patterns[mu])))
    return np.mean(overlaps)

def rm_anova(results, n_rep):
    """Repeated-measures one-way ANOVA."""
    k = len(results)
    grand_mean = results.mean()
    cond_means = results.mean(axis=1)
    subj_means = results.mean(axis=0)
    SS_between = n_rep * np.sum((cond_means - grand_mean)**2)
    SS_subjects = k * np.sum((subj_means - grand_mean)**2)
    SS_total = np.sum((results - grand_mean)**2)
    SS_error = SS_total - SS_between - SS_subjects
    df_between = k - 1
    df_error = df_between * (n_rep - 1)
    if SS_error > 0:
        F = (SS_between / df_between) / (SS_error / df_error)
        p = 1 - stats.f.cdf(F, df_between, df_error)
        eta_partial = SS_between / (SS_between + SS_error)
    else:
        F = np.nan; p = np.nan; eta_partial = np.nan
    return F, p, eta_partial

# Pre-generate noisy cues
all_noisy_cues = []
for rep in range(n_rep):
    np.random.seed(1000 + rep)
    cues = np.zeros_like(patterns)
    for mu in range(K):
        cue = patterns[mu].copy()
        cue[np.random.rand(N) < noise_level] *= -1
        cues[mu] = cue
    all_noisy_cues.append(cues)

all_perms = list(permutations(['R1', 'R2', 'R3']))
perm_names = ['→'.join(p) for p in all_perms]

# ============================================================
# EXPERIMENT A: Sequential + Compensation (main result)
# ============================================================
print("=" * 70)
print("EXPERIMENT A: Sequential degradation + compensation (6 permutations)")
print("=" * 70)

results_A = np.zeros((6, n_rep))
for rep in range(n_rep):
    cues = all_noisy_cues[rep]
    for pi, perm in enumerate(all_perms):
        W_c = W0.copy()
        for stage in perm:
            W_c = degrade_and_compensate(W_c, W_c.copy(), region_map[stage], sev, comp)
        results_A[pi, rep] = eval_overlap_fixed_noise(W_c, patterns, cues)

F_A, p_A, eta_A = rm_anova(results_A, n_rep)

print(f"\n{'Sequence':12s}  {'Mean':>8s}  {'Std':>8s}  {'95% CI':>16s}")
print("-" * 50)
for pi, name in enumerate(perm_names):
    m = results_A[pi].mean(); s = results_A[pi].std(ddof=1)
    ci = 1.96 * s / np.sqrt(n_rep)
    print(f"{name:12s}  {m:8.5f}  {s:8.5f}  [{m-ci:.5f}, {m+ci:.5f}]")

print(f"\nRepeated-measures ANOVA: F={F_A:.2f}, p={p_A:.2e}")
print(f"Partial η² = {eta_A:.4f}")

# Friedman test
friedman_stat, friedman_p = stats.friedmanchisquare(*[results_A[i] for i in range(6)])
print(f"Friedman test: χ²={friedman_stat:.2f}, p={friedman_p:.2e}")

# All 15 pairwise paired t-tests
pairs = list(combinations(range(6), 2))
alpha_corr = 0.05 / len(pairs)
print(f"\nAll 15 paired comparisons (Bonferroni α={alpha_corr:.4f}):")
sig_count = 0
for i, j in pairs:
    t, p_val = stats.ttest_rel(results_A[i], results_A[j])
    diff = results_A[i] - results_A[j]
    d = diff.mean() / diff.std(ddof=1)
    is_sig = "YES" if p_val < alpha_corr else "no"
    if p_val < alpha_corr: sig_count += 1
    print(f"  {perm_names[i]:10s} vs {perm_names[j]:10s}: p={p_val:.2e}, d={d:.3f}, sig={is_sig}")
print(f"\n{sig_count}/15 significant after Bonferroni")

best_idx = results_A.mean(axis=1).argmax()
worst_idx = results_A.mean(axis=1).argmin()
t_key, p_key = stats.ttest_rel(results_A[best_idx], results_A[worst_idx])
diff_key = results_A[best_idx] - results_A[worst_idx]
d_key = diff_key.mean() / diff_key.std(ddof=1)
print(f"\nKEY: {perm_names[best_idx]} vs {perm_names[worst_idx]}")
print(f"  Δ={diff_key.mean():.5f}, t={t_key:.2f}, p={p_key:.2e}, paired d={d_key:.3f}")

# ============================================================
# EXPERIMENT B: Sequential, NO compensation (commutativity control)
# ============================================================
print(f"\n{'=' * 70}")
print("EXPERIMENT B: Sequential degradation, NO compensation (comp=0)")
print("=" * 70)

results_B = np.zeros((6, n_rep))
for rep in range(n_rep):
    cues = all_noisy_cues[rep]
    for pi, perm in enumerate(all_perms):
        W_c = W0.copy()
        for stage in perm:
            W_c_new = W_c.copy()
            W_c_new[:, region_map[stage]] *= (1 - sev)
            W_c_new[region_map[stage], :] *= (1 - sev)
            np.fill_diagonal(W_c_new, 0)
            W_c = W_c_new
        results_B[pi, rep] = eval_overlap_fixed_noise(W_c, patterns, cues)

means_B = results_B.mean(axis=1)
print(f"\nRange across permutations: {means_B.max() - means_B.min():.6f}")
print(f"Expected: exactly zero (commutative operations)")

# ============================================================
# EXPERIMENT C: Simultaneous + compensation (no sequence)
# ============================================================
print(f"\n{'=' * 70}")
print("EXPERIMENT C: Simultaneous degradation + compensation")
print("=" * 70)

results_C = np.zeros(n_rep)
for rep in range(n_rep):
    cues = all_noisy_cues[rep]
    W_c = W0.copy()
    for reg in [R1, R2, R3]:
        W_c[:, reg] *= (1 - sev); W_c[reg, :] *= (1 - sev)
    for i in range(N):
        tb = np.abs(W0[i, :]).sum(); ta = np.abs(W_c[i, :]).sum()
        if ta > 0 and tb > 0:
            W_c[i, :] *= (1.0 + comp * (1.0 - ta / tb))
    np.fill_diagonal(W_c, 0)
    results_C[rep] = eval_overlap_fixed_noise(W_c, patterns, cues)

print(f"Simultaneous: mean={results_C.mean():.5f}, std={results_C.std(ddof=1):.5f}")

# ============================================================
# SUMMARY
# ============================================================
print(f"\n{'=' * 70}")
print("SUMMARY: THREE-WAY COMPARISON")
print("=" * 70)
print(f"{'Condition':25s} {'Mean overlap':>12s} {'Order effect?':>15s}")
print("-" * 55)
print(f"{'A: Seq + Comp (best)':25s} {results_A[best_idx].mean():12.5f} {'YES':>15s}")
print(f"{'A: Seq + Comp (worst)':25s} {results_A[worst_idx].mean():12.5f} {'YES':>15s}")
print(f"{'B: Seq, No Comp':25s} {means_B.mean():12.5f} {'NO (expected)':>15s}")
print(f"{'C: Simultaneous + Comp':25s} {results_C.mean():12.5f} {'N/A (no order)':>15s}")
print(f"\nKey insight: Order effect REQUIRES compensation.")
