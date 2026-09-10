"""
09_heterogeneity_decomposition.py (REVISED)
=============================================
2×2 factorial: region-size × connectivity heterogeneity
FIXED: All conditions N=500, K=60 (no confound)

Conditions:
  A: Balanced size (166,167,167) + Uniform connectivity
  B: Balanced size (166,167,167) + Heterogeneous connectivity
  C: Unequal size (75,175,250)  + Uniform connectivity
  D: Unequal size (75,175,250)  + Heterogeneous connectivity (= primary)
"""
import numpy as np
from itertools import permutations
from scipy import stats
import sys

if '--' in sys.argv:
    sys.argv = [sys.argv[0]]

# ============================================================
# PARAMETERS
# ============================================================
N = 500
K = 60
noise_level = 0.10
sev = 0.5
comp = 1.0
n_seeds = 12
n_cue_reps = 5

# ============================================================
# CORE FUNCTIONS
# ============================================================
def make_network(N, region_sizes, scaling_dict, seed):
    n1, n2, n3 = region_sizes
    assert n1 + n2 + n3 == N, f"Region sizes {n1}+{n2}+{n3}={n1+n2+n3} != N={N}"
    R1 = np.arange(0, n1)
    R2 = np.arange(n1, n1 + n2)
    R3 = np.arange(n1 + n2, N)
    np.random.seed(seed)
    patterns = np.sign(np.random.randn(K, N))
    patterns[patterns == 0] = 1
    W = (1.0 / N) * (patterns.T @ patterns)
    np.fill_diagonal(W, 0)
    cs = np.ones((N, N))
    for (ri, rj), scale in scaling_dict.items():
        ri_idx = {'R1': R1, 'R2': R2, 'R3': R3}[ri]
        rj_idx = {'R1': R1, 'R2': R2, 'R3': R3}[rj]
        cs[np.ix_(ri_idx, rj_idx)] = scale
        cs[np.ix_(rj_idx, ri_idx)] = scale
    W = W * cs
    np.fill_diagonal(W, 0)
    return patterns, W, {'R1': R1, 'R2': R2, 'R3': R3}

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
        overlaps.append(np.dot(final, patterns[mu]) /
                        (np.linalg.norm(final) * np.linalg.norm(patterns[mu])))
    return np.mean(overlaps)

def rm_anova(results, n_rep):
    k = len(results); grand_mean = results.mean()
    cond_means = results.mean(axis=1); subj_means = results.mean(axis=0)
    SS_between = n_rep * np.sum((cond_means - grand_mean)**2)
    SS_subjects = k * np.sum((subj_means - grand_mean)**2)
    SS_total = np.sum((results - grand_mean)**2)
    SS_error = SS_total - SS_between - SS_subjects
    if SS_error > 0:
        F = (SS_between/(k-1)) / (SS_error/((k-1)*(n_rep-1)))
        p = 1 - stats.f.cdf(F, k-1, (k-1)*(n_rep-1))
        eta = SS_between / (SS_between + SS_error)
    else: F = np.nan; p = np.nan; eta = np.nan
    return F, p, eta

# ============================================================
# 4 CONDITIONS — ALL N=500, K=60
# ============================================================
HETERO_SCALING = {
    ('R1','R1'): 2.0, ('R2','R2'): 1.5, ('R3','R3'): 0.8,
    ('R1','R2'): 1.8, ('R1','R3'): 1.2, ('R2','R3'): 0.6,
}
UNIFORM_SCALING = {
    ('R1','R1'): 1.0, ('R2','R2'): 1.0, ('R3','R3'): 1.0,
    ('R1','R2'): 1.0, ('R1','R3'): 1.0, ('R2','R3'): 1.0,
}

BALANCED_SIZE = (166, 167, 167)  # N = 500
UNEQUAL_SIZE = (75, 175, 250)   # N = 500

conditions = {
    'A (bal+uni)':  {'sizes': BALANCED_SIZE, 'scaling': UNIFORM_SCALING},
    'B (bal+het)':  {'sizes': BALANCED_SIZE, 'scaling': HETERO_SCALING},
    'C (uneq+uni)': {'sizes': UNEQUAL_SIZE, 'scaling': UNIFORM_SCALING},
    'D (uneq+het)': {'sizes': UNEQUAL_SIZE, 'scaling': HETERO_SCALING},
}

all_perms = list(permutations(['R1', 'R2', 'R3']))
perm_names = ['→'.join(p) for p in all_perms]

# ============================================================
# RUN
# ============================================================
print("=" * 90)
print("2×2 HETEROGENEITY DECOMPOSITION (REVISED — all N=500, K=60)")
print(f"Seeds={n_seeds}, cue_reps={n_cue_reps}, sev={sev}, comp={comp}")
print("=" * 90)

condition_deltas = {}

for cond_name, cond_cfg in conditions.items():
    sizes = cond_cfg['sizes']
    scaling = cond_cfg['scaling']
    print(f"\n{'─'*90}")
    print(f"Condition: {cond_name}  |  N={N}, K={K}, regions={sizes}")
    print(f"{'─'*90}")

    seed_means = np.zeros((6, n_seeds))
    for si in range(n_seeds):
        seed = si * 100 + 7
        patterns, W0, region_map = make_network(N, sizes, scaling, seed)
        cue_results = np.zeros((6, n_cue_reps))
        for ci in range(n_cue_reps):
            np.random.seed(5000 + si * 100 + ci)
            cues = np.zeros_like(patterns)
            for mu in range(K):
                cue = patterns[mu].copy()
                cue[np.random.rand(N) < noise_level] *= -1
                cues[mu] = cue
            for pi, perm in enumerate(all_perms):
                W_c = W0.copy()
                for stage in perm:
                    W_c = degrade_and_compensate(W_c, W_c.copy(),
                              region_map[stage], sev, comp)
                cue_results[pi, ci] = eval_overlap_fixed_noise(W_c, patterns, cues)
        seed_means[:, si] = cue_results.mean(axis=1)

    F_rm, p_rm, eta = rm_anova(seed_means, n_seeds)
    cond_means = seed_means.mean(axis=1)
    best_idx = cond_means.argmax(); worst_idx = cond_means.argmin()
    delta = cond_means[best_idx] - cond_means[worst_idx]
    per_seed_delta = seed_means.max(axis=0) - seed_means.min(axis=0)
    condition_deltas[cond_name] = per_seed_delta
    sig = "***" if p_rm < 0.001 else "**" if p_rm < 0.01 else "*" if p_rm < 0.05 else "ns"

    print(f"\n  Per-permutation means:")
    for pi in range(6):
        print(f"    {perm_names[pi]}: {cond_means[pi]:.5f}")
    print(f"\n  Best: {perm_names[best_idx]}, Worst: {perm_names[worst_idx]}")
    print(f"  Δ = {delta:.5f}")
    print(f"  RM-ANOVA: F={F_rm:.2f}, p={p_rm:.2e}, partial η²={eta:.4f} {sig}")
    print(f"  Per-seed Δ: mean={per_seed_delta.mean():.5f}, std={per_seed_delta.std(ddof=1):.5f}")

# ============================================================
# 2×2 INTERACTION ANALYSIS
# ============================================================
print(f"\n{'='*90}")
print("2×2 FACTORIAL INTERACTION ANALYSIS (all N=500, K=60)")
print("DV = per-seed Δ (max - min overlap across 6 orderings)")
print("="*90)

dA = condition_deltas['A (bal+uni)']
dB = condition_deltas['B (bal+het)']
dC = condition_deltas['C (uneq+uni)']
dD = condition_deltas['D (uneq+het)']

print(f"\n  Mean Δ per condition:")
print(f"    A (bal+uni):  {dA.mean():.5f} ± {dA.std(ddof=1):.5f}")
print(f"    B (bal+het):  {dB.mean():.5f} ± {dB.std(ddof=1):.5f}")
print(f"    C (uneq+uni): {dC.mean():.5f} ± {dC.std(ddof=1):.5f}")
print(f"    D (uneq+het): {dD.mean():.5f} ± {dD.std(ddof=1):.5f}")

# Contrasts
size_effect = ((dC + dD) / 2) - ((dA + dB) / 2)
conn_effect = ((dB + dD) / 2) - ((dA + dC) / 2)
interaction = (dD - dC) - (dB - dA)

print(f"\n  Main effect of SIZE heterogeneity:")
t_s, p_s = stats.ttest_1samp(size_effect, 0)
print(f"    mean = {size_effect.mean():.5f}, t={t_s:.3f}, p={p_s:.4f} {'*' if p_s<0.05 else 'ns'}")

print(f"\n  Main effect of CONNECTIVITY heterogeneity:")
t_c, p_c = stats.ttest_1samp(conn_effect, 0)
print(f"    mean = {conn_effect.mean():.5f}, t={t_c:.3f}, p={p_c:.4f} {'*' if p_c<0.05 else 'ns'}")

print(f"\n  SIZE × CONNECTIVITY interaction:")
t_i, p_i = stats.ttest_1samp(interaction, 0)
print(f"    mean = {interaction.mean():.5f}, t={t_i:.3f}, p={p_i:.4f} {'*' if p_i<0.05 else 'ns'}")

print(f"\n  Interpretation:")
print(f"    Significant interaction means the effect of one factor")
print(f"    depends on the level of the other factor.")
