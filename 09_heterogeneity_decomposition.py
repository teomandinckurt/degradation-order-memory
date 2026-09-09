"""
09_heterogeneity_decomposition.py 
==================================
2×2 factorial control: Does the order effect arise from
region-size heterogeneity, connectivity heterogeneity, or their interaction?

Conditions:
  A: Equal size   + Uniform connectivity    (double homogeneous)
  B: Equal size   + Heterogeneous connectivity
  C: Unequal size + Uniform connectivity
  D: Unequal size + Heterogeneous connectivity (= primary model)

Each condition: 12 independent network seeds × 5 cue replicates × 6 permutations
Inference unit: network/pattern realization
"""
import numpy as np
from itertools import permutations
from scipy import stats
import sys

# Allow Colab-safe argument parsing
if '--' in sys.argv:
    sys.argv = [sys.argv[0]]

# ============================================================
# PARAMETERS
# ============================================================
noise_level = 0.10
sev = 0.5
comp = 1.0
n_seeds = 12
n_cue_reps = 5
KN_ratio = 0.12

# ============================================================
# CORE FUNCTIONS
# ============================================================
def make_network(N, region_sizes, scaling_dict, seed):
    """
    Create network with specified region sizes and connectivity scaling.
    region_sizes: tuple of 3 ints (n1, n2, n3) summing to N
    scaling_dict: dict with keys like ('R1','R1'), ('R1','R2'), etc.
    """
    n1, n2, n3 = region_sizes
    assert n1 + n2 + n3 == N
    K = int(KN_ratio * N)

    R1 = np.arange(0, n1)
    R2 = np.arange(n1, n1 + n2)
    R3 = np.arange(n1 + n2, N)

    np.random.seed(seed)
    patterns = np.sign(np.random.randn(K, N))
    patterns[patterns == 0] = 1

    W = (1.0 / N) * (patterns.T @ patterns)
    np.fill_diagonal(W, 0)

    # Apply connectivity scaling
    cs = np.ones((N, N))
    for (ri, rj), scale in scaling_dict.items():
        ri_idx = {'R1': R1, 'R2': R2, 'R3': R3}[ri]
        rj_idx = {'R1': R1, 'R2': R2, 'R3': R3}[rj]
        cs[np.ix_(ri_idx, rj_idx)] = scale
        cs[np.ix_(rj_idx, ri_idx)] = scale  # symmetric

    W = W * cs
    np.fill_diagonal(W, 0)

    region_map = {'R1': R1, 'R2': R2, 'R3': R3}
    return patterns, W, region_map

def retrieve(W, state, max_iter=50):
    for t in range(max_iter):
        new = np.sign(W @ state)
        new[new == 0] = 1
        if np.array_equal(new, state):
            return new
        state = new
    return state

def degrade_and_compensate(W, W_ref, region, severity, comp_str):
    Wd = W.copy()
    Wd[:, region] *= (1 - severity)
    Wd[region, :] *= (1 - severity)
    for i in range(len(Wd)):
        tb = np.abs(W_ref[i, :]).sum()
        ta = np.abs(Wd[i, :]).sum()
        if ta > 0 and tb > 0:
            lost = 1.0 - (ta / tb)
            surviving = np.ones(len(Wd))
            surviving[region] = 0
            Wd[i, :] *= (1.0 + surviving * lost * comp_str)
    np.fill_diagonal(Wd, 0)
    return Wd

def eval_overlap_fixed_noise(W, patterns, noisy_cues):
    overlaps = []
    for mu in range(len(patterns)):
        final = retrieve(W, noisy_cues[mu].copy())
        overlaps.append(np.dot(final, patterns[mu]) /
                        (np.linalg.norm(final) * np.linalg.norm(patterns[mu])))
    return np.mean(overlaps)

def rm_anova(results, n_rep):
    k = len(results)
    grand_mean = results.mean()
    cond_means = results.mean(axis=1)
    subj_means = results.mean(axis=0)
    SS_between = n_rep * np.sum((cond_means - grand_mean)**2)
    SS_subjects = k * np.sum((subj_means - grand_mean)**2)
    SS_total = np.sum((results - grand_mean)**2)
    SS_error = SS_total - SS_between - SS_subjects
    if SS_error > 0:
        F = (SS_between / (k-1)) / (SS_error / ((k-1)*(n_rep-1)))
        p = 1 - stats.f.cdf(F, k-1, (k-1)*(n_rep-1))
        eta = SS_between / (SS_between + SS_error)
    else:
        F = np.nan; p = np.nan; eta = np.nan
    return F, p, eta

# ============================================================
# DEFINE 4 CONDITIONS
# ============================================================

# Scaling dictionaries
HETERO_SCALING = {
    ('R1','R1'): 2.0, ('R2','R2'): 1.5, ('R3','R3'): 0.8,
    ('R1','R2'): 1.8, ('R1','R3'): 1.2, ('R2','R3'): 0.6,
}
UNIFORM_SCALING = {
    ('R1','R1'): 1.0, ('R2','R2'): 1.0, ('R3','R3'): 1.0,
    ('R1','R2'): 1.0, ('R1','R3'): 1.0, ('R2','R3'): 1.0,
}

# Region sizes
EQUAL_SIZE = (166, 166, 166)     # N = 498
UNEQUAL_SIZE = (75, 175, 250)   # N = 500

conditions = {
    'A (eq+uni)':   {'N': 498, 'sizes': EQUAL_SIZE,   'scaling': UNIFORM_SCALING},
    'B (eq+het)':   {'N': 498, 'sizes': EQUAL_SIZE,   'scaling': HETERO_SCALING},
    'C (uneq+uni)': {'N': 500, 'sizes': UNEQUAL_SIZE, 'scaling': UNIFORM_SCALING},
    'D (uneq+het)': {'N': 500, 'sizes': UNEQUAL_SIZE, 'scaling': HETERO_SCALING},
}

all_perms = list(permutations(['R1', 'R2', 'R3']))
perm_names = ['→'.join(p) for p in all_perms]

# ============================================================
# RUN EXPERIMENT
# ============================================================
print("=" * 90)
print("2×2 HETEROGENEITY DECOMPOSITION")
print("Factors: Region size (equal/unequal) × Connectivity (uniform/heterogeneous)")
print(f"Seeds={n_seeds}, cue_reps={n_cue_reps}, sev={sev}, comp={comp}")
print("=" * 90)

condition_deltas = {}  # store per-seed Δ for interaction analysis

for cond_name, cond_cfg in conditions.items():
    N = cond_cfg['N']
    K = int(KN_ratio * N)
    sizes = cond_cfg['sizes']
    scaling = cond_cfg['scaling']

    print(f"\n{'─'*90}")
    print(f"Condition: {cond_name}")
    print(f"  N={N}, K={K}, regions={sizes}")
    print(f"{'─'*90}")

    # Per-seed results: shape (6_perms, n_seeds)
    seed_means = np.zeros((6, n_seeds))

    for si in range(n_seeds):
        seed = si * 100 + 7
        patterns, W0, region_map = make_network(N, sizes, scaling, seed)

        # Pre-generate shared noisy cues for this seed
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

        # Average across cue replicates within each seed
        seed_means[:, si] = cue_results.mean(axis=1)

    # RM-ANOVA across 6 permutations (inference unit = seed)
    F_rm, p_rm, eta = rm_anova(seed_means, n_seeds)
    cond_means = seed_means.mean(axis=1)
    best_idx = cond_means.argmax()
    worst_idx = cond_means.argmin()
    delta = cond_means[best_idx] - cond_means[worst_idx]

    # Per-seed Δ (for interaction analysis)
    per_seed_delta = seed_means.max(axis=0) - seed_means.min(axis=0)
    condition_deltas[cond_name] = per_seed_delta

    sig = "***" if p_rm < 0.001 else "**" if p_rm < 0.01 else "*" if p_rm < 0.05 else "ns"

    print(f"\n  Per-permutation means:")
    for pi in range(6):
        print(f"    {perm_names[pi]}: {cond_means[pi]:.5f}")
    print(f"\n  Best: {perm_names[best_idx]}, Worst: {perm_names[worst_idx]}")
    print(f"  Δ = {delta:.5f}")
    print(f"  RM-ANOVA: F={F_rm:.2f}, p={p_rm:.2e}, partial η²={eta:.4f} {sig}")
    print(f"  Per-seed Δ: mean={per_seed_delta.mean():.5f}, "
          f"std={per_seed_delta.std(ddof=1):.5f}, "
          f"range=[{per_seed_delta.min():.5f}, {per_seed_delta.max():.5f}]")

# ============================================================
# 2×2 INTERACTION ANALYSIS
# ============================================================
print(f"\n{'='*90}")
print("2×2 FACTORIAL INTERACTION ANALYSIS")
print("DV = per-seed Δ (max - min overlap across 6 orderings)")
print("="*90)

delta_A = condition_deltas['A (eq+uni)']
delta_B = condition_deltas['B (eq+het)']
delta_C = condition_deltas['C (uneq+uni)']
delta_D = condition_deltas['D (uneq+het)']

print(f"\n  Mean Δ per condition:")
print(f"    A (eq+uni):   {delta_A.mean():.5f} ± {delta_A.std(ddof=1):.5f}")
print(f"    B (eq+het):   {delta_B.mean():.5f} ± {delta_B.std(ddof=1):.5f}")
print(f"    C (uneq+uni): {delta_C.mean():.5f} ± {delta_C.std(ddof=1):.5f}")
print(f"    D (uneq+het): {delta_D.mean():.5f} ± {delta_D.std(ddof=1):.5f}")

# Main effects and interaction via 2×2 contrasts
# Size effect: (C+D)/2 - (A+B)/2
size_effect = ((delta_C + delta_D) / 2) - ((delta_A + delta_B) / 2)
# Connectivity effect: (B+D)/2 - (A+C)/2
conn_effect = ((delta_B + delta_D) / 2) - ((delta_A + delta_C) / 2)
# Interaction: (D-C) - (B-A) = D - C - B + A
interaction = (delta_D - delta_C) - (delta_B - delta_A)

print(f"\n  Main effect of SIZE heterogeneity:")
print(f"    mean = {size_effect.mean():.5f}, ", end="")
t_size, p_size = stats.ttest_1samp(size_effect, 0)
print(f"t={t_size:.3f}, p={p_size:.4f} {'*' if p_size < 0.05 else 'ns'}")

print(f"\n  Main effect of CONNECTIVITY heterogeneity:")
print(f"    mean = {conn_effect.mean():.5f}, ", end="")
t_conn, p_conn = stats.ttest_1samp(conn_effect, 0)
print(f"t={t_conn:.3f}, p={p_conn:.4f} {'*' if p_conn < 0.05 else 'ns'}")

print(f"\n  SIZE × CONNECTIVITY interaction:")
print(f"    mean = {interaction.mean():.5f}, ", end="")
t_int, p_int = stats.ttest_1samp(interaction, 0)
print(f"t={t_int:.3f}, p={p_int:.4f} {'*' if p_int < 0.05 else 'ns'}")

# ============================================================
# SUMMARY TABLE
# ============================================================
print(f"\n{'='*90}")
print("SUMMARY")
print("="*90)
print(f"{'Condition':>15s} | {'Mean Δ':>8s} | {'η²':>7s} | {'p':>12s} | {'Sig':>5s} | {'Interpretation'}")
print("-"*90)

summary_data = [
    ('A (eq+uni)',   delta_A.mean(), 'A'),
    ('B (eq+het)',   delta_B.mean(), 'B'),
    ('C (uneq+uni)', delta_C.mean(), 'C'),
    ('D (uneq+het)', delta_D.mean(), 'D'),
]

# Re-run quick ANOVA for summary (using stored deltas as proxy)
for cond_name, cond_cfg in conditions.items():
    N_c = cond_cfg['N']; K_c = int(KN_ratio * N_c)
    d = condition_deltas[cond_name]
    # We already printed detailed results above; just summarize
    pass

print(f"\nFactorial results:")
print(f"  Size effect:         p = {p_size:.4f}")
print(f"  Connectivity effect: p = {p_conn:.4f}")
print(f"  Interaction:         p = {p_int:.4f}")
print(f"\nInterpretation guide:")
print(f"  If only connectivity significant → connectivity heterogeneity drives the effect")
print(f"  If only size significant → size heterogeneity drives the effect")
print(f"  If interaction significant → both factors jointly required")
print(f"  If both main effects significant → both independently contribute")
