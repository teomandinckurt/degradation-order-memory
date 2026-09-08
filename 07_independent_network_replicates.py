#!/usr/bin/env python3
"""
07_independent_network_replicates.py
===========================================
Robustness analysis across independent network/pattern realizations.



Design
------
- Main architecture: N=500, K=60, noise=0.10, severity=0.50, compensation=1.0
- 12 independent network/pattern seeds by default.
- 5 independent noisy-cue replicates per network by default.
- Same noisy cues are used across all six degradation-order permutations within a seed.
- The independent unit for inference is the network/pattern seed.
- Cue replicates are averaged within each seed before across-seed statistics.

Outputs
-------
results/07_independent_network_replicates_per_seed.csv
results/07_independent_network_replicates_summary.csv
results/07_independent_network_replicates.txt

Important
---------
The current main experiment used one fixed network realization and multiple
noisy cues. This script explicitly improves that robustness design by using
multiple independent network/pattern realizations.
"""

import os

# ---------------------------------------------------------------------
# BLAS thread control
# Set before importing NumPy/SciPy.
# ---------------------------------------------------------------------
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse
from itertools import permutations
import numpy as np
from scipy import stats


# =====================================================================
# GLOBALS
# =====================================================================

PERMS = list(permutations(["R1", "R2", "R3"]))
PERM_NAMES = ["→".join(p) for p in PERMS]


# =====================================================================
# NETWORK CONSTRUCTION
# =====================================================================

def build_network(N, K, seed):
    """
    Build one independent heterogeneous network/pattern realization.
    """

    n1 = int(0.15 * N)
    n2 = int(0.35 * N)
    n3 = N - n1 - n2

    R1 = np.arange(0, n1)
    R2 = np.arange(n1, n1 + n2)
    R3 = np.arange(n1 + n2, N)

    region_map = {
        "R1": R1,
        "R2": R2,
        "R3": R3,
    }

    rng = np.random.RandomState(seed)

    # Random binary patterns
    patterns = np.sign(rng.randn(K, N)).astype(np.float64)
    patterns[patterns == 0] = 1.0

    # Hebbian weight matrix
    W0 = (patterns.T @ patterns) / N
    np.fill_diagonal(W0, 0.0)

    # Heterogeneous regional connectivity scaling
    cs = np.ones((N, N), dtype=np.float64)

    cs[np.ix_(R1, R1)] = 2.0
    cs[np.ix_(R2, R2)] = 1.5
    cs[np.ix_(R3, R3)] = 0.8

    cs[np.ix_(R1, R2)] = cs[np.ix_(R2, R1)] = 1.8
    cs[np.ix_(R1, R3)] = cs[np.ix_(R3, R1)] = 1.2
    cs[np.ix_(R2, R3)] = cs[np.ix_(R3, R2)] = 0.6

    W0 *= cs
    np.fill_diagonal(W0, 0.0)

    return patterns, W0, region_map


# =====================================================================
# NOISY CUES
# =====================================================================

def make_cues(patterns, noise_level, cue_seed):
    """
    Generate noisy cues from all stored patterns.
    """

    rng = np.random.RandomState(cue_seed)

    # N x K
    cues = patterns.T.copy()

    flips = rng.rand(*cues.shape) < noise_level
    cues[flips] *= -1.0

    return cues


# =====================================================================
# RETRIEVAL
# =====================================================================

def retrieve_batch(W, states, max_iter=50):
    """
    Synchronous Hopfield-type retrieval for a batch of cue states.
    """

    state = states.copy()

    for _ in range(max_iter):

        new_state = np.sign(W @ state)
        new_state[new_state == 0] = 1.0

        if np.array_equal(new_state, state):
            return new_state

        state = new_state

    return state


# =====================================================================
# OVERLAP
# =====================================================================

def overlap_from_states(final_states, patterns):
    """
    Compute mean pattern overlap for each cue replicate.

    final_states:
        N x (K * cue_reps)
    patterns:
        K x N
    """

    K = len(patterns)

    # Convert:
    # N x (K*cue_reps)
    # -> cue_reps x K x N
    final_states = final_states.T.reshape(
        -1,
        K,
        final_states.shape[0]
    )

    dots = np.sum(
        final_states * patterns[None, :, :],
        axis=2
    )

    denom = (
        np.linalg.norm(final_states, axis=2)
        * np.linalg.norm(patterns, axis=1)[None, :]
    )

    overlaps = dots / denom

    # Average over stored patterns.
    return np.mean(overlaps, axis=1)


# =====================================================================
# DEGRADATION + COMPENSATION
# =====================================================================

def degrade_and_compensate(
    W,
    region,
    severity,
    comp_str
):
    """
    Exact primary degradation/compensation formulation
    used in the existing main experiment.

    Degradation:
        selected region rows AND columns are scaled by (1-severity)

    Compensation:
        surviving columns are scaled according to row-wise lost coupling.
    """

    Wd = W.copy()
    W_ref = W.copy()

    # ---------------------------------------------------------------
    # Regional degradation
    # ---------------------------------------------------------------
    Wd[:, region] *= (1.0 - severity)
    Wd[region, :] *= (1.0 - severity)

    # ---------------------------------------------------------------
    # Region mask
    # ---------------------------------------------------------------
    N = len(Wd)

    region_mask = np.zeros(N, dtype=bool)
    region_mask[region] = True

    surviving = (~region_mask).astype(np.float64)

    # ---------------------------------------------------------------
    # Measure loss of total absolute coupling per row
    # ---------------------------------------------------------------
    abs_ref = np.abs(W_ref).sum(axis=1)
    abs_dmg = np.abs(Wd).sum(axis=1)

    valid = (
        (abs_ref > 0)
        & (abs_dmg > 0)
    )

    lost = np.zeros(N, dtype=np.float64)

    lost[valid] = (
        1.0
        - abs_dmg[valid] / abs_ref[valid]
    )

    # ---------------------------------------------------------------
    # Compensation applied to surviving columns
    # ---------------------------------------------------------------
    Wd *= (
        1.0
        + comp_str
        * lost[:, None]
        * surviving[None, :]
    )

    np.fill_diagonal(Wd, 0.0)

    return Wd


# =====================================================================
# ONE NETWORK SEED
# =====================================================================

def run_seed(
    seed,
    cue_reps,
    N,
    K,
    noise_level,
    severity,
    comp_str,
    max_iter
):
    """
    Run all six degradation-order permutations for one independent
    network/pattern realization.
    """

    patterns, W0, region_map = build_network(
        N=N,
        K=K,
        seed=seed
    )

    # ---------------------------------------------------------------
    # Generate the SAME noisy cues for all six permutations
    # within this network realization.
    # ---------------------------------------------------------------

    cue_blocks = []

    for r in range(cue_reps):

        cue_seed = 100000 + seed * 100 + r

        cue = make_cues(
            patterns,
            noise_level,
            cue_seed
        )

        cue_blocks.append(cue)

    cue_stack = np.concatenate(
        cue_blocks,
        axis=1
    )

    # ---------------------------------------------------------------
    # Run six degradation orders
    # ---------------------------------------------------------------

    results = np.zeros(
        len(PERMS),
        dtype=np.float64
    )

    for pi, perm in enumerate(PERMS):

        W = W0.copy()

        for stage in perm:

            W = degrade_and_compensate(
                W=W,
                region=region_map[stage],
                severity=severity,
                comp_str=comp_str
            )

        final_states = retrieve_batch(
            W=W,
            states=cue_stack,
            max_iter=max_iter
        )

        overlap = overlap_from_states(
            final_states,
            patterns
        )

        # Average across cue replicates
        results[pi] = overlap.mean()

    return results


# =====================================================================
# REPEATED-MEASURES ANOVA
# =====================================================================

def rm_anova(results):
    """
    Repeated-measures one-way ANOVA.

    Parameters
    ----------
    results : ndarray
        Shape = (6 permutations, N network seeds)
    """

    k, n = results.shape

    grand_mean = results.mean()

    condition_means = results.mean(axis=1)
    subject_means = results.mean(axis=0)

    ss_between = (
        n
        * np.sum(
            (condition_means - grand_mean) ** 2
        )
    )

    ss_subjects = (
        k
        * np.sum(
            (subject_means - grand_mean) ** 2
        )
    )

    ss_total = np.sum(
        (results - grand_mean) ** 2
    )

    ss_error = (
        ss_total
        - ss_between
        - ss_subjects
    )

    if ss_error <= 0:
        return np.nan, np.nan, np.nan

    df_between = k - 1
    df_error = (k - 1) * (n - 1)

    F = (
        ss_between / df_between
    ) / (
        ss_error / df_error
    )

    p = stats.f.sf(
        F,
        df_between,
        df_error
    )

    partial_eta2 = (
        ss_between
        / (ss_between + ss_error)
    )

    return F, p, partial_eta2


# =====================================================================
# ARGUMENT PARSER
# =====================================================================

def get_args():
    """
    Colab-safe argument parsing.

    parse_known_args() intentionally ignores notebook-injected arguments
    such as:

        -f /root/.local/share/jupyter/runtime/kernel-xxxx.json

    Therefore this script works both:
        1. pasted directly into a Colab cell
        2. executed from a normal terminal
    """

    parser = argparse.ArgumentParser(
        description=(
            "Independent network/pattern robustness analysis."
        )
    )

    parser.add_argument(
        "--seeds",
        type=int,
        default=12,
        help="Number of independent network seeds."
    )

    parser.add_argument(
        "--seed-start",
        type=int,
        default=100,
        help="First network seed."
    )

    parser.add_argument(
        "--cue-reps",
        type=int,
        default=5,
        help="Number of noisy cue replicates per network seed."
    )

    parser.add_argument(
        "--N",
        type=int,
        default=500,
        help="Network size."
    )

    parser.add_argument(
        "--K",
        type=int,
        default=60,
        help="Number of stored patterns."
    )

    parser.add_argument(
        "--noise",
        type=float,
        default=0.10,
        help="Cue noise level."
    )

    parser.add_argument(
        "--severity",
        type=float,
        default=0.50,
        help="Regional degradation severity per stage."
    )

    parser.add_argument(
        "--comp",
        type=float,
        default=1.0,
        help="Compensation strength."
    )

    parser.add_argument(
        "--max-iter",
        type=int,
        default=50,
        help="Maximum synchronous retrieval iterations."
    )

    parser.add_argument(
        "--outdir",
        type=str,
        default="results",
        help="Output directory."
    )

    # ---------------------------------------------------------------
    # THIS IS THE IMPORTANT COLAB FIX.
    # ---------------------------------------------------------------
    args, unknown = parser.parse_known_args()

    # Notebook-injected parameters are intentionally ignored.
    if unknown:
        notebook_args = [
            x for x in unknown
            if x == "-f" or x.endswith(".json")
        ]

        # Do not print every unrelated notebook argument.
        if notebook_args:
            print(
                "\n[Colab] Notebook kernel arguments detected and ignored."
            )

    return args


# =====================================================================
# MAIN
# =====================================================================

def main():

    args = get_args()

    os.makedirs(
        args.outdir,
        exist_ok=True
    )

    seed_ids = list(
        range(
            args.seed_start,
            args.seed_start + args.seeds
        )
    )

    # rows = network seeds
    # cols = six permutations
    per_seed = np.zeros(
        (args.seeds, len(PERMS)),
        dtype=np.float64
    )

    # ---------------------------------------------------------------
    # Header
    # ---------------------------------------------------------------

    print()
    print("=" * 100)
    print("INDEPENDENT NETWORK/PATTERN ROBUSTNESS")
    print("=" * 100)
    print(
        f"N={args.N}, "
        f"K={args.K}, "
        f"noise={args.noise}, "
        f"severity={args.severity}, "
        f"comp={args.comp}"
    )

    print(
        f"network seeds={args.seeds}, "
        f"cue replicates/seed={args.cue_reps}"
    )

    print(
        "Inference unit = independent network/pattern realization"
    )

    print(
        "Cue replicates are averaged within each network seed."
    )

    print("=" * 100)
    print()

    # ---------------------------------------------------------------
    # Run each independent network realization
    # ---------------------------------------------------------------

    for idx, seed in enumerate(seed_ids):

        per_seed[idx] = run_seed(
            seed=seed,
            cue_reps=args.cue_reps,
            N=args.N,
            K=args.K,
            noise_level=args.noise,
            severity=args.severity,
            comp_str=args.comp,
            max_iter=args.max_iter
        )

        line = (
            f"Seed {seed:4d}: "
            + "  ".join(
                f"{name}={per_seed[idx, j]:.5f}"
                for j, name in enumerate(PERM_NAMES)
            )
        )

        print(line)

    # ---------------------------------------------------------------
    # Summary statistics
    # ---------------------------------------------------------------

    means = per_seed.mean(axis=0)

    stds = per_seed.std(
        axis=0,
        ddof=1
    )

    F, p, eta = rm_anova(
        per_seed.T
    )

    # Best / worst based on mean across independent networks
    best_idx = int(
        np.argmax(means)
    )

    worst_idx = int(
        np.argmin(means)
    )

    # Paired best-vs-worst comparison
    diff = (
        per_seed[:, best_idx]
        - per_seed[:, worst_idx]
    )

    t, p_pair = stats.ttest_rel(
        per_seed[:, best_idx],
        per_seed[:, worst_idx]
    )

    if diff.std(ddof=1) > 0:

        d = (
            diff.mean()
            / diff.std(ddof=1)
        )

    else:

        d = np.nan

    # ---------------------------------------------------------------
    # Which order wins most frequently?
    # ---------------------------------------------------------------

    best_counts = np.bincount(
        per_seed.argmax(axis=1),
        minlength=len(PERMS)
    )

    worst_counts = np.bincount(
        per_seed.argmin(axis=1),
        minlength=len(PERMS)
    )

    # ---------------------------------------------------------------
    # Print summary
    # ---------------------------------------------------------------

    print()
    print("=" * 100)
    print("SUMMARY")
    print("=" * 100)

    for j, name in enumerate(PERM_NAMES):

        print(
            f"{name:12s}: "
            f"{means[j]:.6f} ± {stds[j]:.6f} "
            f"across network seeds"
        )

    print()

    print(
        f"RM-ANOVA: "
        f"F={F:.3f}, "
        f"p={p:.3e}, "
        f"partial eta²={eta:.4f}"
    )

    print(
        f"Best mean:  {PERM_NAMES[best_idx]}"
    )

    print(
        f"Worst mean: {PERM_NAMES[worst_idx]}"
    )

    print(
        f"Best-vs-worst paired across seeds: "
        f"t={t:.3f}, "
        f"p={p_pair:.3e}, "
        f"d={d:.3f}"
    )

    print()

    print(
        "Best-order counts:"
    )

    print(
        "  "
        + ", ".join(
            f"{PERM_NAMES[i]}={best_counts[i]}"
            for i in range(len(PERMS))
        )
    )

    print(
        "Worst-order counts:"
    )

    print(
        "  "
        + ", ".join(
            f"{PERM_NAMES[i]}={worst_counts[i]}"
            for i in range(len(PERMS))
        )
    )

    print("=" * 100)

    # =================================================================
    # SAVE PER-SEED CSV
    # =================================================================

    per_seed_path = os.path.join(
        args.outdir,
        "07_independent_network_replicates_per_seed.csv"
    )

    with open(
        per_seed_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "seed,"
            + ",".join(PERM_NAMES)
            + "\n"
        )

        for seed, row in zip(
            seed_ids,
            per_seed
        ):

            f.write(
                str(seed)
                + ","
                + ",".join(
                    f"{x:.10f}"
                    for x in row
                )
                + "\n"
            )

    # =================================================================
    # SAVE SUMMARY CSV
    # =================================================================

    summary_path = os.path.join(
        args.outdir,
        "07_independent_network_replicates_summary.csv"
    )

    with open(
        summary_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "permutation,mean,std,n_seeds\n"
        )

        for j, name in enumerate(PERM_NAMES):

            f.write(
                f"{name},"
                f"{means[j]:.10f},"
                f"{stds[j]:.10f},"
                f"{args.seeds}\n"
            )

        f.write(
            f"RM_ANOVA_F,"
            f"{F:.10f},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"RM_ANOVA_p,"
            f"{p:.10e},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"partial_eta2,"
            f"{eta:.10f},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"best_order,"
            f"{PERM_NAMES[best_idx]},"
            f","
            f"{best_counts[best_idx]}\n"
        )

        f.write(
            f"worst_order,"
            f"{PERM_NAMES[worst_idx]},"
            f","
            f"{worst_counts[worst_idx]}\n"
        )

        f.write(
            f"paired_t_best_vs_worst,"
            f"{t:.10f},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"paired_p_best_vs_worst,"
            f"{p_pair:.10e},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"paired_d_best_vs_worst,"
            f"{d:.10f},"
            f","
            f"{args.seeds}\n"
        )

    # =================================================================
    # SAVE TEXT SUMMARY
    # =================================================================

    txt_path = os.path.join(
        args.outdir,
        "07_independent_network_replicates.txt"
    )

    with open(
        txt_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "INDEPENDENT NETWORK/PATTERN ROBUSTNESS\n"
        )

        f.write(
            f"N={args.N}, "
            f"K={args.K}, "
            f"noise={args.noise}, "
            f"severity={args.severity}, "
            f"comp={args.comp}\n"
        )

        f.write(
            f"network seeds={args.seeds}, "
            f"cue replicates/seed={args.cue_reps}\n"
        )

        f.write(
            "Inference unit = network/pattern realization; "
            "cue replicates averaged within seed.\n\n"
        )

        for j, name in enumerate(PERM_NAMES):

            f.write(
                f"{name}: "
                f"mean={means[j]:.10f}, "
                f"SD={stds[j]:.10f}\n"
            )

        f.write(
            f"RM-ANOVA F={F:.10f}, "
            f"p={p:.10e}, "
            f"partial eta2={eta:.10f}\n"
        )

        f.write(
            f"Best={PERM_NAMES[best_idx]}, "
            f"Worst={PERM_NAMES[worst_idx]}\n"
        )

        f.write(
            f"Paired best-vs-worst across seeds: "
            f"t={t:.10f}, "
            f"p={p_pair:.10e}, "
            f"d={d:.10f}\n"
        )

    # =================================================================
    # FINAL OUTPUT
    # =================================================================

    print()
    print("Saved:")
    print(f"  {per_seed_path}")
    print(f"  {summary_path}")
    print(f"  {txt_path}")
    print()
    print("DONE.")


# =====================================================================
# ENTRY POINT
# =====================================================================

if __name__ == "__main__":
    main()