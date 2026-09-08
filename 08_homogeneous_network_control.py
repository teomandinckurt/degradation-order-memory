#!/usr/bin/env python3
"""
08_homogeneous_network_control.py
=======================================

Mechanistic control asking whether order dependence requires regional
heterogeneity.


Control network
---------------
- N=498 so the three regions are exactly equal (166/166/166).
- K=60, preserving approximately the same K/N load as the main N=500,K=60 model.
- All intra- and inter-region connectivity scaling factors = 1.0.
- Same degradation severity, compensation strength and cue-noise level as main result.
- Six degradation permutations are evaluated with independent network seeds.

Interpretation
--------------
This is NOT intended to be a biological model. It asks whether the order effect
is substantially reduced when the engineered regional heterogeneity is removed.

Inference unit
--------------
The network/pattern seed is the independent unit of inference.
Cue replicates are averaged within each seed.
"""

import os

# ---------------------------------------------------------------------
# BLAS thread control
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
# HOMOGENEOUS NETWORK CONSTRUCTION
# =====================================================================

def build_homogeneous_network(N, K, seed):
    """
    Build a homogeneous control network.

    Regions:
        R1 = R2 = R3

    Connectivity:
        all Hebbian connections retain unit scaling.
    """

    if N % 3 != 0:
        raise ValueError(
            "Use N divisible by 3 for exactly equal region sizes; "
            "default is N=498."
        )

    n = N // 3

    R1 = np.arange(0, n)
    R2 = np.arange(n, 2 * n)
    R3 = np.arange(2 * n, 3 * n)

    region_map = {
        "R1": R1,
        "R2": R2,
        "R3": R3,
    }

    rng = np.random.RandomState(seed)

    # ---------------------------------------------------------------
    # Random binary patterns
    # ---------------------------------------------------------------

    patterns = np.sign(
        rng.randn(K, N)
    ).astype(np.float64)

    patterns[patterns == 0] = 1.0

    # ---------------------------------------------------------------
    # Standard Hebbian weight matrix
    # ---------------------------------------------------------------

    W0 = (
        patterns.T @ patterns
    ) / N

    np.fill_diagonal(
        W0,
        0.0
    )

    # IMPORTANT:
    # No regional connectivity scaling is applied in the homogeneous
    # control. Therefore all intra-/inter-region scaling factors = 1.
    return patterns, W0, region_map


# =====================================================================
# NOISY CUES
# =====================================================================

def make_cues(patterns, noise_level, cue_seed):
    """
    Generate noisy versions of all stored patterns.
    """

    rng = np.random.RandomState(
        cue_seed
    )

    cues = patterns.T.copy()

    flips = (
        rng.rand(*cues.shape)
        < noise_level
    )

    cues[flips] *= -1.0

    return cues


# =====================================================================
# RETRIEVAL
# =====================================================================

def retrieve_batch(
    W,
    states,
    max_iter=50
):
    """
    Synchronous Hopfield-type retrieval.
    """

    state = states.copy()

    for _ in range(max_iter):

        new_state = np.sign(
            W @ state
        )

        new_state[new_state == 0] = 1.0

        if np.array_equal(
            new_state,
            state
        ):
            return new_state

        state = new_state

    return state


# =====================================================================
# OVERLAP
# =====================================================================

def overlap_from_states(
    final_states,
    patterns
):
    """
    Compute mean retrieval overlap.

    final_states:
        N x (K * cue_reps)

    patterns:
        K x N
    """

    K = len(patterns)

    # N x (K*cue_reps)
    # ->
    # cue_reps x K x N
    final_states = (
        final_states.T
        .reshape(
            -1,
            K,
            final_states.shape[0]
        )
    )

    dots = np.sum(
        final_states
        * patterns[None, :, :],
        axis=2
    )

    denom = (
        np.linalg.norm(
            final_states,
            axis=2
        )
        *
        np.linalg.norm(
            patterns,
            axis=1
        )[None, :]
    )

    return np.mean(
        dots / denom,
        axis=1
    )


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
    Exact primary degradation/compensation formulation used
    in the current main experiment.

    Regional degradation:
        selected region rows AND columns are scaled by (1-severity)

    Compensation:
        surviving columns are rescaled according to row-wise
        lost absolute coupling.
    """

    Wd = W.copy()
    W_ref = W.copy()

    # ---------------------------------------------------------------
    # Regional degradation
    # ---------------------------------------------------------------

    Wd[:, region] *= (
        1.0 - severity
    )

    Wd[region, :] *= (
        1.0 - severity
    )

    # ---------------------------------------------------------------
    # Identify surviving region
    # ---------------------------------------------------------------

    N = len(Wd)

    region_mask = np.zeros(
        N,
        dtype=bool
    )

    region_mask[region] = True

    surviving = (
        ~region_mask
    ).astype(np.float64)

    # ---------------------------------------------------------------
    # Row-wise coupling loss
    # ---------------------------------------------------------------

    abs_ref = np.abs(
        W_ref
    ).sum(axis=1)

    abs_dmg = np.abs(
        Wd
    ).sum(axis=1)

    valid = (
        (abs_ref > 0)
        &
        (abs_dmg > 0)
    )

    lost = np.zeros(
        N,
        dtype=np.float64
    )

    lost[valid] = (
        1.0
        -
        abs_dmg[valid]
        /
        abs_ref[valid]
    )

    # ---------------------------------------------------------------
    # Compensation
    # ---------------------------------------------------------------

    Wd *= (
        1.0
        +
        comp_str
        * lost[:, None]
        * surviving[None, :]
    )

    np.fill_diagonal(
        Wd,
        0.0
    )

    return Wd


# =====================================================================
# ONE NETWORK REALIZATION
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
    Run all six degradation-order permutations for one
    independent homogeneous network realization.
    """

    patterns, W0, region_map = (
        build_homogeneous_network(
            N=N,
            K=K,
            seed=seed
        )
    )

    # ---------------------------------------------------------------
    # Same noisy cues across all six permutations
    # ---------------------------------------------------------------

    cue_blocks = []

    for r in range(cue_reps):

        cue_seed = (
            200000
            + seed * 100
            + r
        )

        cue = make_cues(
            patterns,
            noise_level,
            cue_seed
        )

        cue_blocks.append(
            cue
        )

    cue_stack = np.concatenate(
        cue_blocks,
        axis=1
    )

    # ---------------------------------------------------------------
    # Evaluate six permutations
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

        results[pi] = (
            overlap_from_states(
                final_states,
                patterns
            ).mean()
        )

    return results


# =====================================================================
# REPEATED-MEASURES ANOVA
# =====================================================================

def rm_anova(results):
    """
    Repeated-measures one-way ANOVA.

    Input:
        results shape = (6 permutations, N network seeds)
    """

    k, n = results.shape

    grand_mean = results.mean()

    condition_means = results.mean(
        axis=1
    )

    subject_means = results.mean(
        axis=0
    )

    ss_between = (
        n
        * np.sum(
            (
                condition_means
                - grand_mean
            ) ** 2
        )
    )

    ss_subjects = (
        k
        * np.sum(
            (
                subject_means
                - grand_mean
            ) ** 2
        )
    )

    ss_total = np.sum(
        (
            results
            - grand_mean
        ) ** 2
    )

    ss_error = (
        ss_total
        - ss_between
        - ss_subjects
    )

    if ss_error <= 0:
        return np.nan, np.nan, np.nan

    df_between = k - 1

    df_error = (
        (k - 1)
        * (n - 1)
    )

    F = (
        ss_between
        / df_between
    ) / (
        ss_error
        / df_error
    )

    p = stats.f.sf(
        F,
        df_between,
        df_error
    )

    partial_eta2 = (
        ss_between
        /
        (
            ss_between
            + ss_error
        )
    )

    return (
        F,
        p,
        partial_eta2
    )


# =====================================================================
# COLAB-SAFE ARGUMENT PARSER
# =====================================================================

def get_args():
    """
    Parse command-line options while tolerating notebook-injected
    arguments such as:

        -f /root/.local/share/jupyter/runtime/kernel-xxxx.json

    This makes the code work both:
        - pasted directly into Google Colab
        - run as a normal Python script
    """

    parser = argparse.ArgumentParser(
        description=(
            "Homogeneous-network mechanistic control."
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
        help="Number of noisy cue replicates per seed."
    )

    parser.add_argument(
        "--N",
        type=int,
        default=498,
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
        help="Maximum retrieval iterations."
    )

    parser.add_argument(
        "--outdir",
        type=str,
        default="results",
        help="Output directory."
    )

    # ---------------------------------------------------------------
    # IMPORTANT COLAB FIX:
    #
    # parse_known_args() ignores notebook-specific arguments that
    # are not part of our experiment.
    # ---------------------------------------------------------------

    args, unknown = parser.parse_known_args()

    if unknown:

        notebook_args = [
            x
            for x in unknown
            if (
                x == "-f"
                or x.endswith(".json")
            )
        ]

        if notebook_args:

            print(
                "\n[Colab] Notebook kernel arguments "
                "detected and ignored."
            )

    return args


# =====================================================================
# MAIN
# =====================================================================

def main():

    args = get_args()

    # ---------------------------------------------------------------
    # Output directory
    # ---------------------------------------------------------------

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
    # cols = six degradation permutations
    per_seed = np.zeros(
        (
            args.seeds,
            len(PERMS)
        ),
        dtype=np.float64
    )

    # ---------------------------------------------------------------
    # Header
    # ---------------------------------------------------------------

    print()
    print("=" * 100)
    print("HOMOGENEOUS-NETWORK CONTROL")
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
        "R1=R2=R3 in size; "
        "all connectivity scaling factors = 1.0"
    )

    print(
        "Inference unit = independent "
        "network/pattern realization"
    )

    print(
        "Cue replicates are averaged within each seed."
    )

    print("=" * 100)
    print()

    # ---------------------------------------------------------------
    # Run all network realizations
    # ---------------------------------------------------------------

    for idx, seed in enumerate(
        seed_ids
    ):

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

        print(
            f"Seed {seed:4d}: "
            +
            "  ".join(
                f"{name}={per_seed[idx, j]:.5f}"
                for j, name
                in enumerate(PERM_NAMES)
            )
        )

    # ---------------------------------------------------------------
    # Summary statistics
    # ---------------------------------------------------------------

    means = per_seed.mean(
        axis=0
    )

    stds = per_seed.std(
        axis=0,
        ddof=1
    )

    F, p, eta = rm_anova(
        per_seed.T
    )

    # Per-seed order-effect range
    deltas = (
        per_seed.max(axis=1)
        - per_seed.min(axis=1)
    )

    mean_delta = deltas.mean()

    sd_delta = deltas.std(
        ddof=1
    )

    # Best/worst permutation by mean
    best_idx = int(
        np.argmax(means)
    )

    worst_idx = int(
        np.argmin(means)
    )

    # Paired best-vs-worst across seeds
    diff = (
        per_seed[:, best_idx]
        -
        per_seed[:, worst_idx]
    )

    t, p_pair = stats.ttest_rel(
        per_seed[:, best_idx],
        per_seed[:, worst_idx]
    )

    if diff.std(ddof=1) > 0:

        d = (
            diff.mean()
            /
            diff.std(ddof=1)
        )

    else:

        d = np.nan

    # ---------------------------------------------------------------
    # Print summary
    # ---------------------------------------------------------------

    print()
    print("=" * 100)
    print("SUMMARY")
    print("=" * 100)

    for j, name in enumerate(
        PERM_NAMES
    ):

        print(
            f"{name:12s}: "
            f"{means[j]:.6f} ± "
            f"{stds[j]:.6f} "
            f"across network seeds"
        )

    print()

    print(
        f"Per-seed order-effect Δ: "
        f"mean={mean_delta:.6f}, "
        f"SD={sd_delta:.6f}"
    )

    print(
        f"RM-ANOVA: "
        f"F={F:.3f}, "
        f"p={p:.3e}, "
        f"partial eta²={eta:.4f}"
    )

    print(
        f"Best mean: "
        f"{PERM_NAMES[best_idx]}"
    )

    print(
        f"Worst mean: "
        f"{PERM_NAMES[worst_idx]}"
    )

    print(
        f"Paired best-vs-worst across seeds: "
        f"t={t:.3f}, "
        f"p={p_pair:.3e}, "
        f"d={d:.3f}"
    )

    print("=" * 100)

    # =================================================================
    # SAVE PER-SEED CSV
    # =================================================================

    base = os.path.join(
        args.outdir,
        "08_homogeneous_control"
    )

    per_seed_path = (
        base
        + "_per_seed.csv"
    )

    with open(
        per_seed_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "seed,"
            + ",".join(PERM_NAMES)
            + ",delta\n"
        )

        for seed, row, delta in zip(
            seed_ids,
            per_seed,
            deltas
        ):

            f.write(
                str(seed)
                + ","
                + ",".join(
                    f"{x:.10f}"
                    for x in row
                )
                + ","
                + f"{delta:.10f}"
                + "\n"
            )

    # =================================================================
    # SAVE SUMMARY CSV
    # =================================================================

    summary_path = (
        base
        + "_summary.csv"
    )

    with open(
        summary_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "permutation,mean,std,n_seeds\n"
        )

        for j, name in enumerate(
            PERM_NAMES
        ):

            f.write(
                f"{name},"
                f"{means[j]:.10f},"
                f"{stds[j]:.10f},"
                f"{args.seeds}\n"
            )

        f.write(
            f"mean_delta,"
            f"{mean_delta:.10f},"
            f","
            f"{args.seeds}\n"
        )

        f.write(
            f"sd_delta,"
            f"{sd_delta:.10f},"
            f","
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
            f"{args.seeds}\n"
        )

        f.write(
            f"worst_order,"
            f"{PERM_NAMES[worst_idx]},"
            f","
            f"{args.seeds}\n"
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

    txt_path = (
        base
        + ".txt"
    )

    with open(
        txt_path,
        "w",
        encoding="utf-8"
    ) as f:

        f.write(
            "HOMOGENEOUS-NETWORK CONTROL\n"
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
            "Equal region sizes and all "
            "connectivity scaling factors = 1.0.\n"
        )

        f.write(
            "Inference unit = network/pattern "
            "realization; cue replicates averaged within seed.\n\n"
        )

        for j, name in enumerate(
            PERM_NAMES
        ):

            f.write(
                f"{name}: "
                f"mean={means[j]:.10f}, "
                f"SD={stds[j]:.10f}\n"
            )

        f.write(
            f"Mean per-seed delta="
            f"{mean_delta:.10f}, "
            f"SD={sd_delta:.10f}\n"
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
            f"Paired best-vs-worst: "
            f"t={t:.10f}, "
            f"p={p_pair:.10e}, "
            f"d={d:.10f}\n"
        )

    # =================================================================
    # FINAL
    # =================================================================

    print()
    print("Saved:")
    print(
        f"  {per_seed_path}"
    )
    print(
        f"  {summary_path}"
    )
    print(
        f"  {txt_path}"
    )
    print()
    print("DONE.")


# =====================================================================
# ENTRY POINT
# =====================================================================

if __name__ == "__main__":
    main()