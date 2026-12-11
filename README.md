# Degradation-order memory network

Code, raw outputs and pre-registration for the preprint

**When does the order of regional damage matter? Compensation classes that do and do not leave an order trace in an attractor memory network**
Teoman Dinçkurt (arXiv link will be added here)

The version used for the arXiv v1 preprint is tagged `arxiv-v1` on the `preregistration` branch.

## What the study does

A three-region Hopfield network (N = 500, K = 60, regions of 75/175/250 units) receives presynaptic (column) damage one region at a time, with a compensation step after each stage. All six damage orders reach the same final damage. The question is which compensation rules leave a trace of the order in recall.

- **Theory (P1–P4):** damage alone, row-proportional compensation under sign dynamics, full restoration on a fixed set, and compensation confined to the damaged inputs at a constant strength leave no order trace. Under the last rule, an order effect reduces exactly to an assignment of compensation strength to regions.
- **Simulations:** 12 networks × 10 repetitions, sign and heat-bath dynamics, with pre-registered predictions and a permutation null. Net order traces are small for the reference rule (≈ 0.01 in overlap for a declining strength) and larger (0.08–0.19) when compensation rescales inputs that later stages will damage; the consistent best order of the latter is a region-size artifact.

The model is a theoretical abstraction. It does not show that damage order matters in Alzheimer's disease.

## Pre-registration

| What | Commit | Pushed (UTC) |
|---|---|---|
| Model freeze and main-table predictions | `6993c78` | 2026-11-28 18:29:04 |
| Parameter-sweep predictions | `6d1a70e` | 2026-11-29 13:39:35 |

The prediction files are in `preregistration/`. Raw outputs were first committed after these pushes (`8d165a6`, `3f31c69`).

## Repository history

- Pre-registration commits: `6993c78` and `6d1a70e`. First raw results: `8d165a6` and `3f31c69`.
- The manuscript version submitted to arXiv is at the tag `arxiv-v1`.
- The commits in between are working records of the analyses and the manuscript; some of their messages are in Turkish.

## Layout

| Path | Contents |
|---|---|
| `paper/` | Manuscript source and PDF (`manuscript_v31` is the arXiv v1 text), `refs.bib` |
| `analysis/` | Current code and raw outputs (homogeneous coupling, main results) |
| `analysis/heterogeneous/` | Heterogeneous-coupling analyses (Section 5); see its README |
| `figures/` | All figures (PDF, EPS, PNG, TIFF) and automated figure checks |
| `preregistration/` | Pre-registered predictions |
| `01_…py` – `09_…py` | Earlier exploratory version of the study (September 2026). Superseded; kept for the record. Their results are **not** those of the preprint. |

## Reproducing the results

Python ≥ 3.10 with NumPy, SciPy and Matplotlib (`pip install -r requirements.txt`). All scripts are CPU-only and seeded.

```bash
cd analysis
python exp5_v1.py 12 10 0.42          # main table (Table 2, Fig. 2), p_del = 0.42
python exp5_v1.py 12 10 0.29          # main table, p_del = 0.29
python exp5_null_v2.py . 10 0.42 0.0  # permutation null (args: path, reps, p_del, TF)
python exp6_v1.py run 4               # pre-registered sweeps -> exp6_raw.jsonl
python exp6_v1.py analyze             # D1, K1/K2, N1–N6
python analytic_checks_v1.py .        # matrix-level checks of P1–P4
python cycle_count_v1.py 12 10        # sign-dynamics convergence (Section 2.4)
python cycle_sens_v1.py 12 10         # readout sensitivity for cycles
python long_horizon_v1.py sign        # longer horizons; modes: sign, hb, period, e, hbdrift
python hb_stationarity_v1.py          # heat-bath relaxation up to 2000 updates
python readout_time_v1.py 0.1         # readout-time scan (Fig. S6); repeat with 0.2
python figures_v11.py . ../figures    # Figs. 1–5, S1–S5
python figS6_readout_v1.py . ../figures
```

Each script writes a `*_raw.txt` (or `.jsonl` / `.npz`) file next to it; the committed copies are the outputs reported in the paper.

## Use of generative AI

See the corresponding statement in the manuscript.

## License

MIT, see `LICENSE`.
