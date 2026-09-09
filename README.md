Degradation-Order Memory Network
Simulation code for the computational study:
Does the Order of Neurodegeneration Determine Memory Failure?  
Testing Load-Sequence Effects in a Hopfield Memory Network
Overview
This repository contains the Python scripts used to study whether the temporal order of regional network degradation changes associative-memory retrieval when the same nominal regional degradation schedule is applied in different orders.
The model is a simplified heterogeneous Hopfield-type associative-memory network with three abstract regional compartments (R1, R2, R3). Regional connectivity is degraded sequentially, with or without compensatory reweighting between stages. The model is intended as a controlled theoretical abstraction rather than an anatomical reconstruction of neurodegeneration.
The core mechanistic question is whether intermediate compensation introduces history dependence: without compensation, regional degradation operations are order-independent in the model; with compensation between degradation stages, the state of the network entering a later degradation stage depends on the earlier stages.
Key findings
Under the primary model formulation:
Degradation order significantly affected associative-memory retrieval (repeated-measures ANOVA, partial η² = 0.69).
The order effect disappeared without intermediate compensation.
The effect persisted across 12 independent network/pattern realizations.
The effect persisted across the tested network sizes and degradation severities.
A homogeneous-network control showed no systematic permutation effect.
A 2×2 heterogeneity decomposition identified connectivity heterogeneity as the primary structural contributor to order dependence in the tested model, while region-size heterogeneity amplified the effect through a significant interaction.
Repository contents
Primary analyses
`01_main_experiment.py` — Main six-permutation experiment and controls for no compensation and simultaneous degradation.
`02_compensation_sweep.py` — Order effect across compensation strengths.
`03_audit.py` — Methodological audit comparing alternative degradation formulations and symmetry handling.
`04_n_sweep.py` — Robustness across network sizes (N = 300, 500, 1000) and two degradation formulations.
`05_severity_sweep.py` — Order effect across degradation severity values.
`06_compensation_exhaustion.py` — Limited compensation-capacity analysis across compensation ceilings and degradation severities.
Additional robustness / mechanistic controls
`07_independent_network_replicates.py` — Replication across 12 independent network/pattern realizations, with five noisy-cue replicates averaged within each network realization.
`08_homogeneous_network_control.py` — Homogeneous-network control with equal region sizes and unit connectivity scaling, testing whether the order effect depends on the imposed regional heterogeneity.
`09_heterogeneity_decomposition.py` — 2×2 factorial decomposition of region-size and connectivity heterogeneity, separating their main effects and interaction on degradation-order dependence.
Model and main parameters
Unless otherwise specified within an individual script, the main configuration is:
Network size: `N = 500`
Stored patterns: `K = 60`
Cue noise: `0.10`
Degradation severity per stage: `0.50`
Compensation strength: `1.0`
Main-experiment cue replicates: `50`
Maximum retrieval iterations: `50`
The heterogeneous three-region architecture uses region sizes of 75, 175, and 250 neurons. Intra- and inter-regional connectivity scaling factors are specified directly in the scripts.
The six degradation orders are all permutations of R1, R2, and R3.
Requirements
The scripts require:
Python 3.10 or newer
NumPy
SciPy
No GPU-specific libraries are required. The analyses are CPU-based.
Install locally with:
```bash
pip install -r requirements.txt
```
Running the analyses
From the repository root:
```bash
python 01_main_experiment.py
python 02_compensation_sweep.py
python 03_audit.py
python 04_n_sweep.py
python 05_severity_sweep.py
python 06_compensation_exhaustion.py
python 07_independent_network_replicates.py
python 08_homogeneous_network_control.py
python 09_heterogeneity_decomposition.py
```
The scripts write their reported results to standard output. Scripts 07–09 also save result summaries in the `results/` directory where configured by the individual scripts.
Google Colab
Google Colab is a hosted Jupyter environment. The repository scripts are ordinary Python programs, so they can be run without modifying the scientific code.
For example:
```python
!python 07_independent_network_replicates.py
!python 08_homogeneous_network_control.py
!python 09_heterogeneity_decomposition.py
```
The current Colab runtime used for verification had Python 3.13. The Colab runtime normally provides NumPy and SciPy, but installed package versions can change as runtime images are updated. For exact reproduction of a published result, record the Python, NumPy, and SciPy versions used for the final run.
Reproducibility notes
Random seeds are explicitly set in the scripts. The main experiment uses one fixed network/pattern realization (`seed = 42`) and multiple noisy-cue realizations. Script 07 extends this by using independent network/pattern seeds as the inference units.
For the permutation comparisons, the same noisy cues are reused across the six degradation orders within a given replicate/seed so that cue noise is held constant across conditions.
Scripts 07–09 provide additional robustness and mechanistic analyses beyond the primary experiment:
Script 07 tests whether the order effect persists across independent network/pattern realizations.
Script 08 tests whether the systematic order effect is reduced when imposed regional heterogeneity is removed.
Script 09 separates region-size heterogeneity from connectivity heterogeneity and tests their interaction.
All analysis scripts are deterministic given their specified random seeds and parameter settings.
Interpretation
The repository is designed to support the following distinction:
Synaptic/weight degradation, regional damage, compensation, and associative-memory impairment are established components of prior computational literature.
The specific experimental question here is whether temporal ordering of regional degradation changes retrieval under matched nominal cumulative damage.
The no-compensation control provides an order-independent null condition.
The independent-network analysis tests whether the observed order effect is restricted to one network realization.
The homogeneous-network control tests whether the effect is reduced when the imposed regional heterogeneity is removed.
The heterogeneity decomposition separates region-size and connectivity heterogeneity, showing that connectivity heterogeneity is the primary structural contributor to order dependence in the tested model, while region-size heterogeneity amplifies the effect through a significant interaction.
The model should not be interpreted as a quantitative reconstruction of Alzheimer's disease anatomy or clinical progression.
Citation
A final citation entry should be added here once the manuscript, author list, DOI, and repository DOI/version are finalized.
License
This repository is licensed under the MIT License. See `LICENSE` for details.
