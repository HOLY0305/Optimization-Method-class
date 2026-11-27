# Fixed-Capacity Lloyd Course Reproduction

[English](README.md) | [简体中文](README.zh-CN.md)

This repository contains the Section 4 reproduction code and saved synthetic results for the course paper **“Optimization Modeling and Local Stability of the Fixed-Capacity Lloyd Algorithm.”** The complete single-column paper PDF and all seven in-paper figures are in [`paper/`](paper/). Figures are supplied as editable SVG and 300 dpi PNG files; Figures 1 and 7 also have vector PDF versions.

## Environment

- Python 3.13.9 (used for the archived finite-sample simulation)
- Install dependencies:

```powershell
python -m pip install -r requirements.txt
```

## Use the saved finite-sample results

Run from the repository root:

```powershell
python checks/verify_saved_results.py
python scripts/plot_paper_figures.py
python experiments/lloyd_finite_sample/threshold_sensitivity.py
```

The first command checks all 480 dataset records, the strict-preterminal versus terminal-hit boundary, and the stored 12-group summary; it does not rerun the simulation or recalculate confidence intervals. The second plots Figures 4 and 5 from the saved summary CSV. The third re-analyzes the existing 480 trajectories at three thresholds and writes `results/threshold_sensitivity.csv`; it does not rerun the finite-sample simulation.

## Population local-spectrum verification

Run:

```powershell
python experiments/population_spectrum_check.py
```

The script performs 36 controlled population updates across 6 transverse variances, 2 perturbation amplitudes, and 3 modes. It writes `results/population_spectrum_check.csv` and PDF/SVG versions of Figure 7. This command reruns those 36 numerical calculations; the archived outputs are already included, so it is not needed to read the paper or inspect the saved results.

## Optional: rerun the finite-sample simulation

To regenerate the 480 datasets from the fixed seed, run:

```powershell
python experiments/lloyd_finite_sample/escape_time_study.py
```

This overwrites the finite-sample CSV and metadata under `results/lloyd_finite_sample/`. Afterward, rerun the saved-result check, plotting, and threshold re-analysis commands.

## Repository layout

```text
checks/        Validate saved finite-sample records and summary results
docs/         Experiment protocol and data dictionary
experiments/   Finite-sample simulation, population-spectrum check, and threshold re-analysis
figures/       Experimental plots and population-spectrum figure
paper/         Final single-column paper PDF and seven figure sources in SVG/PNG
results/       Saved finite-sample and population-spectrum CSV files
scripts/       Plot paper figures from saved summary results
```

The experiment design, stopping rule, threshold definition, data fields, and uncertainty intervals are documented in [`docs/PAPER_EXPERIMENT_PROTOCOL.md`](docs/PAPER_EXPERIMENT_PROTOCOL.md) and [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md).

All experimental data are synthetic Gaussian samples and derived algorithm trajectories; no personal data are included. The `0.4` threshold was informed by an earlier exploratory simulation, fixed before the follow-up simulation, and not preregistered. It is descriptive and is distinct from the `1/3` population local-spectrum boundary. Finite-sample results are not a proof of the population local-stability result.

Python code is under the MIT License in [`LICENSE`](LICENSE). The paper PDF, synthetic data, figures, and documentation are under CC BY 4.0 in [`DATA_LICENSE.md`](DATA_LICENSE.md).
