#!/bin/bash
# Regenerate every analysis figure of the tutorial into figures/
# Usage (from the repository root):  bash scripts/make_all_figures.sh
# The WHAM output (wham/PMF, wham/half1/PMF, wham/half2/PMF) must exist (TUTORIAL.md, Section 5.5).
set -e
cd "$(dirname "$0")"
python3 plot_convergence.py
python3 plot_string_evolution.py --every 2500
python3 plot_nodes_and_rex.py
python3 plot_pmf.py
python3 plot_pmf.py --normalized
python3 plot_cvs_along_path.py
python3 plot_sampling.py          # reads results/*_final.dat.gz, takes ~20 s
