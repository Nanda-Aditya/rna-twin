#!/usr/bin/env python3
"""Benchmark synthetic releases: metrics, age/sex-adjusted DE, figures.

Scores existing releases in datasets/<cohort>/<model>/ (syn_<cohort>.csv plus the five fold releases
in artifacts/). Generation is not part of this repo. Every model of a cohort is scored with the one
datasets/<cohort>/bench_metrics.yaml, on the same folds (real_data/split_manifest.csv).

  python scripts/run_pipe.py                          # all cohorts, all models
  python scripts/run_pipe.py sepsis --model dbTwin    # one release
  python scripts/run_pipe.py --steps figs             # reuse saved metrics, rebuild figures
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

root = Path(__file__).resolve().parents[1]
scripts = root / "scripts"
cohorts = ("pediatric_risk", "sepsis", "tcga_luad")
models = ("dbTwin", "GaussianCopula", "deid10", "deid40")
LFC_CLIP = 8  # |log2FC| cap for the clipped DE slope (de_adjusted step)

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("cohort", nargs="?", choices=cohorts, help="default: all cohorts")
parser.add_argument("--model", nargs="+", default=models, help="default: all models")
parser.add_argument("--steps", nargs="+", choices=["metrics", "de_adjusted", "figs"],
                    default=["metrics", "de_adjusted", "figs"])
args = parser.parse_args()

env = os.environ | {"PYTHONDONTWRITEBYTECODE": "1"}
for cohort in [args.cohort] if args.cohort else cohorts:
    input_dir = root / "datasets" / cohort / "real_data"
    bench_config = root / "datasets" / cohort / "bench_metrics.yaml"
    config = yaml.safe_load(bench_config.read_text(encoding="utf-8"))
    for model in args.model:
        artifacts_dir = root / "datasets" / cohort / model / "artifacts"
        # A new model dir gets dbTwin's ML hyperparameters (shared by every model).
        cv_results = artifacts_dir / "cv_results.csv"
        if not cv_results.exists():
            shutil.copy(root / "datasets" / cohort / "dbTwin" / "artifacts" / "cv_results.csv",
                        cv_results)
        commands = {
            "metrics": (
                "compute_metrics.py", input_dir, artifacts_dir,
                "--ml-target", config["ml_target"],
                "--anchor-cols", config["anchor_cols"],
                "--qi-cols", *config["qi_cols"],
                "--n-genes-aux", config["n_genes_aux"],
                "--n-genes-secret", config["n_genes_secret"],
                "--n-genes-de", config["n_genes_de"],
                *(arg for contrast in config["de_contrasts"] for arg in (
                    "--contrast", contrast["column"], *contrast["categories"]))),
            # Age- and sex-adjusted DE, plus the log2FC slope with |log2FC| clipped to LFC_CLIP
            # (vanilla and adjusted): a few genes with extreme log2FC (near-zero counts in one
            # group) otherwise dominate the least-squares slope.
            "de_adjusted": ("de_adjusted.py", cohort, "--model", model, "--lfc-clip", LFC_CLIP),
            "figs": ("create_figs.py", artifacts_dir,
                     "--bench-config", bench_config, "--input-dir", input_dir)}
        for step in args.steps:
            script, *arguments = commands[step]
            try:
                subprocess.run([str(a) for a in (sys.executable, scripts / script, *arguments)],
                               check=True, env=env)
            except subprocess.CalledProcessError as error:
                raise SystemExit(f"{cohort}/{model}: {script} failed with exit code "
                                 f"{error.returncode}; see the error above.") from None
