"""Shared I/O: write a full release and five fold releases in the dbTwin layout."""

import json
import logging
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
log = logging.getLogger("release")


def run(cohort, model, generate, attempts=10):
    """Call generate(rows, clinical_cols, genes, seed) on all rows and on each fold's train rows."""
    src, out = ROOT / "datasets" / cohort, ROOT / "datasets" / cohort / model
    clinical = pd.read_csv(src / "real_data" / "metadata.csv", index_col=0)
    expression = pd.read_csv(src / "real_data" / "expression.csv.gz", index_col=0)
    clinical.index, expression.index = clinical.index.map(str), expression.index.map(str)
    real = clinical.join(expression, how="inner")
    manifest = pd.read_csv(src / "real_data" / "split_manifest.csv", dtype={"sample_id": str})
    config = yaml.safe_load((out.parent / "bench_metrics.yaml").read_text(encoding="utf-8"))
    target, contrasts = config["ml_target"], config["de_contrasts"]
    clinical_cols, genes = list(clinical.columns), list(expression.columns)
    int_cols = [c for c in clinical_cols if pd.api.types.is_integer_dtype(clinical[c])]
    seeds = np.random.SeedSequence(42).generate_state(7).tolist()
    jobs = [(out / f"syn_{cohort}.csv", real, seeds[6], True)] + [
        (out / "artifacts" / f"syn_{cohort}_fold_{fold}.csv",
         real.loc[rows.loc[rows["partition"].str.lower() == "train", "sample_id"]],
         seeds[fold], False)
        for fold, (_, rows) in enumerate(manifest.groupby("split", sort=True), start=1)]
    (out / "artifacts").mkdir(parents=True, exist_ok=True)
    levels = lambda frame, col: set(frame[col].dropna().astype(str))
    for path, rows, seed, release in jobs:
        start = time.time()
        for attempt in range(attempts):
            syn = generate(rows, clinical_cols, genes, seed + attempt)
            syn = syn[clinical_cols + genes].reset_index(drop=True)
            syn[int_cols] = syn[int_cols].round().astype(int)
            syn[genes] = syn[genes].astype(int)
            missing = levels(rows, target) - levels(syn, target)
            if release:
                missing |= {str(v) for c in contrasts for v in c["categories"]} - set().union(
                    *(levels(syn, c["column"]) for c in contrasts))
            if not missing:
                break
            log.warning("%s seed %d lacks %s; resampling", path.name, seed + attempt, missing)
        else:
            raise RuntimeError(f"{path.name}: no valid sample in {attempts} attempts")
        assert (syn[genes].to_numpy() >= 0).all() and len(syn) == len(rows)
        syn.to_csv(path)
        log.info("%s: %d x %d in %.0fs", path.name, *syn.shape, time.time() - start)
    shutil.copy(src / "dbTwin" / "artifacts" / "cv_results.csv", out / "artifacts" / "cv_results.csv")
    data_files = json.loads((src / "dbTwin" / "artifacts" / "data_files.json").read_text())
    data_files |= {"root": f"datasets/{cohort}/{model}", "release_rows": str(len(real))}
    (out / "artifacts" / "data_files.json").write_text(json.dumps(data_files, indent=2))
    (out / "artifacts" / "generation_seeds.json").write_text(json.dumps({
        "master_seed": 42, "preprocess_seed": seeds[0],
        "generation_seeds": {str(i): s for i, s in enumerate(seeds[1:6])},
        "release_seed": seeds[6]}, indent=2))
