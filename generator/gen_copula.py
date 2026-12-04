"""PCA-compressed Gaussian copula: the existing copula models clinical columns + all gene PCs."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from generator.GaussianCopulasynthesizer import GaussianCopulasynthesizer
from generator.release import run

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("cohort")
parser.add_argument("--n-jobs", type=int, default=8)
args = parser.parse_args()


def generate(rows, clinical_cols, genes, seed):
    clinical, counts = rows[clinical_cols], rows[genes].to_numpy(float)
    # k = n_train: all SVD components of the standardized log1p genes (lossless).
    x = np.log1p(counts)
    sd = x.std(axis=0)
    u, s, vt = np.linalg.svd((x - x.mean(axis=0)) / np.where(sd > 0, sd, 1), full_matrices=False)
    pcs = pd.DataFrame(u * s, index=rows.index, columns=[f"pc_{i}" for i in range(1, len(s) + 1)])
    data, metadata = clinical.copy(), dict.fromkeys(pcs, "numerical")
    for col in clinical_cols:
        if clinical[col].dtype == object:
            data[col], metadata[col] = clinical[col].fillna("__NA__"), "dummy_categorical"
        else:
            metadata[col] = "numerical"
            if clinical[col].isna().any():
                data[f"{col}_missing"] = clinical[col].isna().astype(int)
                metadata[f"{col}_missing"] = "missing_categorical"
                data[col] = clinical[col].fillna(clinical[col].median())
    data = data.join(pcs)
    synth = GaussianCopulasynthesizer(str(root / "tests" / "copula"), metadata)
    synth.fit(synth.preprocess(data), seed, n_jobs=args.n_jobs)
    syn = synth.postprocess(synth.sample(len(rows), seed), data)
    for col in clinical_cols:
        if f"{col}_missing" in syn:
            syn.loc[syn[f"{col}_missing"] == 1, col] = np.nan
        elif metadata[col] == "dummy_categorical":
            syn[col] = syn[col].astype(object).replace("__NA__", np.nan)
    # Inverse PCA, then map each gene's synthetic ranks onto its real counts (empirical marginal).
    ranks = (syn[pcs.columns].to_numpy() @ vt).argsort(axis=0).argsort(axis=0)
    counts = np.take_along_axis(np.sort(counts, axis=0), ranks * len(counts) // len(syn), axis=0)
    return syn[clinical_cols].join(pd.DataFrame(counts, index=syn.index, columns=genes))


run(args.cohort, "GaussianCopula", generate)
