"""De-identification baseline: flip x% of each clinical column and add x% noise to expression."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from generator.release import run

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("cohort")
parser.add_argument("--noise", type=float, required=True)
args = parser.parse_args()


def generate(rows, clinical_cols, genes, seed):
    rng = np.random.default_rng(seed)
    syn = rows.sample(frac=1, random_state=rng)
    # Each flipped entry gets a different observed value of its column, drawn by real frequency.
    for col in clinical_cols:
        values, valid = syn[col].dropna().to_numpy(), np.flatnonzero(syn[col].notna())
        for i in rng.choice(valid, round(args.noise * len(valid)), replace=False):
            pool = values[values != syn[col].iat[i]]
            if len(pool):
                syn.iat[i, syn.columns.get_loc(col)] = rng.choice(pool)
    x = np.log1p(syn[genes].to_numpy(float))
    x += rng.normal(size=x.shape) * args.noise * x.std(axis=0)
    counts = np.clip(np.rint(np.expm1(x)), 0, None)
    return syn[clinical_cols].join(pd.DataFrame(counts, index=syn.index, columns=genes))


run(args.cohort, f"deid{round(args.noise * 100)}", generate)
