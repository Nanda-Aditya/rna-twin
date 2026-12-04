"""Age- and sex-adjusted DE for one release: DESeq2 `~ age + sex + condition`.

Companion to scripts/compute_metrics.py, whose DE is vanilla (`~ condition`). Same genes, same
expression filter and the same metric definitions (bench_utils.config.de_metric_rows); only the
design changes. Age and sex are the cohort's `qi_cols` in datasets/<cohort>/bench_metrics.yaml.
Age enters as a z-scored number, sex as a factor. Rows missing the contrast column, age or sex are
dropped. A covariate is left out of a fit when it is the contrast column itself or has one level.

Clipped log2FC slope: compute_metrics' lfc_slope is a least-squares fit, so a few genes with huge
|log2FC| (near-zero counts in one group) can dominate it. `<contrast>_lfc_slope_clip<c>` clips
real and synthetic log2FC to [-c, c] (--lfc-clip, set in scripts/run_pipe.py) before the same fit over
the same real DE genes. It is added for vanilla DE (from compute_metrics' benchmark_artifacts.npz,
section "DE") and for adjusted DE (section "DE_adjusted").

Outputs in datasets/<cohort>/<model>/artifacts/:
  de_adjusted.csv  metrics.csv-style rows: section "DE_adjusted" (same metric names as vanilla DE,
                   plus the clipped slope) and section "DE" (vanilla clipped slope only)
  de_adjusted.npz  per-gene log2FC / padj / stat (real and synthetic) per contrast
Run with the repo .venv and PYTHONDONTWRITEBYTECODE=1.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from joblib import parallel_backend
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from bench_utils.config import contrast_names, de_metric_rows, de_sets  # noqa: E402
from bench_utils.expression import log_cpm, top_variable_genes  # noqa: E402


def gexp_de_adjusted(counts, labels, age, sex, contrast):
    """DESeq2 Wald test of `contrast` = (case, reference), adjusted for age and sex.

    Mirrors bench_utils.gexp_de (raw counts rounded, refit_cooks=True, unshrunk log2FC), with the
    design `~ age + sex + condition`. `age` or `sex` may be None (left out of the design).
    """
    keep = labels.notna() & (age.notna() if age is not None else True) & (
        sex.notna() if sex is not None else True)
    metadata = labels[keep].astype(str).astype("category").to_frame("condition")
    terms = []
    if age is not None and age[keep].astype(float).std() > 0:
        a = age[keep].astype(float)
        metadata.insert(0, "age", (a - a.mean()) / a.std())
        terms.append("age")
    if sex is not None and sex[keep].astype(str).nunique() > 1:
        metadata.insert(0, "sex", sex[keep].astype(str).astype("category"))
        terms.append("sex")
    case, reference = map(str, contrast)
    if not {case, reference} <= set(metadata["condition"]):
        raise ValueError(f"Contrast {contrast} is absent")
    dds = DeseqDataSet(
        counts=counts.loc[keep].round().astype(int), metadata=metadata,
        design="~ " + " + ".join([*terms, "condition"]), refit_cooks=True, quiet=True)
    with parallel_backend("loky", n_jobs=6):
        dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", case, reference], quiet=True)
    stats.summary()
    return stats.results_df[["log2FoldChange", "padj", "stat"]], terms


parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("cohort")
parser.add_argument("--model", required=True)
parser.add_argument("--lfc-clip", type=float, default=8.0,
                    help="clip |log2FC| to this before the clipped slope fit")
args = parser.parse_args()


def clipped_slope_rows(artifacts, section):
    """Least-squares slope of synthetic on real log2FC over real DE genes, both clipped."""
    label = f"lfc_slope_clip{args.lfc_clip:g}"
    rows = []
    for index, name in enumerate(contrast_names(contrasts)):
        real_sig, _ = de_sets(artifacts, index, artifacts["full_de_expression_mask"])
        x, y = (np.clip(artifacts[f"full_c{index}_{kind}_lfc"][real_sig], -args.lfc_clip,
                        args.lfc_clip) for kind in ("real", "synthetic"))
        x, y = x[np.isfinite(y)], y[np.isfinite(y)]
        slope = np.polyfit(x, y, 1)[0] if len(x) > 2 and np.std(x) > 0 else np.nan
        rows.append((section, f"DE_{name}_{label}", "mean", slope, 0.0, 1))
    return rows

config = yaml.safe_load(
    (root / "datasets" / args.cohort / "bench_metrics.yaml").read_text(encoding="utf-8"))
age_col, sex_col = config["qi_cols"]
contrasts = [(c["column"], *map(str, c["categories"])) for c in config["de_contrasts"]]

real_dir = root / "datasets" / args.cohort / "real_data"
clinical = pd.read_csv(real_dir / "metadata.csv", index_col=0)
expression = pd.read_csv(real_dir / "expression.csv.gz", index_col=0)
clinical.index, expression.index = clinical.index.map(str), expression.index.map(str)
real = expression.join(clinical, how="inner")
model_dir = root / "datasets" / args.cohort / args.model
full_syn = pd.read_csv(model_dir / f"syn_{args.cohort}.csv", index_col=0)
genes = expression.columns.to_numpy()

# Same gene set and expression filter as compute_metrics.py.
de_genes = (genes if config["n_genes_de"] == -1
            else top_variable_genes(log_cpm(real[genes]), config["n_genes_de"]))
mean_cpm = real[genes].div(real[genes].sum(axis=1), axis=0)[de_genes].mean() * 1e6
mask = (mean_cpm >= mean_cpm.quantile(0.20)).to_numpy()

artifacts = {"full_de_genes": np.asarray(de_genes, dtype=str), "full_de_expression_mask": mask}
for index, (column, case, reference) in enumerate(contrasts):
    for kind, frame in (("real", real), ("synthetic", full_syn)):
        result, terms = gexp_de_adjusted(
            frame[de_genes], frame[column],
            frame[age_col] if age_col != column else None,
            frame[sex_col] if sex_col != column else None, (case, reference))
        result = result.reindex(de_genes)
        for key, field in (("lfc", "log2FoldChange"), ("padj", "padj"), ("stat", "stat")):
            artifacts[f"full_c{index}_{kind}_{key}"] = result[field].to_numpy()
        print(f"{column} {case} vs {reference} ({kind}): ~ {' + '.join([*terms, 'condition'])}",
              flush=True)

rows, _ = de_metric_rows(artifacts, contrasts, mask)
out = model_dir / "artifacts"
rows = [("DE_adjusted", *row[1:]) for row in rows] + clipped_slope_rows(artifacts, "DE_adjusted")
with np.load(out / "benchmark_artifacts.npz", allow_pickle=False) as vanilla:
    rows += clipped_slope_rows(vanilla, "DE")
metrics = pd.DataFrame(rows, columns=("section", "metric", "statistic", "value", "std", "n_splits"))
metrics.to_csv(out / "de_adjusted.csv", index=False)
np.savez_compressed(out / "de_adjusted.npz", **artifacts)
print(f"wrote {out / 'de_adjusted.csv'} ({len(metrics)} rows)")
