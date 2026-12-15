"""Headline results table for one model across the three cohorts (default: dbTwin).

One row per cohort x DE contrast: DE recall and precision (strict rule, padj 0.05), log2FC r and
slope (clipped log2FC) for the age/sex-adjusted design (`adj`, the default) and `~ condition`
(`cond`), SHAP Pearson r, and attribute-inference excess (standard and clinical-QI attacks, median
of the top 10 secrets). SHAP and attribute inference are per cohort (repeated on each row).
Reads artifacts/metrics.csv; writes datasets/results_<model>.csv and prints a Markdown table.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench_utils.artifacts import load_metrics, metric_values  # noqa: E402

root = Path(__file__).resolve().parents[1]
COHORTS = ("tcga_luad", "sepsis", "pediatric_risk")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--model", default="dbTwin")
args = parser.parse_args()

rows = []
for cohort in COHORTS:
    m = load_metrics(root / "datasets" / cohort / args.model / "artifacts")
    de = {design: metric_values(m, f"DE_{design}") for design in ("adj", "cond")}
    ml, privacy = metric_values(m, "ML"), metric_values(m, "Privacy")
    for name in [n.removesuffix("_lfc_slope") for n in de["adj"].index if n.endswith("_lfc_slope")]:
        rows.append({"cohort": cohort, "contrast": name.removeprefix("DE_"),
                     **{f"{key}_{design}": de[design][f"{name}_{metric}"]
                        for design in ("adj", "cond")
                        for key, metric in (("recall", "overlap_fraction_padj_005"),
                                            ("precision", "precision_padj_005"),
                                            ("lfc_r", "lfc_pearson"), ("lfc_slope", "lfc_slope"))},
                     "shap_r": ml["shap_pearson"],
                     "attr_inf_standard": privacy["attribute_inference_standard"],
                     "attr_inf_clinical_qi": privacy["attribute_inference_clinical_qi"]})

table = pd.DataFrame(rows)
table.to_csv(root / "datasets" / f"results_{args.model}.csv", index=False)
cells = table.map(lambda v: f"{v:.3f}" if isinstance(v, float) else str(v))
print("| " + " | ".join(table.columns) + " |\n|" + "---|" * len(table.columns))
print("\n".join("| " + " | ".join(row) + " |" for row in cells.to_numpy()))
