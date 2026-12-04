"""Headline results table for one model across the three cohorts (default: dbTwin).

One row per cohort x DE contrast: DE recall and precision (padj 0.05; vanilla and age/sex
adjusted), log2FC slope (raw and |log2FC|-clipped; vanilla and adjusted), SHAP Pearson r, and
attribute-inference excess (standard and clinical-QI attacks, median of the top 10 secrets).
SHAP and attribute inference are per cohort (repeated on each contrast row).
Reads artifacts/metrics.csv and artifacts/de_adjusted.csv; writes datasets/results_<model>.csv
and prints a Markdown table.
"""

import argparse
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[1]
COHORTS = ("tcga_luad", "sepsis", "pediatric_risk")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--model", default="dbTwin")
args = parser.parse_args()

rows = []
for cohort in COHORTS:
    art = root / "datasets" / cohort / args.model / "artifacts"
    m = pd.read_csv(art / "metrics.csv")
    a = pd.read_csv(art / "de_adjusted.csv")
    vanilla = m[m.section == "DE"].set_index("metric")["value"]
    clip_v = a[a.section == "DE"].set_index("metric")["value"]
    adjusted = a[a.section == "DE_adjusted"].set_index("metric")["value"]
    overall = m[m.class_label.isna()].set_index("metric")["value"]
    clip_name = next(n for n in clip_v.index).rsplit("_lfc_slope_", 1)[1]
    for name in [n.removesuffix("_lfc_slope") for n in vanilla.index if n.endswith("_lfc_slope")]:
        rows.append({
            "cohort": cohort, "contrast": name.removeprefix("DE_"),
            "recall": vanilla[f"{name}_overlap_fraction_padj_005"],
            "precision": vanilla[f"{name}_precision_padj_005"],
            "lfc_slope": vanilla[f"{name}_lfc_slope"],
            f"lfc_slope_{clip_name}": clip_v[f"{name}_lfc_slope_{clip_name}"],
            "recall_adj": adjusted[f"{name}_overlap_fraction_padj_005"],
            "precision_adj": adjusted[f"{name}_precision_padj_005"],
            f"lfc_slope_{clip_name}_adj": adjusted[f"{name}_lfc_slope_{clip_name}"],
            "shap_r": overall["shap_pearson"],
            "attr_inf_standard": overall["attribute_inference_standard"],
            "attr_inf_clinical_qi": overall["attribute_inference_clinical_qi"],
        })

table = pd.DataFrame(rows)
table.to_csv(root / "datasets" / f"results_{args.model}.csv", index=False)
cells = table.map(lambda v: f"{v:.3f}" if isinstance(v, float) else str(v))
print("| " + " | ".join(table.columns) + " |\n|" + "---|" * len(table.columns))
print("\n".join("| " + " | ".join(row) + " |" for row in cells.to_numpy()))
