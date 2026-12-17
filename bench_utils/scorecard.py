"""Benchmark scorecard: seven pass/fail checks per release (metrics.csv section `Scorecard`).

DE and GSEA checks use the adjusted design over contrasts on the designated clinical columns with at least MIN_REAL_DE
real DE genes; the DE slope check needs every such contrast's slope in [SLOPE_LO, SLOPE_HI].
"""

import numpy as np
import pandas as pd

from bench_utils import config as cfg
from bench_utils.config import EFFECT_LFC, contrast_names
from bench_utils.de import de_contrast_metrics


def scorecard_rows(de_adj, contrasts, clinical_cols, gsea_rows, coexpression, mmd, auc_gap, shap_r,
                   lfc_field=EFFECT_LFC):
    """metrics.csv rows (section, metric, statistic, value, std, n_splits, class_label).

    `gsea_rows` are the `GSEA_adj` metric rows; `auc_gap` is the mean TSTR - TRTR AUC and
    `shap_r` the mean SHAP r; `lfc_field` is the log2FC used for r and slope.
    """
    rows = []

    def add(metric, value, n=1, statistic="mean"):
        rows.append(("Scorecard", metric, statistic, value, np.nan, n, ""))

    mask = np.asarray(de_adj["expression_mask"]).astype(bool)
    graded = [i for i, (column, _, _) in enumerate(contrasts) if column in clinical_cols]
    per_contrast = pd.DataFrame([de_contrast_metrics(de_adj, i, mask, lfc_field) for i in graded],
                                index=graded, columns=None if graded else ["real_de_genes"])
    per_contrast = per_contrast[per_contrast["real_de_genes"] >= cfg.MIN_REAL_DE]
    gsea_r = pd.Series({i: r[3] for i, name in enumerate(contrast_names(contrasts))
                        for r in gsea_rows if r[1] == f"GSEA_{name}_nes_pearson"})
    gsea_r = gsea_r.reindex(per_contrast.index)
    slope = per_contrast.get("lfc_slope", pd.Series(dtype=float))
    worst = {"de_lfc_slope_worst": slope.iloc[np.argmax(np.abs(np.log(slope.clip(lower=1e-6))))]
             if len(slope) else np.nan,
             "de_lfc_pearson_worst": per_contrast.get("lfc_pearson", pd.Series(dtype=float)).min(),
             "de_recall_relaxed_worst": per_contrast.get(
                 f"overlap_fraction_{cfg.de_label(0.075)}", pd.Series(dtype=float)).min(),
             "gsea_nes_pearson_worst": gsea_r.min()}
    for name, value in worst.items():
        add(name, value, n=len(per_contrast))
    checks = {"coexp": coexpression >= cfg.SCORE_COEXP_MIN,
              "mmd": mmd <= cfg.SCORE_MMD_MAX,
              "de_slope": bool(slope.between(cfg.SLOPE_LO, cfg.SLOPE_HI).all()),
              "de_recall": worst["de_recall_relaxed_worst"] >= cfg.SCORE_RECALL_MIN,
              "gsea_r": worst["gsea_nes_pearson_worst"] >= cfg.SCORE_GSEA_R_MIN,
              "auc": abs(auc_gap) <= cfg.SCORE_AUC_GAP_MAX,
              "shap": shap_r >= cfg.SCORE_SHAP_MIN}
    for name, passed in checks.items():
        add(f"pass_{name}", int(bool(passed)), statistic="pass")
    add("n_pass", sum(map(bool, checks.values())), n=len(checks), statistic="count")
    return rows
