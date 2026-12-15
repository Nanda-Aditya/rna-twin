"""Differential expression (PyDESeq2) on the full real and synthetic cohorts, and its metrics.

Two designs per contrast: `cond` (`~ condition`) and `adj` (`~ age + sex + condition`, age as a
z-scored number, sex as a factor; a covariate is left out when it is the contrast column or has
one level). The contrast's reference level is the factor's base level, so the case-vs-reference
log2FC is one model coefficient; it is reported unshrunken (`lfc`, the MLE) and shrunken with the
apeGLM prior (`lfc_shrunk`). DE calls and gene recovery use `padj` and the MLE `lfc`; effect-size
agreement (r, slope, sign) uses `lfc_shrunk` (`EFFECT_LFC`); GSEA ranks the Wald `stat`.
"""

import numpy as np
import pandas as pd
from joblib import parallel_backend
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from bench_utils.config import (
    BORDER_PADJ, DE_LFC_MIN, DE_REAL_PADJ, DE_RULES, DE_SYN_LFC_MIN, EFFECT_LFC, LFC_CLIP, PADJ_BINS,
    contrast_names, de_label)

FIELDS = ("lfc", "lfc_shrunk", "padj", "stat")


def deseq2_contrast(counts, labels, contrast, age=None, sex=None):
    """DESeq2 Wald test of `contrast` = (case, reference) in `labels`; one row per gene.

    `counts` is samples x genes (rounded to integers). Rows missing the label, or a given
    covariate, are dropped. Cook's-distance outliers are replaced and refit as in R DESeq2
    (`refit_cooks=True`); genes still flagged, and genes removed by independent filtering, have
    padj NaN. Returns columns `lfc` (MLE), `lfc_shrunk` (apeGLM), `padj` and `stat`, and the
    design terms used.
    """
    keep = labels.notna()
    for covariate in (age, sex):
        if covariate is not None:
            keep &= covariate.notna()
    labels = labels[keep].astype(str)
    case, reference = map(str, contrast)
    if not {case, reference} <= set(labels):
        raise ValueError(f"Contrast {contrast} is absent")
    levels = [reference, *sorted(set(labels) - {reference})]
    metadata = pd.DataFrame({"condition": pd.Categorical(labels, categories=levels)},
                            index=labels.index)
    terms = []
    if age is not None and age[keep].astype(float).std() > 0:
        a = age[keep].astype(float)
        metadata.insert(0, "age", (a - a.mean()) / a.std())
        terms.append("age")
    if sex is not None and sex[keep].astype(str).nunique() > 1:
        metadata.insert(0, "sex", sex[keep].astype(str).astype("category"))
        terms.append("sex")
    dds = DeseqDataSet(
        counts=counts.loc[keep].round().astype(int), metadata=metadata,
        design="~ " + " + ".join([*terms, "condition"]), refit_cooks=True, quiet=True)
    with parallel_backend("loky", n_jobs=6):
        dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", case, reference], quiet=True)
    stats.summary()
    result = stats.results_df.rename(columns={"log2FoldChange": "lfc"})[["lfc", "padj", "stat"]].copy()
    # PyDESeq2 0.5.3 shrinks on dds.X, the counts before Cook's outlier replacement, while the MLE
    # of refitted genes uses the replaced counts; shrink on the replaced counts, as the MLE does.
    original = dds.X.copy()
    if "refitted" in dds.var and dds.var["refitted"].any():
        dds.X[:, dds.var_names.get_indexer(dds.counts_to_refit.var_names)] = dds.counts_to_refit.X
    stats.lfc_shrink(coeff=f"condition[T.{case}]")
    dds.X[:] = original
    result["lfc_shrunk"] = stats.results_df["log2FoldChange"]
    return result[list(FIELDS)], terms


def fit_contrasts(real, synthetic, genes, contrasts, design, age_col, sex_col):
    """Fit every contrast on the full real and synthetic cohorts; returns the npz arrays.

    Keys: `c{i}_{real,synthetic}_{lfc,lfc_shrunk,padj,stat}` over `genes` (NaN where untested).
    """
    arrays = {}
    for index, (column, case, reference) in enumerate(contrasts):
        for kind, frame in (("real", real), ("synthetic", synthetic)):
            covariates = ({} if design == "cond" else {
                "age": frame[age_col] if age_col != column else None,
                "sex": frame[sex_col] if sex_col != column else None})
            result, terms = deseq2_contrast(frame[genes], frame[column], (case, reference),
                                            **covariates)
            result = result.reindex(genes)
            for field in FIELDS:
                arrays[f"c{index}_{kind}_{field}"] = result[field].to_numpy(dtype=float)
            print(f"DE {design}: {column} {case} vs {reference} ({kind}): ~ "
                  f"{' + '.join([*terms, 'condition'])}", flush=True)
    return arrays


def de_mask(padj, lfc, padj_max, lfc_min):
    """Genes with padj < padj_max and |lfc| > lfc_min; missing values are never DE."""
    return ((np.nan_to_num(padj, nan=1.0) < padj_max)
            & (np.abs(np.nan_to_num(lfc, nan=0.0)) > lfc_min))


def de_sets(arrays, index, gene_mask=None):
    """Return the real DE mask and {rule: synthetic DE mask} of contrast `index`."""
    def mask(kind, padj, lfc_min):
        selected = de_mask(arrays[f"c{index}_{kind}_padj"], arrays[f"c{index}_{kind}_lfc"],
                           padj, lfc_min)
        return selected if gene_mask is None else selected & gene_mask

    return mask("real", DE_REAL_PADJ, DE_LFC_MIN), {
        rule: mask("synthetic", padj, DE_SYN_LFC_MIN[padj]) for rule, padj in DE_RULES.items()}


def lfc_agreement(real_lfc, synthetic_lfc):
    """Pearson r and least-squares slope (synthetic on real) of clipped log2FC, sign agreement.

    Both log2FC are clipped to [-LFC_CLIP, LFC_CLIP] for r and slope; genes with a missing
    synthetic log2FC are dropped. All three need more than two genes.
    """
    keep = np.isfinite(synthetic_lfc) & np.isfinite(real_lfc)
    x, y = real_lfc[keep], synthetic_lfc[keep]
    if len(x) <= 2:
        return np.nan, np.nan, np.nan
    xc, yc = np.clip(x, -LFC_CLIP, LFC_CLIP), np.clip(y, -LFC_CLIP, LFC_CLIP)
    ok = np.std(xc) > 0 and np.std(yc) > 0
    return (np.corrcoef(xc, yc)[0, 1] if ok else np.nan,
            np.polyfit(xc, yc, 1)[0] if np.std(xc) > 0 else np.nan,
            np.mean(np.sign(x) == np.sign(y)))


def de_contrast_metrics(arrays, index, gene_mask, lfc_field=EFFECT_LFC):
    """Metrics of contrast `index` over the expression-filtered genes `gene_mask`.

    Real DE genes (padj and MLE log2FC) define recall, the log2FC agreement (on `lfc_field`,
    shrunken by default), the borderline split (real padj from BORDER_PADJ up to the real
    cutoff) and the strict and relaxed recall within each PADJ_BINS stratum of real padj.
    """
    real_de, synthetic_de = de_sets(arrays, index, gene_mask)
    n_real = int(real_de.sum())
    r, slope, sign = lfc_agreement(arrays[f"c{index}_real_{lfc_field}"][real_de],
                                   arrays[f"c{index}_synthetic_{lfc_field}"][real_de])
    values = {"lfc_pearson": r, "lfc_slope": slope, "sign_concordance": sign,
              "real_de_genes": n_real}
    for rule, padj in DE_RULES.items():
        label = de_label(padj)
        overlap, total = int((real_de & synthetic_de[rule]).sum()), int(synthetic_de[rule].sum())
        values |= {f"synthetic_de_genes_{label}": total, f"overlap_de_genes_{label}": overlap,
                   f"overlap_fraction_{label}": overlap / n_real if n_real else np.nan,
                   f"precision_{label}": overlap / total if total else np.nan}
    strict = real_de & synthetic_de["strict"]
    real_padj = np.nan_to_num(arrays[f"c{index}_real_padj"], nan=1.0)
    border = real_de & (real_padj >= BORDER_PADJ)
    values |= {"borderline_de_genes": int(border.sum()),
               "share_borderline": border.sum() / n_real if n_real else np.nan,
               "recall_borderline": strict[border].sum() / border.sum() if border.any() else np.nan,
               "recall_nonborderline": (strict[real_de & ~border].sum() / (real_de & ~border).sum()
                                        if (real_de & ~border).any() else np.nan)}
    for band, (lo, hi) in enumerate(zip(PADJ_BINS[:-1], PADJ_BINS[1:])):
        in_band = real_de & (real_padj >= lo) & (real_padj < hi)
        values |= {f"band{band}_real_de_genes": int(in_band.sum()),
                   **{f"band{band}_hits_{rule}": int((in_band & synthetic_de[rule]).sum())
                      for rule in DE_RULES}}
    return values


def de_metric_rows(arrays, contrasts, gene_mask, section, lfc_field=EFFECT_LFC):
    """metrics.csv rows (`DE_<contrast>_<metric>`) for every contrast."""
    rows = []
    for index, name in enumerate(contrast_names(contrasts)):
        rows += [(section, f"DE_{name}_{key}", "mean", value, 0.0, 1)
                 for key, value in de_contrast_metrics(arrays, index, gene_mask, lfc_field).items()]
    return rows
