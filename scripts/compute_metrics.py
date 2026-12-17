#!/usr/bin/env python3
"""Compute every benchmark metric of one release: full-cohort fidelity, split-based ML and privacy.

Writes to the release's artifacts/ folder (layout in bench_utils/artifacts.py): run.json,
metrics.csv (every summary metric), de_cond.npz, de_adj.npz, ml.npz, privacy.npz, fidelity.npz.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Resolve helpers from this repository before editable installations.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench_utils import config as cfg
from bench_utils.artifacts import save_npz, write_run
from bench_utils.attr_infer import compute_secret_risk
from bench_utils.clinical_fidelity import compute_clinical_fidelity, tvd_noise_band
from bench_utils.config import DE_DESIGNS, contrast_names
from bench_utils.de import de_metric_rows, fit_contrasts
from bench_utils.de_ml_utils import compute_shap_correlation
from bench_utils.expression import log_cpm, n_ml_features, top_variable_genes
from bench_utils.ml_wrapper import train_trtr_tstr
from bench_utils.pathways import contrast_gsea, pathway_metric_rows
from bench_utils.privacy_metrics import compute_dcr
from bench_utils.scorecard import scorecard_rows
from bench_utils.umap_coexp import compute_coexpression_artifacts, compute_umap_artifacts

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("input_dir", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("--ml-target", required=True)
parser.add_argument("--manifest", type=Path)
parser.add_argument("--full-synthetic", type=Path)
parser.add_argument("--clinical-cols", required=True)
parser.add_argument("--qi-cols", nargs=2, required=True, metavar=("AGE", "SEX"),
                    help="quasi-identifiers (age, sex): attribute inference and adjusted DE")
parser.add_argument("--n-genes-aux", type=int, default=50)
parser.add_argument("--n-genes-secret", type=int, default=50)
parser.add_argument("--n-genes-de", type=int, default=-1,
                    help="Number of DE genes; -1 uses all genes.")
parser.add_argument("--contrast", nargs=3, action="append",
                    metavar=("COLUMN", "CASE", "REFERENCE"))
args = parser.parse_args()
dataset_dir = args.input_dir.resolve()
dataset_name = (dataset_dir.parent.name if dataset_dir.name == "real_data"
                else dataset_dir.name)
if min(args.n_genes_aux, args.n_genes_secret) < 0:
    parser.error("gene counts must be non-negative")
if args.n_genes_de < -1:
    parser.error("--n-genes-de must be -1 (all genes) or non-negative")
clinical_cols = [column.strip() for column in args.clinical_cols.split(",")]
contrasts = [tuple(contrast) for contrast in args.contrast or []]
if not contrasts:
    parser.error("at least one --contrast COLUMN CASE REFERENCE is required")

clinical = pd.read_csv(args.input_dir / "metadata.csv", index_col=0)
expression = pd.read_csv(args.input_dir / "expression.csv.gz", index_col=0)
manifest = pd.read_csv(args.manifest or args.input_dir / "split_manifest.csv",
                       dtype={"sample_id": str})
cv_results = pd.read_csv(args.output_dir / "cv_results.csv")
clinical.index = clinical.index.map(str)
expression.index = expression.index.map(str)
real = expression.join(clinical, how="inner")
full_syn = pd.read_csv(
    args.full_synthetic or args.output_dir.parent / f"syn_{dataset_name}.csv", index_col=0)
genes = expression.columns.to_numpy()
selected_params = cv_results.loc[cv_results["selected"], ["C", "l1_ratio"]].drop_duplicates()
if len(selected_params) != 1:
    raise ValueError("Expected one selected C and l1_ratio; rerun cv_trn.py")
C, l1_ratio = selected_params.iloc[0]
clinical_qi = args.qi_cols
clinical_secrets = [column for column in clinical
                    if column not in clinical_qi and "id" not in column.lower()]
splits = [str(split) for split, _ in manifest.groupby("split", sort=True)]
rows = []  # metrics.csv: (section, metric, statistic, value, std, n_splits, class_label)


def add(section, metric, value, std=np.nan, n=1, statistic="mean", class_label=""):
    rows.append((section, metric, statistic, value, std, n, class_label))


# ---- Split-based ML and privacy: train on each fold's real training set or its release. ----
ml, privacy_folds, dcr, attribute_inference = {}, [], [], []
real_shap, synthetic_shap, active, class_labels = [], [], [], None
for fold, (split, rows_split) in enumerate(manifest.groupby("split", sort=True), start=1):
    partition = rows_split["partition"].str.lower()
    trn = real.loc[rows_split.loc[partition == "train", "sample_id"]]
    tst = real.loc[rows_split.loc[partition == "test", "sample_id"]]
    syn = pd.read_csv(args.output_dir / f"syn_{dataset_name}_fold_{fold}.csv", index_col=0)
    x_trn, x_tst, x_syn = (log_cpm(frame[genes]) for frame in (trn, tst, syn))
    ml_real, ml_syn, ml_genes = train_trtr_tstr(
        x_trn, trn[args.ml_target], x_syn, syn[args.ml_target], x_tst, tst[args.ml_target],
        n_ml_features(len(trn), len(genes)), C, l1_ratio)
    # Both models share the sorted class order, which SHAP arrays and class_labels follow.
    class_labels = list(ml_real["classes"])
    if list(ml_syn["classes"]) != class_labels:
        raise ValueError(f"Split {split}: synthetic classes {list(ml_syn['classes'])} "
                         f"differ from real classes {class_labels}")
    for kind, model, shap_values in (("real", ml_real, real_shap),
                                    ("synthetic", ml_syn, synthetic_shap)):
        shap_values.append(np.asarray(model["shap"]))
        ml[f"f{fold}_{kind}_shap"] = shap_values[-1]
        ml[f"f{fold}_{kind}_auc"] = np.asarray(np.mean(model["auc"]))
        ml[f"f{fold}_{kind}_n_active"] = np.asarray(int(np.any(
            np.abs(np.atleast_2d(model["coeff"])[:, 1:]) > cfg.ACTIVE_COEF, axis=0).sum()))
    active.append((int(ml[f"f{fold}_real_n_active"]), int(ml[f"f{fold}_synthetic_n_active"])))
    ml[f"f{fold}_shap_genes"] = np.asarray(ml_genes, dtype=str)

    privacy = compute_dcr(x_trn, x_syn)
    d_st, d_tt = (np.asarray(privacy[key]).ravel() for key in ("d_st", "d_stst"))
    dcr += [pd.DataFrame({"split": split, "comparison": comparison, "sample_id": ids.astype(str),
                          "distance": distances})
            for comparison, ids, distances in (("syn_trn", syn.index, d_st),
                                               ("trn_trn", trn.index, d_tt))]
    privacy_folds.append({"split": split, "p5_ratio": privacy["p5_ratio"],
                          "median_ratio": np.median(d_st) / np.median(d_tt),
                          "n_syn": len(d_st), "n_trn": len(d_tt)})
    ranked_genes = top_variable_genes(
        x_syn, min(args.n_genes_aux + args.n_genes_secret, len(genes))).tolist()
    attack_genes = ranked_genes[:args.n_genes_aux]
    secret_genes = ranked_genes[args.n_genes_aux:]
    # The attacker's genes are log2(CPM + 1); gene secrets keep their released raw counts.
    attack_trn, attack_syn, attack_tst = (
        frame.drop(columns=attack_genes).join(x[attack_genes])
        for frame, x in ((trn, x_trn), (syn, x_syn), (tst, x_tst)))
    for secret in [*clinical_secrets, *secret_genes]:
        for attack, gene_aux in (("standard", attack_genes), ("clinical_qi", [])):
            result = compute_secret_risk(
                attack_trn, attack_syn, attack_tst, gene_aux, clinical_qi, secret, 42 + fold
            ) if gene_aux or clinical_qi else None
            attribute_inference.append({"split": split, "attack": attack, "secret": secret,
                                        **(result or {})})

# ML: AUC per fold; SHAP concordance per fold and class over held-out real samples. Pearson r
# uses the top max(SHAP_MIN_K, n active real-trained genes) genes by real mean |SHAP| (undefined
# when either model has no active gene); Spearman rho the top SHAP_SP_K.
folds = range(1, len(splits) + 1)
labels = class_labels if real_shap[0].ndim == 3 else class_labels[1:2]
auc = {kind: np.array([float(ml[f"f{k}_{kind}_auc"]) for k in folds]) for kind in ("real", "synthetic")}
shap_r, shap_rho, failures, top10 = (np.full((len(folds), len(labels)), np.nan) for _ in range(4))
for k in folds:
    one = compute_shap_correlation([real_shap[k - 1]], [synthetic_shap[k - 1]], cfg.SHAP_SP_K,
                                   max(cfg.SHAP_MIN_K, active[k - 1][0]))
    if min(active[k - 1]) > 0:
        shap_r[k - 1] = np.atleast_1d(one["raw_correlations_r"][0])
    shap_rho[k - 1] = np.atleast_1d(one["raw_correlations_sp"][0])
    failures[k - 1] = np.atleast_1d(one["signal_failures"][0])
    real_imp, syn_imp = (np.nanmean(np.abs(s[k - 1]), axis=0).reshape(-1, len(labels))
                         for s in (real_shap, synthetic_shap))
    for c in range(len(labels)):
        top = lambda a: set(np.argsort(a[:, c])[::-1][:10])
        top10[k - 1, c] = len(top(real_imp) & top(syn_imp)) / 10
ml |= {"splits": np.asarray(splits, dtype=str), "class_labels": np.asarray(class_labels, dtype=str),
       "shap_class_labels": np.asarray(labels, dtype=str), "shap_r": shap_r, "shap_rho": shap_rho,
       "shap_signal_failures": failures.astype(bool), "shap_top10_overlap": top10}
for kind, name in (("real", "roc_auc_trtr"), ("synthetic", "roc_auc_tstr")):
    add("ML", name, auc[kind].mean(), auc[kind].std(), len(folds))
gap = auc["synthetic"] - auc["real"]
add("ML", "roc_auc_gap", gap.mean(), gap.std(), len(folds))
for name, values in (("shap_pearson", shap_r), ("shap_spearman", shap_rho),
                     ("shap_top10_overlap", top10)):
    valid = np.isfinite(values)
    add("ML", name, np.nanmean(values) if valid.any() else np.nan,
        np.nanstd(values) if valid.any() else np.nan, int(valid.any(axis=1).sum()))
    for c, label in enumerate(labels):
        column = values[:, c]
        ok = np.isfinite(column)
        add("ML", f"{name} [{label}]", np.nanmean(column) if ok.any() else np.nan,
            np.nanstd(column) if ok.any() else np.nan, int(ok.sum()), class_label=label)
add("ML", "shap_signal_failures", int(failures.sum()), statistic="count", n=len(folds))

# Privacy: DCR ratios per fold; attribute-inference excess (training minus control success) per
# secret, averaged over splits.
privacy_folds = pd.DataFrame(privacy_folds)
for metric, column in (("privacy_p5_ratio", "p5_ratio"), ("privacy_median_ratio", "median_ratio")):
    add("Privacy", metric, privacy_folds[column].mean(), privacy_folds[column].std(ddof=0),
        len(privacy_folds))
attacks = pd.DataFrame(attribute_inference)
attacks["excess"] = (attacks["training_attack_success_rate"]
                     - attacks["control_attack_success_rate"])
secrets = attacks.groupby(["attack", "secret"]).agg(
    n_splits=("split", "nunique"), excess_mean=("excess", "mean"),
    excess_sd=("excess", lambda e: e.std(ddof=0)),
    train_mean=("training_attack_success_rate", "mean"),
    control_mean=("control_attack_success_rate", "mean")).reset_index()
secrets["secret_type"] = np.select(
    [~secrets["secret"].isin(clinical_secrets), secrets["secret"].isin(clinical_cols)],
    ["gene", "clinical"], "other_clinical")
secrets["is_ml_target"] = secrets["secret"] == args.ml_target
# A clinical column that is constant in the real data cannot leak.
secrets["excluded_constant"] = [s in clinical and clinical[s].nunique() == 1
                                for s in secrets["secret"]]
for attack in ("standard", "clinical_qi"):
    scored = attacks.loc[(attacks["attack"] == attack) & np.isfinite(attacks["excess"])]
    per_secret = attacks.loc[attacks["attack"] == attack].groupby("secret")["excess"].mean()
    n_scored = scored["split"].nunique()
    name = f"attribute_inference_{attack}"
    add("Privacy", name, scored.groupby("secret")["excess"].mean().nlargest(10).median(),
        statistic="median_top10", n=n_scored)
    add("Privacy", f"{name}_columns_gt_02", (per_secret > cfg.AI_FLAG).sum() if n_scored else np.nan,
        statistic="count", n=n_scored)
    add("Privacy", f"{name}_max", per_secret.max(), statistic="max", n=n_scored)
    kept = secrets[(secrets["attack"] == attack) & ~secrets["excluded_constant"]]
    for group, frame in (("gene", kept[kept["secret_type"] == "gene"]),
                         ("clinical", kept[kept["secret_type"] != "gene"])):
        for stat in ("mean", "max"):
            add("Privacy", f"{name}_{group}_{stat}", frame["excess_mean"].agg(stat),
                statistic=stat, n=n_scored)
    target = kept[kept["is_ml_target"]]
    for key, column in (("excess", "excess_mean"), ("train", "train_mean"),
                        ("control", "control_mean")):
        add("Privacy", f"{name}_target_{key}", target[column].iloc[0] if len(target) else np.nan,
            n=n_scored)

# ---- Full-cohort fidelity: expression, clinical, DE and pathways. ----
fidelity = {}
x_real, x_full_syn = log_cpm(real[genes]), log_cpm(full_syn[genes])
umap_real, umap_syn, mmd = compute_umap_artifacts(x_real, x_full_syn)
co_genes, co_real, co_syn, coexpression = compute_coexpression_artifacts(x_real, x_full_syn)
for kind, embedding, frame in (("real", umap_real, real), ("synthetic", umap_syn, full_syn)):
    fidelity[f"umap_{kind}"] = np.asarray(embedding, dtype=float)
    fidelity[f"umap_{kind}_target"] = np.asarray(frame[args.ml_target], dtype=str)
fidelity |= {"umap_mmd": np.asarray(mmd), "coexpression_genes": np.asarray(co_genes, dtype=str),
             "coexpression_real": co_real, "coexpression_synthetic": co_syn,
             "coexpression_rho": np.asarray(coexpression)}
add("Global fidelity", "umap_mmd", mmd)
add("Global fidelity", "coexpression_spearman", coexpression)
# Per-gene log2(CPM + 1) mean and variance and zero-count fraction, every real sample vs the release.
syn_counts = full_syn[expression.columns]
x_expr, x_syn_all = log_cpm(expression), log_cpm(syn_counts)
gene_stats = pd.DataFrame({"gene": expression.columns,
                           "real_mean": x_expr.mean().to_numpy(), "real_var": x_expr.var().to_numpy(),
                           "real_zero": (expression == 0).mean().to_numpy(),
                           "syn_mean": x_syn_all.mean().to_numpy(), "syn_var": x_syn_all.var().to_numpy(),
                           "syn_zero": (syn_counts == 0).mean().to_numpy()})
for key, column in (("mean", "mean"), ("var", "var"), ("zero", "zero")):
    add("Global fidelity", f"gene_{key}_pearson",
        gene_stats[[f"real_{column}", f"syn_{column}"]].corr().iloc[0, 1])
varying = gene_stats[gene_stats["real_var"] > 0]
add("Global fidelity", "gene_var_ratio_median", (varying["syn_var"] / varying["real_var"]).median())

# Clinical TVD per (target class, clinical column), against the TVD of same-size bootstrap
# resamples of the real class (sampling noise).
phtp_cols = list(dict.fromkeys([args.ml_target, *clinical_cols]))
phtp0, phtp1 = real[phtp_cols], full_syn[phtp_cols]
tvd = compute_clinical_fidelity(phtp0, phtp1, args.ml_target, phtp_cols).join(
    tvd_noise_band(phtp0, phtp1, args.ml_target, phtp_cols, n_boot=cfg.TVD_N_BOOT),
    on=["target_class", "variable"])
tvd["above_noise"] = tvd["metric_value"] > tvd["null_hi"]
for kind in ("categorical", "continuous"):
    add("Clinical fidelity", f"tvd_max_{kind}",
        tvd.loc[tvd["variable_type"] == kind, "metric_value"].max())
add("Clinical fidelity", "tvd_n_above_noise", int(tvd["above_noise"].sum()), statistic="count")
add("Clinical fidelity", "tvd_n", len(tvd), statistic="count")

# DESeq2 fits raw counts; -1 tests all genes, otherwise the most variable real log2(CPM + 1) genes.
de_genes = genes if args.n_genes_de == -1 else top_variable_genes(x_real, args.n_genes_de)
# DE summaries keep the 80% of tested genes with the highest mean CPM in the real cohort.
mean_cpm = real[genes].div(real[genes].sum(axis=1), axis=0)[de_genes].mean() * 1e6
expression_mask = (mean_cpm >= mean_cpm.quantile(0.20)).to_numpy()
age_col, sex_col = args.qi_cols
de = {}
for design in DE_DESIGNS:
    arrays = {"genes": np.asarray(de_genes, dtype=str), "expression_mask": expression_mask,
              "contrasts": np.asarray(contrasts, dtype=str),
              **fit_contrasts(real, full_syn, de_genes, contrasts, design, age_col, sex_col)}
    # Preranked Hallmark GSEA of the Wald statistics (real and synthetic).
    contrast_gsea(arrays, contrasts)
    rows += [(*row, "") for row in de_metric_rows(arrays, contrasts, expression_mask, f"DE_{design}")]
    rows += [(*row, "") for row in pathway_metric_rows(arrays, contrasts, f"GSEA_{design}")]
    de[design] = arrays
# Group sizes of each contrast in the real cohort (model-free).
for (column, case, reference), name in zip(contrasts, contrast_names(contrasts)):
    levels = real[column].dropna().astype(str)
    add("DE", f"DE_{name}_n_case", int((levels == case).sum()), statistic="count")
    add("DE", f"DE_{name}_n_reference", int((levels == reference).sum()), statistic="count")

# ---- Scorecard: adjusted DE and GSEA over contrasts on the designated clinical columns with enough real DE genes. ----
rows += scorecard_rows(de["adj"], contrasts, clinical_cols,
                       [r for r in rows if r[0] == "GSEA_adj"], coexpression, mmd, gap.mean(),
                       np.nanmean(shap_r) if np.isfinite(shap_r).any() else np.nan)

# ---- Write. ----
args.output_dir.mkdir(parents=True, exist_ok=True)
write_run(args.output_dir, {
    "dataset": dataset_name, "splits": splits, "target": args.ml_target,
    "contrasts": [list(c) for c in contrasts], "clinical_cols": clinical_cols,
    "qi_cols": list(clinical_qi), "clinical_secrets": clinical_secrets,
    "class_labels": class_labels, "n_genes_aux": args.n_genes_aux,
    "n_genes_secret": args.n_genes_secret, "n_genes_de": args.n_genes_de,
    "ml": {"C": float(C), "l1_ratio": float(l1_ratio)}, "lfc_clip": cfg.LFC_CLIP})
pd.DataFrame(rows, columns=("section", "metric", "statistic", "value", "std", "n_splits",
                            "class_label")).to_csv(args.output_dir / "metrics.csv", index=False)
for design, arrays in de.items():
    save_npz(args.output_dir / f"de_{design}.npz", arrays)
save_npz(args.output_dir / "ml.npz", ml)
save_npz(args.output_dir / "privacy.npz",
         {"dcr_syn_trn": np.concatenate([d.loc[d["comparison"] == "syn_trn", "distance"] for d in dcr]),
          "dcr_trn_trn": np.concatenate([d.loc[d["comparison"] == "trn_trn", "distance"] for d in dcr])},
         {"dcr": pd.concat(dcr, ignore_index=True), "dcr_folds": privacy_folds,
          "attribute_inference": attacks.drop(columns="excess"), "ai_secrets": secrets})
save_npz(args.output_dir / "fidelity.npz", fidelity, {"gene_stats": gene_stats, "clinical_tvd": tvd})
print(f"wrote {args.output_dir}", flush=True)
