"""Preranked GSEA of DESeq2 Wald statistics against the MSigDB Hallmark gene sets."""

from functools import lru_cache
from importlib import resources

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bench_utils.config import contrast_names, demo_run
from bench_utils.de_ml_utils import map_ensembl_to_symbols
from bench_utils.plot_utils_ml import MODEL_COLORS, STYLE, _style_ax

GSEA_FDR = 0.05
GSEA_MIN_SIZE, GSEA_MAX_SIZE = 15, 500
GSEA_PERMUTATIONS = 100 if demo_run else 1000
HALLMARK_GMT = "data/h.all.v2026.1.Hs.symbols.gmt"


@lru_cache(maxsize=1)
def hallmark_sets():
    """Hallmark term -> gene symbols, from the packaged MSigDB GMT (offline)."""
    lines = resources.files("bench_utils").joinpath(HALLMARK_GMT).read_text("utf-8").splitlines()
    return {term: genes for term, _, *genes in (line.split("\t") for line in lines if line)}


def prerank_gsea(stat, genes, seed=42):
    """Preranked GSEA of Wald statistics `stat` over Ensembl `genes`; one row per Hallmark term.

    Unmapped and non-finite genes are dropped; a symbol shared by several genes keeps the one
    with the largest |stat|. Terms outside the size limits have NaN `nes` and `fdr`.
    """
    import gseapy

    ranks = pd.Series(np.asarray(stat, dtype=float), index=map_ensembl_to_symbols(list(genes)))
    ranks = ranks[np.isfinite(ranks) & ~ranks.index.str.startswith("ENSG")]
    ranks = ranks.iloc[np.argsort(-ranks.abs().to_numpy(), kind="stable")]
    ranks = ranks[~ranks.index.duplicated()].sort_values(ascending=False)
    result = gseapy.prerank(
        rnk=ranks, gene_sets=hallmark_sets(), min_size=GSEA_MIN_SIZE, max_size=GSEA_MAX_SIZE,
        permutation_num=GSEA_PERMUTATIONS, seed=seed, threads=6, outdir=None, no_plot=True,
        verbose=False).res2d.set_index("Term")
    return pd.DataFrame({
        "nes": result["NES"].astype(float), "fdr": result["FDR q-val"].astype(float),
        "n_genes": result["Tag %"].str.split("/").str[1].astype(int),
    }).reindex(sorted(hallmark_sets()))


def contrast_gsea(arrays, contrasts):
    """Preranked Hallmark GSEA of every full-cohort contrast in a DE npz dict, real and synthetic.

    Both cohorts are ranked over the same genes: those kept by the DE expression filter
    (`expression_mask`) with a finite Wald statistic in real and synthetic data. Adds
    `gsea_terms` and `c{i}_{kind}_{nes,fdr,n_genes}` to `arrays`.
    """
    genes = np.asarray(arrays["genes"])
    arrays["gsea_terms"] = np.asarray(sorted(hallmark_sets()), dtype=str)
    for contrast_index, _ in enumerate(contrasts):
        stats = {kind: arrays[f"c{contrast_index}_{kind}_stat"] for kind in ("real", "synthetic")}
        ranked = arrays["expression_mask"] & np.isfinite(stats["real"]) & np.isfinite(
            stats["synthetic"])
        for kind, stat in stats.items():
            result = prerank_gsea(stat[ranked], genes[ranked])
            for key in ("nes", "fdr", "n_genes"):
                arrays[f"c{contrast_index}_{kind}_{key}"] = result[key].to_numpy(dtype=float)


def pathway_scores(artifacts, index):
    """Real and synthetic NES and significance masks over terms with finite NES in both."""
    nes, fdr = ({kind: artifacts[f"c{index}_{kind}_{key}"] for kind in ("real", "synthetic")}
                for key in ("nes", "fdr"))
    valid = np.isfinite(nes["real"]) & np.isfinite(nes["synthetic"])
    return ({kind: values[valid] for kind, values in nes.items()},
            {kind: values[valid] < GSEA_FDR for kind, values in fdr.items()},
            artifacts["gsea_terms"][valid])


def pathway_metric_rows(artifacts, contrasts, section):
    """metrics.csv GSEA rows (`GSEA_<contrast>_<metric>`) of every full-cohort contrast.

    Pathway recall is the share of real-significant terms (FDR < GSEA_FDR) that are also
    significant in synthetic data with the same NES sign; sign concordance covers all terms.
    """
    rows = []
    for index, name in enumerate(contrast_names(contrasts)):
        nes, sig, _ = pathway_scores(artifacts, index)
        x, y = nes["real"], nes["synthetic"]
        r = np.corrcoef(x, y)[0, 1] if len(x) > 1 and np.std(x) > 0 and np.std(y) > 0 else np.nan
        both = sig["real"] & sig["synthetic"] & (np.sign(x) == np.sign(y))
        n_real, n_synthetic, n_both = map(np.count_nonzero, (sig["real"], sig["synthetic"], both))
        values = {"nes_pearson": r,
                  "sign_concordance": np.mean(np.sign(x) == np.sign(y)) if len(x) else np.nan,
                  "pathway_recall": n_both / n_real if n_real else np.nan,
                  "pathway_precision": n_both / n_synthetic if n_synthetic else np.nan,
                  "real_sig_pathways": n_real, "synthetic_sig_pathways": n_synthetic,
                  "overlap_sig_pathways": n_both, "tested_pathways": len(x)}
        rows.extend((section, f"GSEA_{name}_{key}", "mean", value, 0.0, 1)
                    for key, value in values.items())
    return rows


def plot_gsea_scatter(artifacts, index, title, n_labels=8):
    """Real vs synthetic Hallmark NES for full-cohort contrast `index`; returns the figure."""
    s = STYLE
    nes, sig, terms = pathway_scores(artifacts, index)
    x, y = nes["real"], nes["synthetic"]
    same = np.sign(x) == np.sign(y)
    r = np.corrcoef(x, y)[0, 1] if len(x) > 1 else np.nan
    n_real = np.count_nonzero(sig["real"])
    recall = np.count_nonzero(sig["real"] & sig["synthetic"] & same) / n_real if n_real else np.nan
    fig, ax = plt.subplots(figsize=(5.6, 4.6), dpi=300)
    lim = max(1.0, np.ceil(np.abs(np.r_[x, y]).max())) if len(x) else 1.0
    ax.axhline(0, lw=0.6, color="#BBBBBB")
    ax.axvline(0, lw=0.6, color="#BBBBBB")
    ax.plot([-lim, lim], [-lim, lim], ls="--", lw=1, color="#888888")
    for mask, label, color in (
            (sig["real"] & sig["synthetic"] & same, "Significant in both", MODEL_COLORS["dbtwin"]),
            (sig["real"] & ~(sig["synthetic"] & same), "Real only", MODEL_COLORS["real"]),
            (~sig["real"] & sig["synthetic"], "Synthetic only", "#E69F00"),
            (~sig["real"] & ~sig["synthetic"], "Neither", "#CCCCCC")):
        ax.scatter(x[mask], y[mask], s=28, color=color, edgecolors="black", linewidths=0.4,
                   label=f"{label} ({np.count_nonzero(mask)})", zorder=3)
    # List the strongest real-significant terms with their real / synthetic NES.
    top = np.argsort(-np.abs(np.where(sig["real"], x, 0)))[:min(n_labels, n_real)]
    ax.text(0.03, 0.97, "Top real pathways (real / synthetic NES)\n" + "\n".join(
        f"{terms[i].removeprefix('HALLMARK_').replace('_', ' ').lower()}  "
        f"{x[i]:.2f} / {y[i]:.2f}" for i in top),
        transform=ax.transAxes, ha="left", va="top", fontsize=6.5, linespacing=1.4)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel="Real NES", ylabel="Synthetic NES")
    ax.set_title(f"{title}\nNES r = {r:.2f}, recall = {recall:.0%}, "
                 f"sign concordance = {np.mean(same):.0%}", fontsize=s["title"] * 0.8)
    ax.legend(fontsize=8, frameon=False, loc="lower right",
              title=f"Hallmark sets, FDR < {GSEA_FDR:g}", title_fontsize=8)
    ax.tick_params(labelsize=s["tick"])
    _style_ax(ax)
    fig.tight_layout()
    return fig
