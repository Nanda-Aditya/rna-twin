# RNA Twin · A benchmark for synthetic bulk RNA-seq and clinical data

[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](https://www.python.org/)
[![Code: Apache 2.0](https://img.shields.io/badge/code-Apache%202.0-green.svg)](LICENSE)
[![dbTwin data: CC BY-NC 4.0](https://img.shields.io/badge/dbTwin_data-CC%20BY--NC%204.0-lightgrey.svg)](hf/LICENSE)
[![Preprint: Research Square](https://img.shields.io/badge/preprint-10.21203%2Frs.3.rs--11732548%2Fv2-b31b1b.svg)](https://doi.org/10.21203/rs.3.rs-11732548/v2)
[![Hugging Face dataset](https://img.shields.io/badge/%F0%9F%A4%97%20dataset-NandaAditya%2Frna--twin-yellow.svg)](https://huggingface.co/datasets/NandaAditya/rna-twin)
[![Code DOI](https://img.shields.io/badge/code-10.5281%2Fzenodo.25724400-1682D4.svg)](https://doi.org/10.5281/zenodo.25724400)
[![Zenodo baselines](https://img.shields.io/badge/baselines-10.5281%2Fzenodo.24757984-1682D4.svg)](https://doi.org/10.5281/zenodo.24757984)

**RNA Twin** scores synthetic bulk RNA-seq and clinical cohorts on the analyses researchers
actually run on them.

Would a synthetic cohort lead you to prioritize the same genes and pathways as the real cohort?
Synthetic patient data is only useful if it leads to the same conclusions as the real data. Most
fidelity checks compare distributions and correlations, and those can look excellent while effect
sizes shrink toward zero. RNA Twin tests differential expression, pathway enrichment,
classifiers and the genes they rely on, and how much a synthetic release reveals about the
patients it was trained on.

---

## Benchmark overview

![Benchmark design: real cohort and config, shared splits, two generators and two noise controls, four evaluation blocks, scorecard and public release.](docs/figures/design.png)

*Benchmark design, with TCGA-LUAD as the example. Every model uses the same splits. The full
synthetic cohort is used for fidelity, differential expression and pathways. Each of five
training folds yields a separate synthetic cohort, scored on its held-out real patients. The
scorecard ticks are schematic; actual results are below.*

- **Three public cohorts**: pediatric IBD (RISK), sepsis (GSE189400) and lung adenocarcinoma
  (TCGA-LUAD). See [the cohorts](#the-cohorts).
- **Four evaluation blocks**: global fidelity, discovery (eight age- and sex-adjusted DE contrasts
  and Hallmark GSEA), prediction (three tasks) and privacy. The metrics are summarized below.
- **Two generators and two noise controls**: dbTwin 2.0 and a Gaussian copula. Noise10 and Noise40
  are real records perturbed by known amounts, so you can see how each metric responds to damage.
- **Equal terms for any generator**: the same folds, code and thresholds for every model.
  [Score your own generator](#score-your-own-generator).

### Metrics

Seven checks, each with a fixed threshold, make up the scorecard. Privacy is reported but not
scored. Full methods are in [How we evaluate](#how-we-evaluate).

| Block | What we measure | Scorecard check |
|---|---|---|
| Global fidelity | **Co-expression ρ**: do real and synthetic data show the same gene-gene correlations (500 most variable genes)? **UMAP MMD**: how far apart are real and synthetic samples in one shared embedding? **Clinical TVD**: do the clinical variables match within each class? | ρ ≥ 0.8 · MMD ≤ 0.1 |
| Discovery | **DE slope**: slope of synthetic on real log2 fold changes, where 1 means the same effect sizes. **Gene recovery**: share of real DE genes also called DE in the synthetic cohort. **NES r**: correlation of Hallmark pathway enrichment scores. **Pathway recall**: share of real significant pathways also significant in the synthetic cohort | Slope 0.8–1.25 · relaxed recovery ≥ 0.8 · NES r ≥ 0.8 |
| Prediction | **ROC-AUC gap**: synthetic-trained (TSTR) vs real-trained (TRTR) classifiers, both tested on the same held-out real patients. **SHAP r**: do the two classifiers rely on the same genes? | Gap ≤ 0.05 · SHAP r ≥ 0.8 |
| Privacy | **DCR ratio**: how close synthetic records sit to their training records, relative to real records' nearest neighbors (both 5th-percentile and median ratios are reported). **Excess training success**: how much better an attribute-inference attack works on training patients than on held-out ones | Reported, not scored |

---

## Results at a glance

Scorecard checks passed, out of the [seven above](#metrics).

| Model | Pediatric RISK | Sepsis | TCGA-LUAD |
|---|:---:|:---:|:---:|
| dbTwin 2.0 | **7** | **7** | **6** |
| Gaussian copula | 2 | 2 | 3 |
| Noise10 (control) | 5 | 4 | 3 |
| Noise40 (control) | 2 | 2 | 3 |

A high score is not a privacy guarantee: Noise10, a lightly perturbed copy of the real records,
passes up to five checks and is the easiest release to attack.

- **Gene-level effects.** Across eight contrasts, the mean slope of synthetic on real log2 fold
  changes was 0.92 for dbTwin and 0.33 for the copula. Strict gene recovery was 86% and 34%. In
  ulcerative colitis, the copula reversed the sign of TNFα/NF-κB enrichment.
  [Details](#differential-expression-and-pathways).
- **Prediction.** Classifiers trained on either generator's data were within 0.05 ROC-AUC of
  real-trained ones on all three tasks. The genes they relied on differed: mean SHAP Pearson r was
  0.91–0.96 for dbTwin and 0.32–0.61 for the copula. [Details](#prediction-and-top-shap-genes).
- **Privacy.** When the attacker knew age, sex and 100 genes, excess training success was lower
  for the copula than for dbTwin in all three cohorts. [Details](#record-proximity-and-attribute-inference).

---

## Quick start

1. Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then clone the
   repository:

   ```sh
   git clone https://github.com/Nanda-Aditya/rna-twin.git
   cd rna-twin
   ```

2. Download the synthetic data and run the benchmark on one release:

   ```sh
   uv run python get_data.py
   uv run python scripts/run_pipe.py sepsis --model dbTwin
   ```

   `get_data.py` sets up both Python environments, downloads the copula and noise controls from
   Zenodo (no account needed), and asks you to log in to Hugging Face for dbTwin. If you have not
   yet accepted the data use agreement, it opens the
   [dataset page](https://huggingface.co/datasets/NandaAditya/rna-twin) and waits while you do.
   Without a Hugging Face account, run `get_data.py --skip-dbtwin` and score the baselines with
   `--model GaussianCopula deid10 deid40`.

The full run recomputes every metric from the real and synthetic CSVs and takes 1–2 hours per
cohort. To rebuild only the figures from the saved metrics, add `--steps figs`; this takes about
a minute. Outputs go to `datasets/<cohort>/<model>/artifacts/`: `metrics.csv` (every summary
metric), the per-gene, per-fold and per-secret arrays in five `.npz` files, `run.json` (run
settings) and the figures in `figs/`.

---

## Data

| What | Where | Access |
|---|---|---|
| Real cohorts, splits, code, metrics and figures | This repository ([saved results](datasets/metrics_summary.csv)) | Open |
| dbTwin 2.0 releases | [Hugging Face](https://huggingface.co/datasets/NandaAditya/rna-twin) | Gated data use agreement, CC BY-NC 4.0 |
| Gaussian copula and noise controls | [Zenodo](https://doi.org/10.5281/zenodo.24757984), or [regenerate them](#reproducing-the-copula-and-noise-controls) | Open |

> [!NOTE]
> **This is version 2 of the benchmark.** Every cohort was regenerated and every benchmark rerun.
> It is described in the [v2 preprint](https://doi.org/10.21203/rs.3.rs-11732548/v2). The results in the
> [v1 preprint](https://doi.org/10.21203/rs.3.rs-11732548/v1) are at GitHub tag
> [`v1-archive`](https://github.com/Nanda-Aditya/rna-twin/tree/v1-archive) and Hugging Face
> revision `v1.0.0`.

## Results

Definitions and thresholds are in [Metrics](#metrics) and [How we evaluate](#how-we-evaluate).

### Differential expression and pathways

Correlation alone can miss attenuation. In sepsis, the copula's shrunken log2 fold changes
correlated with the real estimates at r = 0.937, but the slope was 0.69: the copula tracked the
real effects closely while shrinking them by about a third. Across all eight contrasts, the mean
slope was 0.92 for dbTwin and 0.33 for the copula.

Relaxing the synthetic DE thresholds recovered more genes at the cost of precision. In sepsis,
gene recovery rose from 86% to 96% for dbTwin and from 53% to 72% for the copula.
Precision fell from 89% to 68% and from 62% to 55%, respectively.

![Adjusted fold-change slopes and strict gene recovery for the two generators across eight contrasts.](docs/figures/discovery.png)

*The dashed line marks a slope of one. LUAD contrasts compare wild-type with mutant tumors
and deceased with living patients. Sepsis with bloodstream infection (BSI) is compared with
no sepsis. Crohn's disease and ulcerative colitis (UC) are each compared with non-IBD controls.
LUAD uses rounded, normalized RSEM estimates. The other two cohorts use read counts.*

For UC versus control, the Hallmark normalized enrichment score for TNFα signaling via NF-κB
was 3.04 in real data, 2.92 for dbTwin and −1.85 for the copula. The adjusted results for
[dbTwin](datasets/pediatric_risk/dbTwin/artifacts/de_adj.npz) and the
[copula](datasets/pediatric_risk/GaussianCopula/artifacts/de_adj.npz) store pathway names
in `gsea_terms` and UC scores in `c1_real_nes` and `c1_synthetic_nes`.

### Prediction and top SHAP genes

Matching ROC-AUC does not mean matching biology. Both generators were within 0.05 of
real-trained classifiers on all three tasks, but mean SHAP Pearson r ranged from 0.910 to 0.956
for dbTwin and from 0.324 to 0.605 for the copula. In TCGA-LUAD, the real-trained classifier
reached an AUC of only 0.573 for tumor stage, so high agreement on that task still leaves weak
discrimination.

![Prediction: TSTR vs TRTR ROC-AUC and SHAP concordance for each release.](docs/figures/prediction.png)

*Each classifier was tested on the same real patients as its real-trained counterpart.
Dashed lines mark equal ROC-AUC and the benchmark threshold of 0.8 for SHAP Pearson r.
The two noise controls are perturbed copies of real records.*

Inspect the sepsis results for [dbTwin](datasets/sepsis/dbTwin/artifacts/metrics.csv),
[Gaussian copula](datasets/sepsis/GaussianCopula/artifacts/metrics.csv),
[Noise10](datasets/sepsis/deid10/artifacts/metrics.csv) and [Noise40](datasets/sepsis/deid40/artifacts/metrics.csv).

### Record proximity and attribute inference

![Noise10 records lie closest to their training records. The copula has the lowest excess training success in the 100-gene attack in each cohort.](docs/figures/privacy.png)

*Left, the median distance from synthetic records to their nearest real training record divided by
the median distance between real training records and their nearest other training record. The
dashed line marks equal medians. Right, the attacker knows age, sex and the expression of 100
genes. Excess training success is the difference in attack success on training and held-out
patients, shown in percentage points.*

With 100 genes known, excess training success ranged from 0.047 to 0.100 for dbTwin and
0.028 to 0.089 for the copula. Noise10 had the highest excess (0.266 to 0.355) and the
lowest distance ratios (median 0.13 to 0.15; 5th percentile 0.12 to 0.17). The benchmark reports
both median and 5th-percentile (p5) DCR ratios; the figure shows the median, while the p5 ratios
were 1.02 to 1.14 for dbTwin and 0.99 to 1.15 for the copula. An excess of 0.100 corresponds to
10.0 percentage points in the figure.

The benchmark averages each secret's excess over the folds in which it was tested and reports the
median of the ten largest means. The gene secrets can vary across folds. The two privacy measures
address different risks. Neither establishes that a release is safe to share.

<details>
<summary><b>All 12 releases and additional metrics</b></summary>

[View the summary CSV](datasets/metrics_summary.csv). Co-expression, UMAP and DE compare
the full cohorts. The remaining metrics use the five training splits. The summary reports SHAP
**Spearman ρ over the top 50** and mean adjusted DE log2FC **Pearson r**. The figures above use
SHAP **Pearson r** and per-contrast DE **slope** from each release's `artifacts/metrics.csv`.
The DCR column reports the mean of the five median distance ratios; each release's
`artifacts/metrics.csv` reports both the median (`privacy_median_ratio`) and 5th-percentile
(`privacy_p5_ratio`) ratios.

| Cohort | Model | Co-expr. ρ | UMAP MMD | AUC TRTR | AUC TSTR | SHAP ρ | DE log2FC r | DCR ratio | Attr. inf. (age, sex) | Attr. inf. (+genes) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pediatric RISK | dbTwin 2.0 | 0.995 | 0.033 | 0.880 | 0.872 | 0.87 | 0.960 | 1.11 | 0.044 | 0.073 |
| Pediatric RISK | Gaussian copula | 0.993 | 0.102 | 0.880 | 0.839 | 0.38 | 0.382 | 1.05 | 0.034 | 0.051 |
| Pediatric RISK | Noise10 | 1.000 | 0.010 | 0.880 | 0.883 | 0.60 | 0.891 | 0.13 | 0.221 | 0.344 |
| Pediatric RISK | Noise40 | 0.997 | 0.024 | 0.880 | 0.746 | 0.14 | 0.347 | 0.56 | 0.058 | 0.098 |
| Sepsis | dbTwin 2.0 | 0.974 | 0.036 | 0.894 | 0.893 | 0.84 | 0.995 | 0.97 | 0.059 | 0.100 |
| Sepsis | Gaussian copula | 0.943 | 0.101 | 0.894 | 0.884 | 0.58 | 0.937 | 1.05 | 0.086 | 0.089 |
| Sepsis | Noise10 | 0.999 | 0.013 | 0.894 | 0.897 | 0.59 | 0.971 | 0.15 | 0.207 | 0.355 |
| Sepsis | Noise40 | 0.980 | 0.026 | 0.894 | 0.675 | 0.09 | 0.152 | 0.62 | 0.072 | 0.148 |
| TCGA-LUAD | dbTwin 2.0 | 0.965 | 0.046 | 0.573 | 0.572 | 0.84 | 0.903 | 1.02 | 0.023 | 0.047 |
| TCGA-LUAD | Gaussian copula | 0.955 | 0.083 | 0.573 | 0.545 | 0.27 | 0.552 | 1.06 | 0.020 | 0.028 |
| TCGA-LUAD | Noise10 | 0.999 | 0.011 | 0.573 | 0.529 | 0.45 | 0.767 | 0.13 | 0.057 | 0.266 |
| TCGA-LUAD | Noise40 | 0.988 | 0.015 | 0.573 | 0.535 | 0.04 | 0.144 | 0.40 | 0.030 | 0.098 |

TRTR trains on real data and TSTR trains on synthetic data. Both are tested on the same
held-out real patients. Attribute-inference values in the table are proportions.

</details>

<details>
<summary><b>Inspect one release · Sepsis expression fidelity</b></summary>

![Joint UMAP and gene co-expression for the sepsis cohort](datasets/sepsis/dbTwin/artifacts/figs/expression_fidelity.png)

*Sepsis cohort, dbTwin 2.0. (A) Real and synthetic samples embedded in a single UMAP fit.
(B) Correlations among the 500 most variable genes, real below the diagonal and synthetic above, in
the same gene order.*

</details>

## The cohorts

The [RISK-IBD cohort](datasets/pediatric_risk/README.md) includes ileal biopsies from
treatment-naive children with IBD and non-IBD controls. The [sepsis comparison](datasets/sepsis/README.md)
excludes 69 patients with sepsis from a non-bloodstream source. Of 510 tumors in
[TCGA-LUAD](datasets/tcga_luad/README.md), 508 had stage labels for prediction.

| Folder | Source | Samples | Genes | Clinical columns | Prediction target |
|---|---|---:|---:|---:|---|
| `pediatric_risk` | RISK pediatric IBD, [GSE57945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57945) | 322 | 43,790 | 4 | `sample_disease`: Crohn's, UC, control |
| `sepsis` | [GSE189400](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189400) | 152 | 27,097 | 4 | `Classification`: SepsisBSI vs No-Sepsis |
| `tcga_luad` | TCGA-LUAD, [cBioPortal PanCancer Atlas](https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018) | 510 | 19,719 | 10 | `clinical_stage_clean`: I, II, advanced |

| Model (folder) | What it is |
|---|---|
| dbTwin 2.0 (`dbTwin`) | Proprietary generator from dbTwin, Inc. The generator code is private. Full and fold-specific outputs are on Hugging Face |
| Gaussian copula (`GaussianCopula`) | log1p → z → lossless SVD; copula on clinical columns + PC scores; per-gene quantile map back to real marginals ([`generator/gen_copula.py`](generator/gen_copula.py)) |
| Noise10 / Noise40 (`deid10` / `deid40`) | Noise controls. Flip 10% / 40% of each clinical column, add Gaussian noise (0.1 / 0.4 × gene SD) on log1p expression, shuffle rows ([`generator/gen_deid.py`](generator/gen_deid.py)) |

Each release comes with six synthetic files:

- **One full synthetic cohort**, with the same size and columns as the real cohort. This is the
  one to use for analysis. The benchmark uses it for the clinical, co-expression, UMAP, DE and
  pathway comparisons.
- **Five fold cohorts**, each generated from one real training split only. The benchmark tests
  each against its matching held-out real split for TSTR, SHAP, and privacy. Splits 0 to 4 in
  `real_data/split_manifest.csv` correspond to fold files 1 to 5.

> [!NOTE]
> Don't pool the five fold files into one cohort. Each is a separate synthetic version of a
> different training split.

In every CSV, the first column is the sample index. Gene columns keep their source IDs: Ensembl
IDs, plus some gene symbols in TCGA-LUAD. RISK and sepsis values are integer read counts.
TCGA-LUAD values are upper-quartile-normalized RSEM estimates, not read counts: each sample's
75th percentile over non-zero genes is about 1,000, and the synthetic values are integers on the
same scale. Each cohort folder has its own `README.md` with the exact source files, processing
steps, and clinical column codings.

## How we evaluate

All expression analyses except DE and pathways use log2(CPM + 1), with CPM computed from each
sample's total counts. Every model is scored with the same code, folds and
`datasets/<cohort>/bench_metrics.yaml`.

| Check | Method |
|---|---|
| Clinical fidelity | Total variation distance (TVD) between real and synthetic clinical distributions within each target class, judged against a 500-resample bootstrap band for sampling noise |
| Co-expression | Pearson gene-gene correlations among the 500 most variable real genes, computed in each cohort; Spearman ρ between the real and synthetic upper triangles |
| Global structure | Genes above the 40th variance percentile, reduced to 100 joint principal components and one 2-D UMAP fit; RBF-kernel MMD on the UMAP coordinates |
| Differential expression | DESeq2 fit separately to real and synthetic counts, `~ condition` and age/sex-adjusted `~ age + sex + condition` (details below) |
| Pathways | Preranked GSEA of the DESeq2 Wald statistics against the MSigDB Hallmark gene sets (FDR < 0.05, set size 15 to 500); NES Pearson r and pathway recall |
| Prediction | Elastic-net logistic regression over five stratified outer splits, using the most variable genes (90% of the training-fold size). C is tuned on real training data only and reused for every model. TRTR and TSTR are scored on the same held-out real patients. |
| SHAP | Mean \|SHAP\| on held-out real patients over all genes with a non-zero real-trained coefficient, compared between real- and synthetic-trained models in each class |
| DCR | Ratio of synthetic-to-training to training-to-nearest-other-training distances on standardized expression. The benchmark reports ratios of medians and of fifth percentiles |
| Attribute inference | Anonymeter. The attacker knows the clinical QIs (age, sex), with or without 100 expression genes, and tries to infer the other clinical variables and 100 secret genes. |

Differential expression details:

- Real DE genes: padj < 0.05 and |log2FC| > 0.5.
- Synthetic DE genes: strict (padj < 0.05, |log2FC| > 0.5) or relaxed (padj < 0.075,
  |log2FC| > 0.4). The relaxed rule is meant for screening, with candidates confirmed on real
  data.
- DE calls, recall and precision use DESeq2 adjusted p-values and the unshrunken (MLE) log2FC.
  Gene recovery (recall) is the fraction of real DE genes called DE in the synthetic cohort.
  Precision is the fraction of synthetic DE genes called DE in the real cohort. Sign agreement
  is assessed separately. The scorecard uses relaxed recall. The discovery figure shows strict recall.
- Effect-size agreement (log2FC r, slope of synthetic on real, sign agreement) uses apeGLM-type
  shrunken log2FC (PyDESeq2 `lfc_shrink`, real and synthetic shrunk separately) over the same
  real DE genes, both clipped to ±8. Shrinkage keeps genes with near-zero counts in one group
  from dominating the fit. Both log2FC versions are saved in `de_adj.npz` / `de_cond.npz`.
- The age/sex-adjusted design is the default (metrics section `DE_adj`); `~ condition` is
  reported as `DE_cond`.
- Every gene is tested in every cohort, but the summaries count only the 80% of tested genes with
  the highest mean real CPM.
- DESeq2 receives values rounded to integers. It assumes raw counts, so in TCGA-LUAD the p-values
  compare real and synthetic like for like but are not calibrated tests.

### Scorecard

The seven checks are listed in [Metrics](#metrics) and use the same thresholds for every release.
Gene recovery is the relaxed recall, the AUC gap is the absolute mean over folds and SHAP r is the
mean Pearson r. DE and pathway checks use the worst eligible contrast among the designated
clinical columns with at least 20 real DE genes. The thresholds are benchmark conventions:
suitability for a particular analysis depends on the effect sizes and errors it can tolerate.
Privacy has no pass threshold. [Thresholds](bench_utils/config.py) ·
[Scorecard code](bench_utils/scorecard.py)

## Running the benchmark

The default run requires all four releases for each selected cohort; `get_data.py` fetches all
four. The figures step also reads the full synthetic CSV for the clinical plots. You can browse
the saved PNGs directly.

```sh
uv run python scripts/run_pipe.py                                  # all cohorts, all models
uv run python scripts/run_pipe.py sepsis --model dbTwin            # one release
uv run python scripts/run_pipe.py tcga_luad --steps figs           # figures from saved metrics
```

By default, `run_pipe.py` recomputes everything (DESeq2 and GSEA, both vanilla `~ condition` and
adjusted for age and sex, `~ age + sex + condition`; UMAP, the classifiers, and the privacy
attacks) and overwrites the saved outputs. `--steps` picks `metrics`, `figs` or both.
`scripts/results_table.py` rebuilds `datasets/results_<model>.csv`.

Each cohort's settings live in `datasets/<cohort>/bench_metrics.yaml`, shared by all models: the
prediction target, DE contrasts, attacker QIs, and gene counts. Editing them does
not regenerate the synthetic data, so run the full benchmark after any change.

The regularization search results (`cv_results.csv`) are committed and shared by all models. To
redo the search, for example for sepsis:

```sh
uv run python scripts/cv_trn.py datasets/sepsis/real_data datasets/sepsis/dbTwin/artifacts --ml-target Classification --force
```

### Reproducing the copula and noise controls

`get_data.py` downloads the published copula and noise-control releases from
[Zenodo](https://doi.org/10.5281/zenodo.24757984) (one zip per cohort that unzips into `datasets/`).
You can also generate and score them yourself, with no Hugging Face account. After installing
uv and cloning the repository, run the following from the repository root (sepsis shown).
The generators use seed 42 and the shared split manifest. Scoring replaces the saved metrics
and figures for the selected release.

```sh
uv run python scripts/setup_anonymeter.py
uv run python generator/gen_copula.py sepsis
uv run python scripts/run_pipe.py sepsis --model GaussianCopula
```

To generate and score both noise controls, use the same environment.

```sh
uv run python generator/gen_deid.py sepsis --noise 0.1   # deid10 (Noise10)
uv run python generator/gen_deid.py sepsis --noise 0.4   # deid40 (Noise40)
uv run python scripts/run_pipe.py sepsis --model deid10 deid40
```

Each writes the full cohort and its five training-fold cohorts to `datasets/<cohort>/<model>/`.

### Score your own generator

Use a new folder such as `datasets/sepsis/MyGenerator/`. Match the clinical field names,
target classes, gene identifiers, expression scale and CSV index convention of the source.
Generate one full cohort and five training cohorts, each with the same number of rows as
its real input. Fit all preprocessing and generation steps for each fold on its training rows only.
Keep the shared split manifest and benchmark configuration unchanged.

```text
datasets/sepsis/MyGenerator/
    syn_sepsis.csv
    artifacts/
        syn_sepsis_fold_1.csv
        ... through syn_sepsis_fold_5.csv
```

After installing uv and cloning the repository, set up the privacy environment if needed.
The runner copies the shared classifier settings into the artifacts folder when absent.

```sh
uv run python scripts/setup_anonymeter.py
uv run python scripts/run_pipe.py sepsis --model MyGenerator
```

Read the `DE_adj`, `GSEA_adj`, `ML`, `Privacy` and `Scorecard` sections in
`artifacts/metrics.csv`. Running the benchmark again replaces that release's metrics and figures.

<details>
<summary><b>What get_data.py does</b></summary>

- `uv run` builds `.venv` from `uv.lock` with Python 3.12, pinned in `.python-version`.
- It builds a separate `.venv_anonymeter` from `requirements_anon.txt`, because Anonymeter 1.1.0
  needs NumPy 1.x. The benchmark finds this environment on its own.
- It downloads any missing copula and noise-control CSVs from the open Zenodo record, pinned to
  version 2.0 (10.5281/zenodo.24757984), and checks each zip's MD5 before extracting it into
  `datasets/<cohort>/<model>/`. No account is needed.
- It logs you in to Hugging Face. If you have not accepted the data use agreement, it opens the
  dataset page and waits. `--skip-dbtwin` skips this and the dbTwin download;
  `--skip-baselines` skips Zenodo.
- It downloads any missing dbTwin synthetic CSVs from the pinned v2 snapshot (HF revision
  `v2.0`). HF `<cohort>/syn_<cohort>.csv` goes to `datasets/<cohort>/dbTwin/`, and HF
  `<cohort>/artifacts/syn_<cohort>_fold_<k>.csv` goes to `datasets/<cohort>/dbTwin/artifacts/`.
  Existing files are kept, so rerunning the script resumes an interrupted download.

</details>

<details>
<summary><b>Repository layout</b></summary>

```text
rna-twin/
|-- get_data.py               # Anonymeter environment + synthetic data download
|-- pyproject.toml, uv.lock   # main environment
|-- requirements_anon.txt     # Anonymeter environment
|-- hf/                       # HF dataset card, data license, data use agreement
|-- docs/figures/             # README figures
|-- scripts/                  # pipeline entry points
|-- bench_utils/              # shared metric, pathway, plotting, and config code
|-- generator/                # Gaussian copula and noise controls
`-- datasets/
    |-- metrics_summary.csv           # headline metrics, every cohort x model
    |-- results_dbTwin.csv            # per-contrast DE, SHAP, attribute inference
    `-- <cohort>/
        |-- README.md                 # source, processing, clinical codings
        |-- bench_metrics.yaml        # cohort settings, shared by all models
        |-- real_data/
        |   |-- expression.csv.gz     # samples x genes (normalized RSEM in TCGA-LUAD, else counts)
        |   |-- metadata.csv          # clinical variables
        |   `-- split_manifest.csv    # train/test assignments, splits 0-4
        `-- <model>/                  # dbTwin, GaussianCopula, deid10, deid40
            |-- syn_<cohort>.csv      # full synthetic cohort
            `-- artifacts/
                |-- syn_<cohort>_fold_<1-5>.csv   # synthetic training folds
                |-- metrics.csv                   # every summary metric
                |-- run.json                      # run settings (contrasts, columns, gene counts)
                |-- de_adj.npz, de_cond.npz       # per-gene DE and per-term GSEA (adjusted, ~ condition)
                |-- ml.npz                        # per-fold AUC, SHAP, SHAP concordance
                |-- privacy.npz                   # DCR distances, attribute inference per split/secret
                |-- fidelity.npz                  # UMAP, co-expression, gene statistics, clinical TVD
                |-- cv_results.csv                # regularization search
                |-- figure_metadata.json, data_files.json
                `-- figs/
```

| Script | What it does |
|---|---|
| [`scripts/run_pipe.py`](scripts/run_pipe.py) | Runs metrics and figures for any cohorts and models |
| [`scripts/compute_metrics.py`](scripts/compute_metrics.py) | Full-cohort and per-split fidelity, utility, pathway, and privacy metrics; DE and GSEA with and without age/sex adjustment; scorecard |
| [`scripts/create_figs.py`](scripts/create_figs.py) | Figures from saved artifacts |
| [`scripts/results_table.py`](scripts/results_table.py) | Per-contrast results table for one model |
| [`scripts/cv_trn.py`](scripts/cv_trn.py) | Regularization search on real training folds |
| [`scripts/setup_anonymeter.py`](scripts/setup_anonymeter.py) | Rebuilds only the Anonymeter environment |

Synthetic CSVs and local generator files are git-ignored.

</details>

<details>
<summary><b>Troubleshooting</b></summary>

| Problem | Fix |
|---|---|
| `uv` not found | Install uv, then reopen the terminal |
| Hugging Face says access denied | Accept the agreement on the dataset page with the same account you logged in with. `uv run hf auth login --force` switches accounts. |
| `get_data.py` was interrupted | Run it again. It keeps finished files and fetches the rest. |
| `cv_results.csv` is missing | Run the `cv_trn.py` command above for that cohort |
| Saved gene counts don't match the config | Restore the config, or rerun with the `metrics` step |
| Anonymeter not found | `uv run python scripts/setup_anonymeter.py` |
| Anonymeter worker fails with `No module named ...` | Delete `.venv_anonymeter/` and run `uv run python scripts/setup_anonymeter.py`. The error names the interpreter that ran. |

Once the environments and data are in place, everything runs offline. Gene symbols come from a
packaged HGNC table and Hallmark gene sets from a packaged MSigDB file; unmapped Ensembl IDs are
shown as they are. `get_data.py` never overwrites synthetic CSVs that already exist. If you switch
to a different Hugging Face revision, replace the files yourself and keep them consistent with the
split manifest and the saved metrics.

</details>

## License, data sources, and citation

The code is licensed under Apache 2.0 ([LICENSE](LICENSE), [NOTICE](NOTICE)). The dbTwin synthetic data
is © 2026 dbTwin, Inc. and licensed under CC BY-NC 4.0 ([hf/LICENSE](hf/LICENSE)). Downloading it
means accepting a short [data use agreement](hf/DUA.md): noncommercial use only, and no
reconstructing dbTwin's generation method or training a model to imitate it. Benchmarking,
comparing generators, privacy testing, and publishing your results are all allowed. For
commercial licensing, email aditya@dbtwin.ai.

The real data comes from GEO ([GSE57945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57945)
via Expression Atlas, [GSE189400](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189400))
and TCGA ([cBioPortal PanCancer Atlas](https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018)).
Its original terms still apply, so please also cite the original studies listed in each cohort's
`README.md`. The TCGA results shown here are in whole or part based upon data generated by the
TCGA Research Network: https://www.cancer.gov/tcga. Hallmark gene sets: MSigDB, CC BY 4.0 (Liberzon et al.,
Cell Systems 2015).

If you use the benchmark or the data, please cite the preprint and this repository:

```bibtex
@software{nanda2026rnatwin,
  title   = {rna-twin: synthetic bulk RNA-seq cohorts and benchmark},
  author  = {Nanda, Aditya},
  year    = {2026},
  version = {2.0},
  url     = {https://github.com/Nanda-Aditya/rna-twin}
}

@misc{nanda2026biomarker,
  title     = {Biomarker discovery using synthetic patient transcriptomes: a utility and privacy benchmark on three public cohorts},
  author    = {Nanda, Aditya},
  publisher = {Research Square},
  year      = {2026},
  doi       = {10.21203/rs.3.rs-11732548/v2},
  note      = {Preprint, version 2}
}
```

Data: dbTwin 2.0 releases on [Hugging Face](https://huggingface.co/datasets/NandaAditya/rna-twin)
(revision `v2.0`); Gaussian copula and noise controls on Zenodo,
[10.5281/zenodo.24757984](https://doi.org/10.5281/zenodo.24757984).

The benchmark author is Chief Scientific Officer and co-founder of dbTwin, Inc., and owns equity in the company.

Questions or bugs: open an issue or email aditya@dbtwin.ai.
