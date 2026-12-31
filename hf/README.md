---
license: other
license_name: dbtwin-dua
license_link: https://huggingface.co/datasets/NandaAditya/rna-twin#license-and-data-use-agreement
pretty_name: 'rna-twin: synthetic bulk RNA-seq cohorts'
language:
- en
task_categories:
- tabular-classification
tags:
- biology
- genomics
- rna-seq
- gene-expression
- transcriptomics
- differential-expression
- synthetic-data
- privacy
- tabular
- healthcare
size_categories:
- n<1K
extra_gated_heading: Accept the dbTwin Data Use Agreement
extra_gated_description: Read the agreement at the end of this card before requesting access.
extra_gated_prompt: 'By requesting access you agree to the Data Use Agreement: noncommercial use only
  and no reverse engineering of the generator.
  Full text: https://huggingface.co/datasets/NandaAditya/rna-twin#license-and-data-use-agreement'
extra_gated_button_content: Agree and access
extra_gated_fields:
  Full name: text
  Affiliation: text
  Organization type:
    type: select
    options:
    - Academic
    - Pharma/Biotech
    - AI company
    - Hospital/Foundation
    - Government
    - Individual/Student
    - Other
  Intended use: text
  I agree to the Data Use Agreement: checkbox
  May dbTwin contact you about future releases? (optional consent):
    type: select
    options:
    - 'No'
    - 'Yes'
configs:
- config_name: pediatric_risk
  data_files:
  - split: full
    path: pediatric_risk/syn_pediatric_risk.csv
  - split: fold1_synthetic
    path: pediatric_risk/artifacts/syn_pediatric_risk_fold_1.csv
  - split: fold2_synthetic
    path: pediatric_risk/artifacts/syn_pediatric_risk_fold_2.csv
  - split: fold3_synthetic
    path: pediatric_risk/artifacts/syn_pediatric_risk_fold_3.csv
  - split: fold4_synthetic
    path: pediatric_risk/artifacts/syn_pediatric_risk_fold_4.csv
  - split: fold5_synthetic
    path: pediatric_risk/artifacts/syn_pediatric_risk_fold_5.csv
- config_name: sepsis
  data_files:
  - split: full
    path: sepsis/syn_sepsis.csv
  - split: fold1_synthetic
    path: sepsis/artifacts/syn_sepsis_fold_1.csv
  - split: fold2_synthetic
    path: sepsis/artifacts/syn_sepsis_fold_2.csv
  - split: fold3_synthetic
    path: sepsis/artifacts/syn_sepsis_fold_3.csv
  - split: fold4_synthetic
    path: sepsis/artifacts/syn_sepsis_fold_4.csv
  - split: fold5_synthetic
    path: sepsis/artifacts/syn_sepsis_fold_5.csv
- config_name: tcga_luad
  data_files:
  - split: full
    path: tcga_luad/syn_tcga_luad.csv
  - split: fold1_synthetic
    path: tcga_luad/artifacts/syn_tcga_luad_fold_1.csv
  - split: fold2_synthetic
    path: tcga_luad/artifacts/syn_tcga_luad_fold_2.csv
  - split: fold3_synthetic
    path: tcga_luad/artifacts/syn_tcga_luad_fold_3.csv
  - split: fold4_synthetic
    path: tcga_luad/artifacts/syn_tcga_luad_fold_4.csv
  - split: fold5_synthetic
    path: tcga_luad/artifacts/syn_tcga_luad_fold_5.csv
---

# rna-twin

Synthetic bulk RNA-seq cohorts with linked clinical data, each benchmarked against the real
cohort it was made from.

This dataset holds synthetic versions of three public cohorts: pediatric inflammatory bowel
disease (RISK, GSE57945), sepsis (GSE189400), and TCGA lung adenocarcinoma. Every synthetic
sample has full-transcriptome expression and clinical variables, generated with
[dbTwin](https://dbtwin.com). For each cohort you get one full synthetic cohort and five
training-fold cohorts.

![Sepsis: joint real/synthetic UMAP and gene co-expression](assets/qa_preview.png)

*Sepsis cohort. (A) Real and synthetic samples embedded in a single UMAP fit. (B) Correlations
among the 500 most variable genes, real below the diagonal and synthetic above.*

[Benchmark code](https://github.com/Nanda-Aditya/rna-twin) ·
[Preprint](https://doi.org/10.21203/rs.3.rs-11732548/v2) ·
[HF collection](https://huggingface.co/collections/NandaAditya/dbtwin-rna-seq-benchmarks-6ae363d8070a32e0b12e71f2) ·
[Data Use Agreement](#license-and-data-use-agreement)

## Get the data

Anyone can download the files after accepting the
[Data Use Agreement](#license-and-data-use-agreement). In short: noncommercial use only, and no
reverse engineering of the generator.

1. Log in to Hugging Face, fill in the access form on this page, and click **Agree and access**.
2. Log in from the terminal with the same account: `hf auth login`. If the CLI isn't installed,
   use `uvx --from huggingface-hub hf auth login`.
3. Load a cohort. Each config (`pediatric_risk`, `sepsis`, `tcga_luad`) has a `full` split and
   `fold1_synthetic` through `fold5_synthetic`.

```python
from datasets import load_dataset

full = load_dataset("NandaAditya/rna-twin", "sepsis", split="full",
                    revision="v2.0", token=True)
fold1 = load_dataset("NandaAditya/rna-twin", "sepsis", split="fold1_synthetic",
                     revision="v2.0", token=True)
```

Or with pandas:

```python
import pandas as pd
from huggingface_hub import hf_hub_download

path = hf_hub_download("NandaAditya/rna-twin", "sepsis/syn_sepsis.csv",
                       repo_type="dataset", revision="v2.0")
df = pd.read_csv(path, index_col=0)
```

To rerun the benchmark yourself, clone the [GitHub repo](https://github.com/Nanda-Aditya/rna-twin)
and run `uv run python get_data.py`. It walks you through the login and agreement steps and
downloads these files into `datasets/<cohort>/dbTwin/`. To rerun the dbTwin benchmark for
sepsis, use `uv run python scripts/run_pipe.py sepsis --model dbTwin`.

## Files

```text
<cohort>/syn_<cohort>.csv                        full synthetic cohort
<cohort>/artifacts/syn_<cohort>_fold_<1-5>.csv   synthetic training folds
assets/qa_preview.png
LICENSE                                          CC BY-NC 4.0
DUA.md                                           Data Use Agreement
```

Each `<cohort>/` folder mirrors `datasets/<cohort>/dbTwin/` in the benchmark repo.

Each row is one synthetic sample. The first, unnamed column is a row index, not a gene or a
patient ID, so read it with `index_col=0`. The remaining columns are expression values and
clinical variables under their source names. Genes are Ensembl IDs, plus some gene symbols in
TCGA-LUAD. Clinical values can be missing. RISK and sepsis expression values are read counts.
TCGA-LUAD values are not read counts: they are integers on the scale of the source data,
upper-quartile-normalized RSEM, where each sample's 75th percentile over non-zero genes is about
1,000.

| Cohort | Full rows | Fold rows (1-5) | Genes | Clinical columns | Prediction target |
|---|---:|---|---:|---:|---|
| `pediatric_risk` | 322 | 257, 257, 258, 258, 258 | 43,790 | 4 | `sample_disease` |
| `sepsis` | 152 | 121, 121, 122, 122, 122 | 27,097 | 4 | `Classification` |
| `tcga_luad` | 510 | 406, 406, 406, 407, 407 | 19,719 | 10 | `clinical_stage_clean` |

The clinical columns are:

- RISK: `sample_disease`, `Sample Characteristic[sex]`,
  `Sample Characteristic[age at diagnosis years]`, `Sample Characteristic[organism part]`
- Sepsis: `age`, `sex`, `ethnicity`, `Classification`
- TCGA-LUAD: `clinical_os_months`, `clinical_os_status`, `clinical_age`, `clinical_sex`,
  `clinical_egfr_mut`, `clinical_kras_mut`, `clinical_alk_mut`, `clinical_tp53_mut`,
  `clinical_stk11_mut`, `clinical_stage_clean`

Which file to use:

- **The full file** is the one to use for analysis. The benchmark uses it for the clinical,
  co-expression, UMAP, DE and pathway comparisons.
- **Each fold file** was generated from one real training split only, so compare it only with
  its matching held-out real split. The split manifests are in the GitHub repo. Don't pool the
  five folds into one cohort.

## How the data was made

dbTwin is a proprietary generator that does not use deep learning. It takes a real expression
matrix and the sample metadata and generates synthetic samples with both expression and clinical
values. The full cohort was generated from all real samples. Each fold cohort was generated from
one training split, with that split's held-out patients left out. The generator itself is not
included here or in the GitHub repo.

## Benchmark results

The [benchmark repository](https://github.com/Nanda-Aditya/rna-twin) stores the results for
each cohort in `datasets/<cohort>/dbTwin/artifacts/metrics.csv`. Co-expression, UMAP,
differential expression (DE) and pathway analyses use the full cohorts. Values with ± are
means and standard deviations over five outer splits.

| Measure | Pass if | Pediatric RISK | Sepsis | TCGA-LUAD |
|---|---|---:|---:|---:|
| Co-expression Spearman ρ | ≥ 0.8 | 0.995 ✅ | 0.974 ✅ | 0.965 ✅ |
| UMAP MMD | ≤ 0.1 | 0.033 ✅ | 0.036 ✅ | 0.046 ✅ |
| ROC-AUC, real-trained (TRTR) | reference | 0.880 ± 0.032 | 0.894 ± 0.032 | 0.573 ± 0.036 |
| ROC-AUC, synthetic-trained (TSTR) | Absolute gap from TRTR ≤ 0.05 | 0.872 ± 0.033 ✅ | 0.893 ± 0.024 ✅ | 0.572 ± 0.031 ✅ |
| SHAP Pearson r | ≥ 0.8 | 0.950 ± 0.022 ✅ | 0.910 ± 0.034 ✅ | 0.956 ± 0.019 ✅ |

Both classifiers are evaluated on the same held-out real patients. SHAP Pearson r compares
mean absolute SHAP values over all genes with a nonzero coefficient in the real-trained model.
In TCGA-LUAD, both classifiers had limited ability to predict tumor stage.

**Differential expression and pathways.** All eight contrasts adjust for age and sex.
The benchmark counts genes in the top 80% by mean expression in the real cohort.
Real DE genes have adjusted p < 0.05 and |log2FC| > 0.5. Relaxed recall is the fraction of
these genes recovered in the synthetic cohort at adjusted p < 0.075 and |log2FC| > 0.4.
Both rules use unshrunken log2 fold changes.

For real DE genes, Pearson r and the slope of synthetic on real log2 fold changes use
apeGLM-type shrinkage as implemented in PyDESeq2, with both estimates clipped to ±8.
Pathway r compares normalized enrichment scores (NES) from Hallmark gene set enrichment
analysis ranked by the Wald statistic. TCGA-LUAD uses rounded, normalized RSEM estimates,
so its DE p-values serve only for comparison between the real and synthetic cohorts.

| Cohort | Contrast | Real DE genes | log2FC r | Slope | Relaxed recall | Pathway r |
|---|---|---:|---:|---:|---:|---:|
| Pediatric RISK | Crohn's disease vs control | 6,315 | 0.988 | 0.96 | 97% | 0.951 |
| Pediatric RISK | Ulcerative colitis vs control | 2,041 | 0.931 | 0.91 | 92% | 0.969 |
| Sepsis | SepsisBSI vs No-Sepsis | 2,726 | 0.995 | 0.99 | 96% | 0.972 |
| TCGA-LUAD | KRAS, wild-type vs mutant | 1,046 | 0.904 | 0.93 | 94% | 0.980 |
| TCGA-LUAD | EGFR, wild-type vs mutant | 1,156 | 0.948 | 1.05 | 94% | 0.967 |
| TCGA-LUAD | STK11, wild-type vs mutant | 2,316 | 0.945 | 0.95 | 95% | 0.984 |
| TCGA-LUAD | TP53, wild-type vs mutant | 2,097 | 0.947 | 0.91 | 96% | 0.944 |
| TCGA-LUAD | Deceased vs living | 664 | 0.769 | 0.69 | 84% | 0.935 |

The scorecard requires a slope of 0.8 to 1.25, relaxed recall of at least 80% and pathway
r of at least 0.8 in every eligible contrast. Pediatric RISK and sepsis passed all seven
checks. TCGA-LUAD passed six. For deceased versus living patients, the synthetic cohort
recovered 84% of real DE genes, but the slope of 0.69 indicated smaller effects.

**Privacy.**

| | Pediatric RISK | Sepsis | TCGA-LUAD |
|---|---:|---:|---:|
| DCR 5th-percentile ratio | 1.140 ± 0.013 | 1.024 ± 0.026 | 1.096 ± 0.013 |
| Excess training success, attacker knows age and sex | 0.044 | 0.059 | 0.023 |
| Excess training success, attacker also knows 100 genes | 0.073 | 0.100 | 0.047 |
| Secrets with excess > 0.2 (age and sex / + 100 genes) | 0 / 0 | 0 / 0 | 0 / 0 |

The benchmark reports both 5th-percentile (p5) and median distance to closest record (DCR) ratios.
The table above shows the p5 ratio, which compares the fifth percentile of distances from
synthetic samples to real training patients with the fifth percentile of distances between
real training patients and their nearest neighbors (median ratios are in each release's
`artifacts/metrics.csv`). Attribute inference, run with Anonymeter,
asks whether the synthetic data helps an attacker learn something new about a real training
patient. Excess training success is the attack's success on training patients minus its success
on held-out patients, and the two excess rows report the median of the 10 highest per-secret
means. An attacker who knows only age and sex gains little (0.023 to 0.059); one who also holds
100 genes measured on the patient's own sample gains more (0.047 to 0.100).

## Uses and limitations

The data is meant for noncommercial method development, benchmarking, teaching, pipeline
prototyping, and hypothesis generation. Confirm anything that matters on real data. The data is
not validated for diagnosis, treatment decisions, or clinical or regulatory evidence.

The results above cover only the tested targets, contrasts, gene subsets and classifier.
They do not establish performance on external cohorts. The cohorts are small,
so subgroup estimates can be unstable, and biases in the source studies carry over into the
synthetic data.

The records are synthetic and were generated from public, de-identified data. We measured
disclosure risk with DCR and two attribute-inference attacks. These are empirical tests, not
differential privacy.

The real data comes from GEO ([GSE57945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57945),
[GSE189400](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189400)) and TCGA
([cBioPortal PanCancer Atlas](https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018)).
Its original terms still apply, so please also cite the original studies, listed in each
cohort's `README.md` in the GitHub repo. The TCGA results shown here are in whole or part based
upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga.

## Citation

If you share the data or anything made from it, include this attribution and say what you
changed:

> rna-twin v2.0 © 2026 dbTwin, Inc., CC BY-NC 4.0, https://huggingface.co/datasets/NandaAditya/rna-twin

Please cite the preprint, the benchmark repository and the dataset:

```bibtex
@software{nanda2026rnatwin,
  title  = {rna-twin: synthetic bulk RNA-seq cohorts and benchmark},
  author = {Nanda, Aditya},
  year   = {2026},
  url    = {https://github.com/Nanda-Aditya/rna-twin}
}

@misc{rnatwin2026,
  title     = {rna-twin: synthetic bulk RNA-seq cohorts},
  author    = {Nanda, Aditya},
  publisher = {Hugging Face},
  year      = {2026},
  version   = {v2.0},
  url       = {https://huggingface.co/datasets/NandaAditya/rna-twin}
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

## Changelog

- **v2.0, December 2026:** the latest version of dbTwin. Every cohort was regenerated and every
  benchmark rerun. These CSVs are the exact files the saved metrics in the GitHub repo were
  computed from. Described in the [v2 preprint](https://doi.org/10.21203/rs.3.rs-11732548/v2).
- **v1.0.0, November 3–4, 2026:** first public release, the data behind the
  [v1 preprint](https://doi.org/10.21203/rs.3.rs-11732548/v1). Superseded by v2.0 but still
  available: pass `revision="v1.0.0"` to the code examples above. The matching benchmark code is
  GitHub tag [`v1-archive`](https://github.com/Nanda-Aditya/rna-twin/tree/v1-archive).

The code examples above pin `revision="v2.0"`, so they keep loading this version after later
releases.

## License and Data Use Agreement

Version 1.0, October 30, 2026

This agreement is between you and dbTwin, Inc. It covers the synthetic CSVs in the Hugging Face
dataset `NandaAditya/rna-twin`, both the full cohorts and the training-fold datasets. You accept
it by clicking **Agree and access** on the dataset page.

The synthetic data is © 2026 dbTwin, Inc. and licensed under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The full text is in the
`LICENSE` file. The terms below are in addition to that license. They don't change it, and
they don't take away any rights it gives you.

1. Use the data only for noncommercial purposes, as CC BY-NC 4.0 defines them, unless dbTwin
   has given you a commercial license.
2. Don't try to reconstruct dbTwin's generation method, or use the data to train a model meant
   to imitate it, without our written permission. Training other models, benchmarking,
   comparing generators, running privacy tests, and publishing your results, good or bad, are
   all fine.
3. The data is provided as is, without warranties of any kind. It isn't validated for
   diagnosis, treatment, or other clinical decisions.
4. We may revoke your Hugging Face access if you break these terms.
5. If we update this agreement, the new version applies only to access granted after the
   update.

Hugging Face shares your account details and form answers with dbTwin. We use them to manage
access and to understand how the data is used, and we keep them only as long as we need them
for that. We'll email you about new releases only if you chose Yes on the form. To see,
correct, or delete your information, or to change that choice, email aditya@dbtwin.ai.

Questions and commercial licensing: aditya@dbtwin.ai.
