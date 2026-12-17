"""Read and write a release's benchmark artifacts (datasets/<cohort>/<model>/artifacts/).

compute_metrics.py writes:
  run.json       settings of the run: splits, target, contrasts, clinical/QI/secret columns, gene
                 counts, class labels
  metrics.csv    every summary metric (section, metric, statistic, value, std, n_splits, class_label)
  de_cond.npz    DE `~ condition`;  de_adj.npz  DE `~ age + sex + condition` (same schema)
  ml.npz         TRTR/TSTR classifiers per fold: AUC, SHAP, active genes, SHAP concordance
  privacy.npz    DCR distances and per-fold ratios; attribute inference per split and per secret
  fidelity.npz   UMAP, co-expression, per-gene statistics, clinical TVD with its noise band
Tables inside an npz are stored column-wise as `<table>__<column>` arrays (strings as unicode,
so files load with allow_pickle=False); `load_table` rebuilds them.
"""

import json

import numpy as np
import pandas as pd

NPZ_FILES = ("de_cond", "de_adj", "ml", "privacy", "fidelity")
SEP = "__"


def _column_array(values):
    """A table column as a pickle-free array: numbers stay numeric, everything else unicode."""
    series = pd.Series(values)
    if series.dtype == bool or pd.api.types.is_numeric_dtype(series):
        return series.to_numpy()
    return series.map(lambda v: "" if v is None or (isinstance(v, float) and np.isnan(v))
                      else str(v)).to_numpy(dtype=str)


def save_npz(path, arrays=None, tables=None):
    """Write `arrays` ({key: array}) and `tables` ({name: DataFrame}) to one compressed npz."""
    out = {key: np.asarray(value) for key, value in (arrays or {}).items()}
    for name, frame in (tables or {}).items():
        out[f"{name}{SEP}columns"] = np.asarray(list(frame.columns), dtype=str)
        for column in frame.columns:
            out[f"{name}{SEP}{column}"] = _column_array(frame[column])
    if any(np.asarray(v).dtype == object for v in out.values()):
        raise TypeError(f"{path}: object arrays would need pickling")
    np.savez_compressed(path, **out)


def load_npz(artifact_dir, name):
    """One artifact npz as a dict of arrays (tables included column-wise)."""
    with np.load(artifact_dir / f"{name}.npz", allow_pickle=False) as data:
        return {key: data[key] for key in data.files}


def load_table(arrays, name):
    """Rebuild table `name` from an npz dict; empty strings in text columns become NaN."""
    frame = pd.DataFrame({column: arrays[f"{name}{SEP}{column}"]
                          for column in arrays[f"{name}{SEP}columns"]})
    for column in frame.columns[frame.dtypes == object]:
        frame[column] = frame[column].replace("", np.nan)
    return frame


def write_run(artifact_dir, run):
    (artifact_dir / "run.json").write_text(json.dumps(run, indent=1), encoding="utf-8")


def load_run(artifact_dir):
    """run.json; `contrasts` as [(column, case, reference)]."""
    run = json.loads((artifact_dir / "run.json").read_text(encoding="utf-8"))
    run["contrasts"] = [tuple(c) for c in run["contrasts"]]
    return run


def load_metrics(artifact_dir):
    return pd.read_csv(artifact_dir / "metrics.csv", keep_default_na=True)


def metric_values(metrics, section):
    """{metric: value} of one metrics.csv section (release-level rows, no class label)."""
    rows = metrics[(metrics["section"] == section) & metrics["class_label"].isna()]
    return rows.set_index("metric")["value"]
