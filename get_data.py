"""Prepare the Anonymeter runtime and download the synthetic RNA-seq cohorts.

Run from the repository root: uv run python get_data.py
(uv builds .venv from uv.lock first; .python-version pins Python 3.12.)

  1. Gaussian copula and noise controls (GaussianCopula, deid10, deid40): open Zenodo record
     10.5281/zenodo.24757984, pinned to that version, MD5-checked, no login.
  2. dbTwin: gated Hugging Face dataset, pinned to revision v2.0. You log in and accept the
     data use agreement yourself.

--skip-dbtwin fetches only the open baselines (no Hugging Face account needed);
--skip-baselines fetches only dbTwin. Existing CSVs are never overwritten.
"""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import NamedTemporaryFile
import urllib.request
import webbrowser
import zipfile

# Windows without Developer Mode can't make symlinks; the HF cache still works, so skip the warning.
os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")
from huggingface_hub import HfApi, hf_hub_download, login  # noqa: E402
from huggingface_hub.errors import GatedRepoError, HfHubHTTPError  # noqa: E402

COHORTS = ("pediatric_risk", "sepsis", "tcga_luad")
FOLDS = range(1, 6)
BASELINES = ("GaussianCopula", "deid10", "deid40")

# Open Zenodo record, version 2.0 (concept DOI 10.5281/zenodo.24757983). One zip per cohort,
# paths relative to datasets/. MD5s as published on the record.
ZENODO_RECORD = "24757984"
ZENODO_MD5 = {"pediatric_risk": "9bb056441ce5f74c0ab08236603c43c3",
              "sepsis": "7d9699755161a79305022ee531cbc7e5",
              "tcga_luad": "a8d017b7e661146804703bb64b2702d9"}

HF_REPO = "NandaAditya/rna-twin"
HF_REVISION = "v2.0"

parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
group = parser.add_mutually_exclusive_group()
group.add_argument("--skip-dbtwin", action="store_true",
                   help="only the open Zenodo baselines; no Hugging Face login")
group.add_argument("--skip-baselines", action="store_true", help="only dbTwin from Hugging Face")
args = parser.parse_args()

root = Path(__file__).resolve().parent
datasets = root / "datasets"
subprocess.run([sys.executable, str(root / "scripts/setup_anonymeter.py")], cwd=root, check=True)


def release_files(cohort, model):
    """Synthetic CSVs of one release, relative to datasets/ (as stored in the Zenodo zips)."""
    return [f"{cohort}/{model}/syn_{cohort}.csv",
            *(f"{cohort}/{model}/artifacts/syn_{cohort}_fold_{k}.csv" for k in FOLDS)]


def fetch_baselines():
    """Download each cohort zip that has missing baseline CSVs, check its MD5, extract the missing ones."""
    for cohort in COHORTS:
        expected = [n for m in BASELINES for n in release_files(cohort, m)]
        missing = {n for n in expected if not (datasets / n).is_file()}
        if not missing:
            continue
        url = f"https://zenodo.org/records/{ZENODO_RECORD}/files/{cohort}.zip?download=1"
        print(f"Downloading {cohort}.zip from Zenodo ({len(missing)} missing CSVs)", flush=True)
        request = urllib.request.Request(url, headers={"User-Agent": "rna-twin-get-data/2.0"})
        with NamedTemporaryFile(dir=datasets, prefix="zenodo_", suffix=".zip", delete=False) as staged:
            zip_path = Path(staged.name)
        try:
            md5 = hashlib.md5()
            with urllib.request.urlopen(request, timeout=60) as response, zip_path.open("wb") as out:
                while chunk := response.read(1 << 20):
                    md5.update(chunk)
                    out.write(chunk)
            if md5.hexdigest() != ZENODO_MD5[cohort]:
                raise SystemExit(f"{cohort}.zip failed the MD5 check; rerun get_data.py.")
            with zipfile.ZipFile(zip_path) as archive:
                absent = missing - set(archive.namelist())
                if absent:
                    raise SystemExit(f"{cohort}.zip lacks {sorted(absent)}")
                for name in sorted(missing):  # only the expected names, so no path traversal
                    destination = datasets / name
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    with (archive.open(name) as source,
                          NamedTemporaryFile(dir=destination.parent, prefix="syn_download_",
                                             suffix=".csv", delete=False) as part):
                        shutil.copyfileobj(source, part)
                    Path(part.name).replace(destination)
        except OSError as error:
            raise SystemExit(f"Zenodo download failed: {error}. Rerun get_data.py to resume.") from error
        finally:
            zip_path.unlink(missing_ok=True)
    print("Gaussian copula and noise-control CSVs are present (Zenodo 10.5281/zenodo.24757984).")


def fetch_dbtwin():
    """Download any missing dbTwin CSVs from the gated HF dataset, pinned to HF_REVISION."""
    url = f"https://huggingface.co/datasets/{HF_REPO}"
    missing = []
    for cohort in COHORTS:
        output = datasets / cohort / "dbTwin"
        names = [f"syn_{cohort}.csv", *(f"artifacts/syn_{cohort}_fold_{k}.csv" for k in FOLDS)]
        missing.extend((f"{cohort}/{name}", output / name, output)
                       for name in names if not (output / name).is_file())
    if not missing:
        print("All 18 dbTwin CSVs are already present; no HF download needed.")
        return
    try:
        login()
        api = HfApi()
        try:
            api.auth_check(HF_REPO, repo_type="dataset")
        except GatedRepoError:
            print(f"Read and accept the DUA using the same HF account: {url}")
            webbrowser.open(url)
            try:
                input("After accepting the DUA in your browser, press Enter to continue: ")
            except EOFError:  # no terminal: accept the DUA in the browser, then rerun
                raise SystemExit(f"Accept the DUA at {url}, then rerun get_data.py.") from None
            api.auth_check(HF_REPO, repo_type="dataset")
        revision = api.repo_info(HF_REPO, repo_type="dataset", revision=HF_REVISION).sha
        for filename, destination, output in missing:
            print(f"Downloading {filename}", flush=True)
            cached = hf_hub_download(HF_REPO, filename, repo_type="dataset",
                                     revision=revision, token=True)
            destination.parent.mkdir(parents=True, exist_ok=True)
            with (Path(cached).open("rb") as source,
                  NamedTemporaryFile(dir=output, prefix="syn_download_", suffix=".csv",
                                     delete=False) as staged):
                shutil.copyfileobj(source, staged)
            Path(staged.name).replace(destination)
    except GatedRepoError as error:
        raise SystemExit(
            f"Access is still gated.\n 1. Open {url}, log in, and accept the DUA.\n"
            " 2. Run 'uv run hf auth login' with the same account.\n"
            " 3. Rerun get_data.py."
        ) from error
    except HfHubHTTPError as error:
        raise SystemExit(
            f"HF access/download failed: {error}\nCheck your HF account and token permissions. "
            "If the repository is private, the owner must grant access or release it with gating."
        ) from error
    except OSError as error:
        raise SystemExit(f"Dataset download failed: {error}. Rerun get_data.py to resume.") from error
    print("All 18 dbTwin CSVs are present (HF revision v2.0).")


if not args.skip_baselines:
    fetch_baselines()
if not args.skip_dbtwin:
    fetch_dbtwin()

print("Ready. Run the benchmark with: uv run python scripts/run_pipe.py sepsis --model dbTwin")
if args.skip_dbtwin:
    print("Without dbTwin, pass the baselines explicitly: --model GaussianCopula deid10 deid40")
