"""Minimal stand-in for synomicsbench's BaseSynthesizer (same interface, no masking or IDs)."""

import logging
from pathlib import Path

import pandas as pd


class BaseSynthesizer:
    def __init__(self, output_path, metadata=None):
        self.output_path = output_path
        Path(output_path).mkdir(parents=True, exist_ok=True)
        self.logger = logging.getLogger(self.__class__.__name__)
        self.model = None
        self.metadata = metadata

    def set_metadata(self, metadata):
        self.metadata = metadata

    def postprocess(
            self, synthetic_data, original_data, data_ids=None, enforce_rounding=True,
            enforce_min_max=True, masking=False):
        """Round numerical columns to the real precision and clip them to the real range."""
        sdf = synthetic_data.copy()
        for col in [c for c, t in self.metadata.items() if t == "numerical" and c in sdf]:
            real = original_data[col].dropna()
            if enforce_rounding:
                digits = 0 if not pd.api.types.is_float_dtype(real) else max(
                    len(s.split(".")[-1]) if "." in s else 0 for s in real.astype(str))
                sdf[col] = sdf[col].round(digits)
            if enforce_min_max:
                sdf[col] = sdf[col].clip(real.min(), real.max())
        return sdf
