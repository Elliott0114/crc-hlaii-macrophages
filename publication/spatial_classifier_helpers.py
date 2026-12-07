"""Verbatim definitions from the submitted study classifier, script 259."""
import hashlib
import numpy as np
import pandas as pd

SEED_CLASSIFIER = 2026082801

SEED_BOOTSTRAP = 2026082802

SAMPLE_PER_REGION_CLASS = 500

TARGETS = ["SPP1", "HLADR"]

MACRO_ANCHORS = {"CD68_MACs", "CD163_MACs", "FOLR2_MACs", "LYVE1_MACs"}

EPI_ANCHORS = {"Epi", "CA9_Epi"}

FIBRO_ANCHORS = {"FAP_Fibro", "PDGFRb_Fibro", "CD34_Fibro"}

WITHHELD_AUTHOR_LABEL = "SPP1_MACs"

CLASS_ORDER = ["Macrophage", "Epithelial", "Fibroblast", "Other"]

def stable_seed(label: str, base: int = SEED_BOOTSTRAP) -> int:
    digest = hashlib.sha256(label.encode("utf-8")).digest()
    return base ^ int.from_bytes(digest[:4], "little")

def normalize_region(value: object) -> str:
    text = str(value).strip()
    if text.lower().startswith("reg"):
        number = int(float(text[3:]))
    else:
        number = int(float(text))
    return f"reg{number:03d}"

def target_excluded_robust_scale(
    matrix: np.ndarray, regions: np.ndarray, feature_names: list[str]
) -> tuple[np.ndarray, pd.DataFrame]:
    scaled = np.empty_like(matrix, dtype=np.float32)
    diagnostics: list[dict[str, object]] = []
    for region in sorted(np.unique(regions)):
        rows = np.flatnonzero(regions == region)
        block = matrix[rows].astype(np.float64, copy=False)
        median = np.nanmedian(block, axis=0)
        q25, q75 = np.nanquantile(block, [0.25, 0.75], axis=0)
        scale = q75 - q25
        mad = 1.4826 * np.nanmedian(np.abs(block - median), axis=0)
        scale = np.where(scale > 1e-8, scale, mad)
        scale = np.where(scale > 1e-8, scale, 1.0)
        transformed = np.clip((block - median) / scale, -12.0, 12.0)
        scaled[rows] = transformed.astype(np.float32)
        for marker, med, denominator in zip(feature_names, median, scale):
            diagnostics.append(
                {
                    "region": region,
                    "marker": marker,
                    "median": float(med),
                    "robust_scale": float(denominator),
                    "n_cells": int(len(rows)),
                }
            )
    return scaled, pd.DataFrame(diagnostics)

def anchor_class(author_label: str) -> str | None:
    if author_label == WITHHELD_AUTHOR_LABEL:
        return None
    if author_label in MACRO_ANCHORS:
        return "Macrophage"
    if author_label in EPI_ANCHORS:
        return "Epithelial"
    if author_label in FIBRO_ANCHORS:
        return "Fibroblast"
    return "Other"

def balanced_training_indices(
    regions: np.ndarray,
    labels: np.ndarray,
    eligible: np.ndarray,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    selected: list[np.ndarray] = []
    for region in sorted(np.unique(regions[eligible])):
        for class_name in CLASS_ORDER:
            candidates = np.flatnonzero(
                eligible & (regions == region) & (labels == class_name)
            )
            if candidates.size == 0:
                continue
            take = min(SAMPLE_PER_REGION_CLASS, candidates.size)
            selected.append(rng.choice(candidates, size=take, replace=False))
    if not selected:
        raise RuntimeError("No classifier anchors were sampled")
    return np.concatenate(selected)
