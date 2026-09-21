from __future__ import annotations

import hashlib

import math

import numpy as np

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external" / "matusiak2024_spatial_mac_map"

H5AD = DATA_DIR / "CODEX_AnnData_combined_expression_and_metadata.h5ad"

REGION_META = DATA_DIR / "tissue_region_meta_data_CODEX_spatial_MAC_Map.csv"

SEED_CLASSIFIER = 2026082801

SEED_BOOTSTRAP = 2026082802

N_BOOTSTRAP = 20_000

SAMPLE_PER_REGION_CLASS = 500

TARGETS = ["SPP1", "HLADR"]

MACRO_ANCHORS = {"CD68_MACs", "CD163_MACs", "FOLR2_MACs", "LYVE1_MACs"}

EPI_ANCHORS = {"Epi", "CA9_Epi"}

FIBRO_ANCHORS = {"FAP_Fibro", "PDGFRb_Fibro", "CD34_Fibro"}

WITHHELD_AUTHOR_LABEL = "SPP1_MACs"

AUTHOR_BROAD_MACRO = MACRO_ANCHORS | {WITHHELD_AUTHOR_LABEL}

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

def exact_signflip_mean(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    n = values.size
    observed = abs(float(np.mean(values)))
    if n <= 20:
        pattern_ids = np.arange(1 << n, dtype=np.uint32)[:, None]
        positions = np.arange(n, dtype=np.uint32)[None, :]
        signs = 1.0 - 2.0 * ((pattern_ids >> positions) & 1).astype(float)
        permuted = np.abs(np.mean(signs * values[None, :], axis=1))
        return float(np.mean(permuted >= observed - 1e-12))
    rng = np.random.default_rng(stable_seed("signflip"))
    exceed = 0
    total = 99_999
    for _ in range(total):
        signs = rng.choice([-1.0, 1.0], size=n)
        exceed += abs(float(np.mean(signs * values))) >= observed - 1e-12
    return float((exceed + 1) / (total + 1))

def infer_patient_effects(
    patient_effects: pd.DataFrame,
    scenario: str,
    effect_scale: str,
) -> dict[str, object]:
    values = patient_effects["patient_effect"].to_numpy(float)
    if values.size == 0 or np.any(~np.isfinite(values)):
        return {
            "scenario": scenario,
            "effect_scale": effect_scale,
            "n_patients": int(values.size),
            "estimate": math.nan,
            "ci95_lower": math.nan,
            "ci95_upper": math.nan,
            "ci90_lower": math.nan,
            "ci90_upper": math.nan,
            "backtransformed_estimate": math.nan,
            "backtransformed_ci95_lower": math.nan,
            "backtransformed_ci95_upper": math.nan,
            "backtransformed_ci90_lower": math.nan,
            "backtransformed_ci90_upper": math.nan,
            "signflip_p": math.nan,
        }
    rng = np.random.default_rng(stable_seed(f"bootstrap:{scenario}"))
    draws = rng.integers(0, values.size, size=(N_BOOTSTRAP, values.size))
    bootstrap = np.mean(values[draws], axis=1)
    ci95 = np.quantile(bootstrap, [0.025, 0.975])
    ci90 = np.quantile(bootstrap, [0.05, 0.95])
    estimate = float(np.mean(values))
    if effect_scale == "fisher_z":
        transform = np.tanh
    else:
        transform = lambda value: value
    return {
        "scenario": scenario,
        "effect_scale": effect_scale,
        "n_patients": int(values.size),
        "estimate": estimate,
        "ci95_lower": float(ci95[0]),
        "ci95_upper": float(ci95[1]),
        "ci90_lower": float(ci90[0]),
        "ci90_upper": float(ci90[1]),
        "backtransformed_estimate": float(transform(estimate)),
        "backtransformed_ci95_lower": float(transform(ci95[0])),
        "backtransformed_ci95_upper": float(transform(ci95[1])),
        "backtransformed_ci90_lower": float(transform(ci90[0])),
        "backtransformed_ci90_upper": float(transform(ci90[1])),
        "signflip_p": exact_signflip_mean(values),
    }
