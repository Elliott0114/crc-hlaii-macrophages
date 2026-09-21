#!/usr/bin/env python3
"""Independent paired myeloid validation in the locally cached CRC Atlas.

The primary specification excludes every single-cell study already used in the
current SPP1--APC/MHC-II mainline, retains treatment-naive cells, and treats the
patient and source study as the biological replication units.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import optimize, stats


from workflow_paths import ROOT, CODE_ROOT
ATLAS = ROOT / 'data/atlas/crc_atlas_core_czi.h5ad'
TABLE_DIR = ROOT / "results/source_tables"
TABLE_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = ["CSF1R", "MMP9", "S100A9", "CXCL8", "SPP1", "PADI4", "ARG1", "CXCR2"]
PROGRAMS = {
    "apc_mhcii": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"],
    "neutrophil_globally_target_free": ["S100A8", "FCGR3B", "CSF3R", "MPO", "ELANE", "PRTN3"],
    "spp1_macrophage_without_spp1": ["MMP9", "LGALS3", "TREM2", "APOE"],
}
MYELOID_TYPES = ["Monocyte", "Macrophage", "Dendritic cell"]
EXCLUDED_MAINLINE_STUDIES = {
    "Lee_2020_Nat_Genet": ("GSE132465", "paired tumor-normal single-cell mainline"),
    "Zhang_2020_Cell": ("GSE146771", "paired tumor-normal single-cell mainline"),
    "Khaliq_2022_Genome_Biol": ("GSE200997", "paired tumor-normal single-cell mainline"),
    "Chen_2024_Cancer_Cell": ("GSE236581", "anti-PD-1 response mainline"),
    "Li_2023_Cancer_Cell": ("GSE205506", "independent pCR-direction mainline"),
    "Wang_2023_Sci_Adv": ("GSE225857", "spatial mainline"),
}
PRIMARY_SPEC = "external_naive_all_myeloid_min20"
SPECS = [
    dict(name=PRIMARY_SPEC, exclude_overlap=True, naive_only=True, cell_types=MYELOID_TYPES, min_cells=20),
    dict(name="external_all_treatment_all_myeloid_min20", exclude_overlap=True, naive_only=False, cell_types=MYELOID_TYPES, min_cells=20),
    dict(name="external_naive_macrophage_min20", exclude_overlap=True, naive_only=True, cell_types=["Macrophage"], min_cells=20),
    dict(name="external_naive_all_myeloid_min50", exclude_overlap=True, naive_only=True, cell_types=MYELOID_TYPES, min_cells=50),
    dict(name="external_naive_all_myeloid_min100", exclude_overlap=True, naive_only=True, cell_types=MYELOID_TYPES, min_cells=100),
    dict(name="all_atlas_naive_all_myeloid_min20", exclude_overlap=False, naive_only=True, cell_types=MYELOID_TYPES, min_cells=20),
]
BOOTSTRAP_ITERATIONS = 10_000
BASE_SEED = 20260714


def decode(values: np.ndarray) -> list[str]:
    return [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in values]


def read_categorical(handle: h5py.File, path: str) -> pd.Categorical:
    group = handle[path]
    categories = decode(group["categories"][:])
    codes = group["codes"][:].astype(np.int64, copy=False)
    return pd.Categorical.from_codes(codes, categories=categories)


def stable_seed(*parts: str) -> int:
    digest = hashlib.sha256("|".join(parts).encode("utf-8")).digest()
    return (BASE_SEED + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def make_windows(rows: np.ndarray, max_gap: int = 5, max_span: int = 500) -> list[tuple[int, int]]:
    if not len(rows):
        return []
    windows: list[tuple[int, int]] = []
    start = previous = int(rows[0])
    for value in rows[1:]:
        row = int(value)
        if row - previous <= max_gap + 1 and row - start + 1 <= max_span:
            previous = row
        else:
            windows.append((start, previous))
            start = previous = row
    windows.append((start, previous))
    return windows


def bh_adjust(values: pd.Series) -> pd.Series:
    output = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.notna()
    if not valid.any():
        return output
    p = values.loc[valid].to_numpy(float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = np.minimum.accumulate((ranked * len(ranked) / np.arange(1, len(ranked) + 1))[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.minimum(adjusted, 1.0)
    output.loc[valid] = restored
    return output


def exact_study_signflip_p(estimates: np.ndarray) -> float:
    estimates = estimates[np.isfinite(estimates)]
    if not len(estimates):
        return math.nan
    observed = abs(float(np.mean(estimates)))
    if len(estimates) <= 16:
        signs = np.asarray(list(itertools.product((-1.0, 1.0), repeat=len(estimates))))
        null = np.mean(signs * estimates, axis=1)
        return float(np.mean(np.abs(null) >= observed - 1e-15))
    rng = np.random.default_rng(stable_seed("signflip", str(len(estimates))))
    signs = rng.choice((-1.0, 1.0), size=(100_000, len(estimates)))
    null = np.mean(signs * estimates, axis=1)
    return float((np.sum(np.abs(null) >= observed - 1e-15) + 1) / (len(null) + 1))


def hierarchical_bootstrap_ci(group: pd.DataFrame, seed: int) -> tuple[float, float]:
    by_study = [x["delta"].to_numpy(float) for _, x in group.groupby("study", sort=True)]
    k = len(by_study)
    rng = np.random.default_rng(seed)
    selected_studies = rng.integers(0, k, size=(BOOTSTRAP_ITERATIONS, k))
    sampled = np.empty_like(selected_studies, dtype=float)
    for position in range(k):
        for study_i, values in enumerate(by_study):
            rows = np.flatnonzero(selected_studies[:, position] == study_i)
            if not len(rows):
                continue
            draws = rng.integers(0, len(values), size=(len(rows), len(values)))
            sampled[rows, position] = values[draws].mean(axis=1)
    bootstrap = sampled.mean(axis=1)
    low, high = np.quantile(bootstrap, [0.025, 0.975])
    return float(low), float(high)


def reml_meta(study_rows: pd.DataFrame) -> dict[str, float | int]:
    usable = study_rows.loc[np.isfinite(study_rows["se"]) & (study_rows["se"] > 0)].copy()
    k = len(usable)
    empty = {
        "reml_n_studies": k,
        "reml_estimate": math.nan,
        "reml_ci_low": math.nan,
        "reml_ci_high": math.nan,
        "reml_p": math.nan,
        "prediction_low": math.nan,
        "prediction_high": math.nan,
        "tau2": math.nan,
        "i2_percent": math.nan,
    }
    if k < 2:
        return empty
    y = usable["estimate"].to_numpy(float)
    variance = np.square(usable["se"].to_numpy(float))

    def objective(tau2: float) -> float:
        total_variance = variance + tau2
        weights = 1.0 / total_variance
        mean = np.sum(weights * y) / np.sum(weights)
        return float(
            0.5
            * (
                np.sum(np.log(total_variance))
                + np.log(np.sum(weights))
                + np.sum(weights * np.square(y - mean))
            )
        )

    upper = max(float(np.var(y, ddof=1) * 20), float(np.max(variance) * 20), 1e-6)
    fit = optimize.minimize_scalar(objective, bounds=(0.0, upper), method="bounded")
    tau2 = max(0.0, float(fit.x))
    weights = 1.0 / (variance + tau2)
    estimate = float(np.sum(weights * y) / np.sum(weights))
    residual_q = float(np.sum(weights * np.square(y - estimate)))
    modified_hk = max(1.0, residual_q / (k - 1))
    se = math.sqrt(modified_hk / float(np.sum(weights)))
    critical = float(stats.t.ppf(0.975, df=k - 1))
    ci_low, ci_high = estimate - critical * se, estimate + critical * se
    p = float(2 * stats.t.sf(abs(estimate / se), df=k - 1)) if se > 0 else math.nan
    fixed_weights = 1.0 / variance
    fixed_mean = float(np.sum(fixed_weights * y) / np.sum(fixed_weights))
    q_fixed = float(np.sum(fixed_weights * np.square(y - fixed_mean)))
    i2 = max(0.0, (q_fixed - (k - 1)) / q_fixed * 100) if q_fixed > 0 else 0.0
    if k >= 3:
        prediction_critical = float(stats.t.ppf(0.975, df=k - 2))
        prediction_se = math.sqrt(tau2 + se * se)
        prediction_low = estimate - prediction_critical * prediction_se
        prediction_high = estimate + prediction_critical * prediction_se
    else:
        prediction_low = prediction_high = math.nan
    return {
        "reml_n_studies": k,
        "reml_estimate": estimate,
        "reml_ci_low": ci_low,
        "reml_ci_high": ci_high,
        "reml_p": p,
        "prediction_low": prediction_low,
        "prediction_high": prediction_high,
        "tau2": tau2,
        "i2_percent": i2,
    }


def unique_join(values: pd.Series, limit: int | None = None) -> str:
    unique = sorted({str(x) for x in values.dropna() if str(x) not in {"", "nan", "NA"}})
    if limit is not None and len(unique) > limit:
        return ";".join(unique[:limit]) + f";...(+{len(unique) - limit})"
    return ";".join(unique)




def main() -> None:
    if not ATLAS.exists():
        raise FileNotFoundError(f"CRC Atlas cache is missing: {ATLAS}")

    all_genes = list(dict.fromkeys(TARGETS + [gene for genes in PROGRAMS.values() for gene in genes]))
    with h5py.File(ATLAS, "r") as handle:
        study = read_categorical(handle, "obs/study_id")
        donor = read_categorical(handle, "obs/donor_id")
        sample_type = read_categorical(handle, "obs/sample_type")
        cell_type = read_categorical(handle, "obs/cell_type_middle_crc_atlas")
        treatment = read_categorical(handle, "obs/treatment_status_before_resection")
        n_obs = len(study)

        candidate_mask = np.asarray(sample_type.isin(["tumor", "normal"])) & np.asarray(
            cell_type.isin(MYELOID_TYPES)
        )
        candidate_rows = np.flatnonzero(candidate_mask)
        candidate = pd.DataFrame(
            {
                "study": np.asarray(study[candidate_rows].astype(str)),
                "donor": np.asarray(donor[candidate_rows].astype(str)),
                "sample_type": np.asarray(sample_type[candidate_rows].astype(str)),
            }
        )
        candidate_counts = (
            candidate.groupby(["study", "donor", "sample_type"], observed=True)
            .size()
            .unstack(fill_value=0)
        )
        for tissue_label in ("normal", "tumor"):
            if tissue_label not in candidate_counts:
                candidate_counts[tissue_label] = 0
        eligible_all = candidate_counts.loc[
            (candidate_counts["normal"] >= 20) & (candidate_counts["tumor"] >= 20)
        ].reset_index()
        eligible_index = pd.MultiIndex.from_frame(eligible_all[["study", "donor"]])
        keep_candidate = pd.MultiIndex.from_frame(candidate[["study", "donor"]]).isin(eligible_index)
        selected_rows = candidate_rows[keep_candidate]
        selected = candidate.loc[keep_candidate].reset_index(drop=True)
        selected["cell_type"] = np.asarray(cell_type[selected_rows].astype(str))
        selected["treatment"] = (
            pd.Series(np.asarray(treatment[selected_rows].astype(object)), dtype="object")
            .fillna("missing")
            .astype(str)
            .to_numpy()
        )

        group_keys = pd.MultiIndex.from_frame(
            selected[["study", "donor", "sample_type", "cell_type", "treatment"]]
        )
        group_codes, unique_groups = pd.factorize(group_keys, sort=True)
        group_info = unique_groups.to_frame(index=False)
        group_info.columns = ["study", "donor", "sample_type", "cell_type", "treatment"]
        group_n_cells = np.bincount(group_codes, minlength=len(group_info)).astype(np.int64)

        gene_symbol = pd.Series(read_categorical(handle, "var/GeneSymbol"), dtype="string")
        feature_name = pd.Series(read_categorical(handle, "var/feature_name"), dtype="string")
        var_names = pd.Series(decode(handle["var/var_names"][:]), dtype="string")
        symbols = gene_symbol.fillna(feature_name).fillna(var_names).str.upper()
        var_n_cells = handle["var/n_cells"][:]
        var_map = pd.DataFrame(
            {"gene_index": np.arange(len(symbols)), "symbol": symbols, "atlas_n_cells": var_n_cells}
        ).sort_values(["symbol", "atlas_n_cells", "gene_index"], ascending=[True, False, True])
        var_map = var_map.drop_duplicates("symbol")
        matched = pd.DataFrame({"requested_symbol": all_genes}).merge(
            var_map, left_on="requested_symbol", right_on="symbol", how="left", validate="one_to_one"
        )
        if matched["gene_index"].isna().any():
            missing = ", ".join(matched.loc[matched["gene_index"].isna(), "requested_symbol"])
            raise RuntimeError(f"CRC Atlas lacks required genes: {missing}")
        target_gene_indices = matched["gene_index"].astype(int).to_numpy()

        group_sums = np.zeros((len(group_info), len(all_genes)), dtype=np.float64)
        group_detected = np.zeros((len(group_info), len(all_genes)), dtype=np.int64)
        group_by_row = np.full(n_obs, -1, dtype=np.int32)
        group_by_row[selected_rows] = group_codes.astype(np.int32)
        gene_position = np.full(handle["X"].attrs["shape"][1], -1, dtype=np.int16)
        gene_position[target_gene_indices] = np.arange(len(all_genes), dtype=np.int16)
        indptr = handle["X/indptr"][:].astype(np.int64, copy=False)
        windows = make_windows(selected_rows)
        print(
            f"Aggregating {len(selected_rows):,} cells from {len(eligible_all):,} paired donors "
            f"in {len(windows):,} HDF5 windows.",
            flush=True,
        )
        for window_i, (start, end) in enumerate(windows, start=1):
            pointer_start = int(indptr[start])
            pointer_end = int(indptr[end + 1])
            if pointer_end <= pointer_start:
                continue
            indices = handle["X/indices"][pointer_start:pointer_end].astype(np.int64, copy=False)
            row_counts = np.diff(indptr[start : end + 2])
            rows = np.repeat(np.arange(start, end + 1, dtype=np.int64), row_counts)
            groups = group_by_row[rows]
            positions = gene_position[indices]
            keep = (groups >= 0) & (positions >= 0)
            if keep.any():
                values = handle["X/data"][pointer_start:pointer_end]
                np.add.at(group_sums, (groups[keep], positions[keep]), values[keep])
                np.add.at(group_detected, (groups[keep], positions[keep]), values[keep] > 0)
            if window_i % 500 == 0 or window_i == len(windows):
                print(f"  windows complete: {window_i:,}/{len(windows):,}", flush=True)

        provenance_fields = {
            "dataset": read_categorical(handle, "obs/dataset"),
            "study_doi": read_categorical(handle, "obs/study_doi"),
            "study_pmid": read_categorical(handle, "obs/study_pmid"),
            "bioproject": read_categorical(handle, "obs/NCBI_BioProject_accession"),
            "geo_sample": read_categorical(handle, "obs/GEO_sample_accession"),
        }

    gene_to_position = {gene: i for i, gene in enumerate(all_genes)}
    feature_definitions: list[tuple[str, str, list[int], str]] = []
    for gene in TARGETS:
        feature_definitions.append(("target", gene, [gene_to_position[gene]], gene))
    for program, genes in PROGRAMS.items():
        feature_definitions.append(
            ("program", program, [gene_to_position[gene] for gene in genes], ";".join(genes))
        )

    all_group_metrics: list[pd.DataFrame] = []
    all_patient_deltas: list[pd.DataFrame] = []
    spec_diagnostics: list[dict[str, object]] = []
    for spec in SPECS:
        mask = group_info["cell_type"].isin(spec["cell_types"])
        if spec["naive_only"]:
            mask &= group_info["treatment"].eq("naive")
        if spec["exclude_overlap"]:
            mask &= ~group_info["study"].isin(EXCLUDED_MAINLINE_STUDIES)
        selected_group_rows = np.flatnonzero(mask.to_numpy())
        filtered_info = group_info.iloc[selected_group_rows]
        tissue_keys = pd.MultiIndex.from_frame(filtered_info[["study", "donor", "sample_type"]])
        tissue_codes, unique_tissues = pd.factorize(tissue_keys, sort=True)
        tissue_info = unique_tissues.to_frame(index=False)
        tissue_info.columns = ["study", "donor", "sample_type"]
        tissue_n = np.bincount(
            tissue_codes, weights=group_n_cells[selected_group_rows], minlength=len(tissue_info)
        ).astype(np.int64)
        tissue_sums = np.zeros((len(tissue_info), len(all_genes)), dtype=float)
        tissue_detected = np.zeros((len(tissue_info), len(all_genes)), dtype=np.int64)
        np.add.at(tissue_sums, tissue_codes, group_sums[selected_group_rows])
        np.add.at(tissue_detected, tissue_codes, group_detected[selected_group_rows])
        tissue_info["n_cells"] = tissue_n
        cell_pivot = tissue_info.pivot(
            index=["study", "donor"], columns="sample_type", values="n_cells"
        ).fillna(0)
        for tissue_label in ("normal", "tumor"):
            if tissue_label not in cell_pivot:
                cell_pivot[tissue_label] = 0
        eligible_pairs = cell_pivot.loc[
            (cell_pivot["normal"] >= spec["min_cells"])
            & (cell_pivot["tumor"] >= spec["min_cells"])
        ].index
        complete = pd.MultiIndex.from_frame(tissue_info[["study", "donor"]]).isin(eligible_pairs)
        tissue_info = tissue_info.loc[complete].reset_index(drop=True)
        tissue_n = tissue_n[complete]
        tissue_sums = tissue_sums[complete]
        tissue_detected = tissue_detected[complete]
        means = tissue_sums / tissue_n[:, None]
        detections = tissue_detected / tissue_n[:, None]

        metric_rows: list[pd.DataFrame] = []
        for feature_type, feature, positions, members in feature_definitions:
            for metric, values in (
                ("detection", detections[:, positions].mean(axis=1)),
                ("mean_atlas_expression", means[:, positions].mean(axis=1)),
            ):
                frame = tissue_info.copy()
                frame["specification"] = spec["name"]
                frame["feature_type"] = feature_type
                frame["feature"] = feature
                frame["members"] = members
                frame["metric"] = metric
                frame["value"] = values
                metric_rows.append(frame)
        group_metrics = pd.concat(metric_rows, ignore_index=True)
        all_group_metrics.append(group_metrics)
        deltas = group_metrics.pivot(
            index=["specification", "study", "donor", "feature_type", "feature", "members", "metric"],
            columns="sample_type",
            values="value",
        ).reset_index()
        cell_counts = tissue_info.pivot(
            index=["study", "donor"], columns="sample_type", values="n_cells"
        ).reset_index().rename(columns={"normal": "n_cells_normal", "tumor": "n_cells_tumor"})
        deltas = deltas.merge(cell_counts, on=["study", "donor"], how="left", validate="many_to_one")
        deltas["delta"] = deltas["tumor"] - deltas["normal"]
        all_patient_deltas.append(deltas)
        spec_diagnostics.append(
            {
                "specification": spec["name"],
                "exclude_mainline_overlap": spec["exclude_overlap"],
                "naive_only": spec["naive_only"],
                "cell_types": ";".join(spec["cell_types"]),
                "min_cells_per_tissue": spec["min_cells"],
                "n_pairs": len(eligible_pairs),
                "n_studies": len({key[0] for key in eligible_pairs}),
            }
        )

    group_metrics = pd.concat(all_group_metrics, ignore_index=True)
    patient_deltas = pd.concat(all_patient_deltas, ignore_index=True)
    inference_deltas = patient_deltas.loc[patient_deltas["metric"].eq("detection")].copy()

    study_records: list[dict[str, object]] = []
    for keys, rows in inference_deltas.groupby(
        ["specification", "feature_type", "feature", "members", "metric"], sort=True
    ):
        for study_name, study_rows in rows.groupby("study", sort=True):
            values = study_rows["delta"].to_numpy(float)
            n = len(values)
            se = float(np.std(values, ddof=1) / math.sqrt(n)) if n >= 2 else math.nan
            critical = float(stats.t.ppf(0.975, n - 1)) if n >= 2 else math.nan
            estimate = float(np.mean(values))
            study_records.append(
                {
                    "specification": keys[0],
                    "feature_type": keys[1],
                    "feature": keys[2],
                    "members": keys[3],
                    "metric": keys[4],
                    "study": study_name,
                    "n_pairs": n,
                    "estimate": estimate,
                    "se": se,
                    "ci_low": estimate - critical * se if n >= 2 else math.nan,
                    "ci_high": estimate + critical * se if n >= 2 else math.nan,
                }
            )
    study_effects = pd.DataFrame(study_records)

    summary_records: list[dict[str, object]] = []
    for keys, rows in inference_deltas.groupby(
        ["specification", "feature_type", "feature", "members", "metric"], sort=True
    ):
        study_rows = study_effects.loc[
            study_effects["specification"].eq(keys[0])
            & study_effects["feature_type"].eq(keys[1])
            & study_effects["feature"].eq(keys[2])
        ]
        estimates = study_rows["estimate"].to_numpy(float)
        ci_low, ci_high = hierarchical_bootstrap_ci(
            rows, stable_seed(keys[0], keys[1], keys[2], keys[4])
        )
        record: dict[str, object] = {
            "specification": keys[0],
            "feature_type": keys[1],
            "feature": keys[2],
            "members": keys[3],
            "metric": keys[4],
            "n_pairs": rows[["study", "donor"]].drop_duplicates().shape[0],
            "n_studies": len(study_rows),
            "equal_study_estimate": float(np.mean(estimates)),
            "hierarchical_bootstrap_ci_low": ci_low,
            "hierarchical_bootstrap_ci_high": ci_high,
            "exact_study_signflip_p": exact_study_signflip_p(estimates),
            "n_positive_studies": int(np.sum(estimates > 0)),
            "n_negative_studies": int(np.sum(estimates < 0)),
            "n_zero_studies": int(np.sum(estimates == 0)),
        }
        record.update(reml_meta(study_rows))
        summary_records.append(record)
    meta_summary = pd.DataFrame(summary_records)
    meta_summary["family_fdr"] = np.nan
    for _, indices in meta_summary.groupby(
        ["specification", "feature_type", "metric"], sort=False
    ).groups.items():
        meta_summary.loc[indices, "family_fdr"] = bh_adjust(
            meta_summary.loc[indices, "exact_study_signflip_p"]
        )
    meta_summary["direction_concordance"] = meta_summary[
        ["n_positive_studies", "n_negative_studies"]
    ].max(axis=1) / meta_summary["n_studies"]
    meta_summary["replication_status"] = np.where(
        (meta_summary["family_fdr"] < 0.05)
        & (
            (meta_summary["hierarchical_bootstrap_ci_low"] > 0)
            | (meta_summary["hierarchical_bootstrap_ci_high"] < 0)
        )
        & (meta_summary["direction_concordance"] >= 0.70),
        "independently_replicated",
        np.where(
            np.sign(meta_summary["equal_study_estimate"])
            == np.sign(meta_summary["reml_estimate"]),
            "directional_only",
            "inconsistent",
        ),
    )

    primary_study = study_effects.loc[study_effects["specification"].eq(PRIMARY_SPEC)]
    leave_one_records: list[dict[str, object]] = []
    for (feature_type, feature), rows in primary_study.groupby(["feature_type", "feature"], sort=True):
        for omitted in sorted(rows["study"].unique()):
            retained = rows.loc[~rows["study"].eq(omitted), "estimate"].to_numpy(float)
            leave_one_records.append(
                {
                    "feature_type": feature_type,
                    "feature": feature,
                    "omitted_study": omitted,
                    "n_retained_studies": len(retained),
                    "equal_study_estimate": float(np.mean(retained)),
                    "exact_study_signflip_p": exact_study_signflip_p(retained),
                }
            )
    leave_one = pd.DataFrame(leave_one_records)

    primary_pairs = patient_deltas.loc[
        patient_deltas["specification"].eq(PRIMARY_SPEC), ["study", "donor"]
    ].drop_duplicates()
    selected_provenance = selected.copy()
    for name, categorical in provenance_fields.items():
        selected_provenance[name] = pd.Series(
            np.asarray(categorical[selected_rows].astype(object)), dtype="object"
        ).fillna("").astype(str).to_numpy()
    provenance_records: list[dict[str, object]] = []
    all_eligible_counts = eligible_all.groupby("study", observed=True).size()
    primary_counts = primary_pairs.groupby("study", observed=True).size()
    all_eligible_studies = sorted(eligible_all["study"].unique())
    for study_name in all_eligible_studies:
        rows = selected_provenance.loc[selected_provenance["study"].eq(study_name)]
        accession, overlap_role = EXCLUDED_MAINLINE_STUDIES.get(study_name, ("", ""))
        geo_samples = rows.get("geo_sample", pd.Series(dtype=str)).astype(str)
        provenance_records.append(
            {
                "study": study_name,
                "study_doi": unique_join(rows.get("study_doi", pd.Series(dtype=str))),
                "study_pmid": unique_join(rows.get("study_pmid", pd.Series(dtype=str))),
                "bioproject": unique_join(rows.get("bioproject", pd.Series(dtype=str))),
                "atlas_dataset_names": unique_join(rows.get("dataset", pd.Series(dtype=str)), limit=8),
                "n_unique_geo_samples": geo_samples.loc[geo_samples.ne("")].nunique(),
                "n_all_eligible_pairs": int(all_eligible_counts.get(study_name, 0)),
                "n_primary_external_pairs": int(primary_counts.get(study_name, 0)),
                "mainline_overlap_accession": accession,
                "mainline_overlap_role": overlap_role,
                "independence_decision": "exclude_from_external_replication" if accession else "retain_as_external_source",
            }
        )
    provenance = pd.DataFrame(provenance_records)

    diagnostics = pd.DataFrame(spec_diagnostics)
    coverage = matched[
        ["requested_symbol", "symbol", "gene_index", "atlas_n_cells"]
    ].copy()
    coverage["matched"] = coverage["gene_index"].notna()
    primary_diag = diagnostics.loc[diagnostics["specification"].eq(PRIMARY_SPEC)].iloc[0]
    qa = pd.DataFrame(
        [
            ("atlas_cache_present", ATLAS.exists(), str(ATLAS)),
            ("all_required_genes_matched", bool(coverage["matched"].all()), f"{coverage['matched'].sum()}/{len(coverage)}"),
            ("primary_pairs_at_least_70", int(primary_diag["n_pairs"]) >= 70, int(primary_diag["n_pairs"])),
            ("primary_studies_at_least_9", int(primary_diag["n_studies"]) >= 9, int(primary_diag["n_studies"])),
            (
                "primary_excludes_all_mainline_studies",
                not primary_pairs["study"].isin(EXCLUDED_MAINLINE_STUDIES).any(),
                ";".join(sorted(set(primary_pairs["study"]) & set(EXCLUDED_MAINLINE_STUDIES))),
            ),
            (
                "primary_minimum_cell_gate",
                bool(
                    (
                        patient_deltas.loc[patient_deltas["specification"].eq(PRIMARY_SPEC), ["n_cells_normal", "n_cells_tumor"]]
                        >= 20
                    ).all().all()
                ),
                "normal and tumor >=20",
            ),
            ("detection_fraction_bounds", bool(group_metrics.loc[group_metrics["metric"].eq("detection"), "value"].between(0, 1).all()), "[0,1]"),
            ("patient_delta_complete", not patient_deltas[["normal", "tumor", "delta"]].isna().any().any(), "no missing paired values"),
            ("study_level_inference_only", True, "exact sign-flip uses study means; cells receive no P values"),
        ],
        columns=["check", "pass", "value"],
    )

    prefix = TABLE_DIR / "crc_atlas_external_paired"
    coverage.to_csv(f"{prefix}_gene_coverage.csv", index=False)
    provenance.to_csv(f"{prefix}_cohort_provenance.csv", index=False)
    diagnostics.to_csv(f"{prefix}_specification_diagnostics.csv", index=False)
    group_metrics.to_csv(f"{prefix}_group_metrics.csv.gz", index=False, compression="gzip")
    patient_deltas.to_csv(f"{prefix}_patient_deltas.csv.gz", index=False, compression="gzip")
    study_effects.to_csv(f"{prefix}_study_effects.csv", index=False)
    meta_summary.to_csv(f"{prefix}_meta_summary.csv", index=False)
    leave_one.to_csv(f"{prefix}_leave_one_study_out.csv", index=False)
    qa.to_csv(f"{prefix}_qa.csv", index=False)

    if not qa["pass"].all():
        raise RuntimeError("CRC Atlas validation QA failed; inspect crc_atlas_external_paired_qa.csv")
    print(
        f"Completed CRC Atlas external paired validation: {int(primary_diag['n_pairs'])} pairs, "
        f"{int(primary_diag['n_studies'])} studies; QA {qa['pass'].sum()}/{len(qa)}.",
        flush=True,
    )


if __name__ == "__main__":
    main()
