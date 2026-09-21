"""CRC-restricted patient-level reanalysis; no new cohort or prediction claim."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from scipy import stats
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


from workflow_paths import ROOT, CODE_ROOT
TABLES = ROOT / "results/source_tables"
OUT = ROOT / "results/longitudinal"
REPORT = ROOT / "logs/longitudinal"
SEED = 20260908
PERMUTATIONS = 99_999
BOOTSTRAPS = 20_000
FEATURES = {
    "spp1_gene": "SPP1 gene",
    "legacy_apc": "Legacy APC program",
    "spp1_excluded_program": "APOE/LGALS3/TREM2",
    "mhcii_transcription": "MHC-II transcription",
    "endosomal_processing_loading": "Processing/loading",
    "surface_mhcii_heterodimers": "HLA-II heterodimers",
    "costimulation": "Costimulation",
}
MODULES = list(FEATURES)[3:]
INPUTS = [
    TABLES / "gse236581_response_clinical_metadata.csv",
    TABLES / "gse236581_response_patient_stage_features.csv",
    TABLES / "gse236581_antigen_machinery_patient_stage.csv",
    TABLES / "gse236581_antigen_machinery_primary_patient_metrics.csv",
]


def correlation_columns(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Correlate (..., patients, endpoints) with (..., patients)."""
    xc = x - x.mean(axis=-2, keepdims=True)
    yc = y - y.mean(axis=-1, keepdims=True)
    denominator = np.sqrt((xc * xc).sum(axis=-2) * (yc * yc).sum(axis=-1)[..., None])
    result = np.full(denominator.shape, np.nan)
    np.divide((xc * yc[..., None]).sum(axis=-2), denominator, out=result, where=denominator > 0)
    return result


def rank_effect(x: np.ndarray, y: np.ndarray, covariates: np.ndarray | None = None) -> np.ndarray:
    xr = stats.rankdata(x, axis=-2, method="average")
    yr = stats.rankdata(y, axis=-1, method="average")
    if covariates is not None:
        projection = np.eye(len(y)) - covariates @ np.linalg.pinv(covariates)
        xr, yr = projection @ xr, projection @ yr
    return correlation_columns(xr, yr)


def bootstrap_indices(rng: np.random.Generator, n: int, count: int,
                      strata: list[np.ndarray] | None = None) -> np.ndarray:
    if strata is None:
        return rng.integers(0, n, size=(count, n))
    indices = np.empty((count, n), dtype=int)
    for positions in strata:
        indices[:, positions] = rng.choice(positions, size=(count, len(positions)))
    return indices


def permutation_indices(rng: np.random.Generator, n: int, count: int,
                        strata: list[np.ndarray] | None = None) -> np.ndarray:
    indices = np.broadcast_to(np.arange(n), (count, n)).copy()
    for positions in strata if strata is not None else [np.arange(n)]:
        order = np.argsort(rng.random((count, len(positions))), axis=1)
        indices[:, positions] = positions[order]
    return indices


def load_patient_frame() -> tuple[pd.DataFrame, pd.DataFrame]:
    clinical, legacy, machinery, supplied_delta = [pd.read_csv(path) for path in INPUTS]
    assert clinical.patient_id.is_unique and len(clinical) == 22
    assert clinical.crc_only.eq(clinical.cancer_type.eq("CRC")).all()
    assert int(clinical.crc_only.sum()) == 20
    assert not legacy.duplicated(["patient_id", "treatment_stage"]).any()
    machinery = machinery.loc[machinery.compartment.eq("eligible_myeloid")].copy()
    assert not machinery.duplicated(["patient_id", "treatment_stage"]).any()
    stage = legacy[["patient_id", "treatment_stage", "n_eligible_myeloid_cells",
                    "target_SPP1", "program_apc_mhcii", "program_spp1_macrophage"]].merge(
        machinery[["patient_id", "treatment_stage", "n_cells", "legacy_program_apc_mhcii"]
                  + ["module_" + name for name in MODULES]],
        on=["patient_id", "treatment_stage"], validate="one_to_one",
    )
    assert len(stage) == 44
    assert stage.n_cells.eq(stage.n_eligible_myeloid_cells).all()
    assert np.allclose(stage.program_apc_mhcii, stage.legacy_program_apc_mhcii, atol=1e-10)
    stage = stage.rename(columns={"target_SPP1": "spp1_gene", "program_apc_mhcii": "legacy_apc",
                                  "program_spp1_macrophage": "spp1_excluded_program",
                                  **{"module_" + name: name for name in MODULES}})
    patients = clinical[["patient_id", "cancer_type", "crc_only", "dmmr",
                         "combination_chemotherapy", "tumor_regression_ratio"]].set_index("patient_id").sort_index()
    pre = stage.loc[stage.treatment_stage.eq("Pre")].set_index("patient_id").reindex(patients.index)
    post = stage.loc[stage.treatment_stage.eq("Post")].set_index("patient_id").reindex(patients.index)
    for name in FEATURES:
        patients["baseline_" + name] = pre[name]
        patients["delta_" + name] = post[name] - pre[name]
    patients["pre_n_cells"] = pre.n_cells
    patients["post_n_cells"] = post.n_cells
    assert patients.notna().all().all()
    assert (patients[["pre_n_cells", "post_n_cells"]] > 0).all().all()
    patients["both_stages_ge20_cells"] = (patients[["pre_n_cells", "post_n_cells"]] >= 20).all(axis=1)
    supplied_delta = supplied_delta.set_index("patient_id").reindex(patients.index)
    assert np.allclose(patients.tumor_regression_ratio, supplied_delta.tumor_regression_ratio)
    for name in MODULES:
        assert np.allclose(patients["delta_" + name], supplied_delta["delta_module_" + name], atol=1e-10)
    patients = patients.reset_index()
    strata = patients.groupby(["crc_only", "dmmr", "combination_chemotherapy"]).size().reset_index(name="n")
    return patients, strata


def analyze_frame(frame: pd.DataFrame, label: str, timing: str, adjusted: bool,
                  seed: int, permutations: int = PERMUTATIONS,
                  bootstraps: int = BOOTSTRAPS) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    x = frame[[timing + "_" + name for name in FEATURES]].to_numpy(float)
    y = frame.tumor_regression_ratio.to_numpy(float)
    n, k = x.shape
    z = np.column_stack([np.ones(n), frame[["dmmr", "combination_chemotherapy"]].to_numpy(float)]) if adjusted else None
    if adjusted:
        assert np.linalg.matrix_rank(z) == z.shape[1]
    strata = None
    if adjusted:
        groups = frame.groupby(["dmmr", "combination_chemotherapy"]).indices
        strata = [np.asarray(positions) for positions in groups.values()]
    observed = rank_effect(x, y, z)
    xr, yr = stats.rankdata(x, axis=0), stats.rankdata(y)
    projection = np.eye(n) if z is None else np.eye(n) - z @ np.linalg.pinv(z)
    xr, yr = projection @ xr, projection @ yr
    rng = np.random.default_rng(seed)
    null = np.empty((permutations, k))
    for start in range(0, permutations, 2048):
        stop = min(start + 2048, permutations)
        indices = permutation_indices(rng, n, stop - start, strata)
        null[start:stop] = correlation_columns(np.broadcast_to(xr, (stop - start, n, k)), yr[indices])
    p = (1 + (np.abs(null) >= np.abs(observed) - 1e-12).sum(axis=0)) / (permutations + 1)
    holm = multipletests(p, method="holm")[1]
    max_null = np.abs(null).max(axis=1)
    max_p = (1 + (max_null[:, None] >= np.abs(observed) - 1e-12).sum(axis=0)) / (permutations + 1)

    indices = bootstrap_indices(np.random.default_rng(seed + 1), n, bootstraps, strata)
    # Ranks must be recomputed after resampling, including repeated patient draws.
    bx, by = stats.rankdata(x[indices], axis=1), stats.rankdata(y[indices], axis=1)
    if adjusted:
        bx = np.einsum("ij,bjk->bik", projection, bx)
        by = by @ projection.T
    boot = correlation_columns(bx, by)
    finite_fraction = np.isfinite(boot).mean(axis=0)
    assert np.all(finite_fraction >= 0.99)
    ci = np.nanquantile(boot, [0.025, 0.975], axis=0)
    loo = np.array([rank_effect(np.delete(x, i, axis=0), np.delete(y, i),
                               None if z is None else np.delete(z, i, axis=0)) for i in range(n)])
    rows = []
    for j, name in enumerate(FEATURES):
        rows.append({"analysis": label, "timing": timing, "feature": name, "n_patients": n,
                     "adjusted": adjusted, "rho": observed[j], "ci_low": ci[0, j], "ci_high": ci[1, j],
                     "permutation_p": p[j], "holm_p_7_endpoints": holm[j], "max_abs_reference_p": max_p[j],
                     "monte_carlo_se": np.sqrt(p[j] * (1 - p[j]) / (permutations + 1)),
                     "loo_min_rho": np.nanmin(loo[:, j]), "loo_max_rho": np.nanmax(loo[:, j]),
                     "loo_sign_fraction": np.mean(np.sign(loo[:, j]) == np.sign(observed[j])),
                     "bootstrap_valid_fraction": finite_fraction[j], "permutations": permutations,
                     "bootstraps": bootstraps,
                     "bootstrap_scope": "conditional_on_stratum_counts" if adjusted else "patient_pairs_reranked",
                     "inference_role": "primary_exploratory_reanalysis" if label == "crc20_delta" else "sensitivity_or_timing_control"})
    results = pd.DataFrame(rows)
    boot_table = pd.DataFrame(boot, columns=list(FEATURES)).assign(analysis=label)
    loo_table = pd.DataFrame(loo, columns=list(FEATURES)).assign(omitted_patient=frame.patient_id.to_numpy(), analysis=label)
    contrasts = []
    if timing == "delta" and label.startswith("crc"):
        names = list(FEATURES)
        comparisons = [
            ("heterodimer_minus_costimulation", "surface_mhcii_heterodimers", "costimulation"),
            ("spp1_decline_minus_program_decline", "spp1_excluded_program", "spp1_gene"),
        ]
        for name, left, right in comparisons:
            a, b = names.index(left), names.index(right)
            difference = boot[:, a] - boot[:, b]
            interval = np.nanquantile(difference, [0.0125, 0.025, 0.975, 0.9875])
            contrasts.append({"analysis": label, "contrast": name, "n_patients": n,
                              "rho_difference": observed[a] - observed[b], "ci95_low": interval[1],
                              "ci95_high": interval[2], "bonferroni_ci97_5_low": interval[0],
                              "bonferroni_ci97_5_high": interval[3],
                              "boundary": "dependent correlation contrast; not causal or functional dissociation"})
    return results, boot_table, loo_table, pd.DataFrame(contrasts)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    patients, strata = load_patient_frame()
    patients.to_csv(OUT / "clinical_patient_frame.tsv", sep="\t", index=False)
    strata.to_csv(OUT / "clinical_strata.tsv", sep="\t", index=False)
    crc = patients.loc[patients.crc_only].reset_index(drop=True)
    covered = crc.loc[crc.both_stages_ge20_cells].reset_index(drop=True)
    assert len(covered) == 16
    frames = [(crc, "crc20_delta", "delta", False), (crc, "crc20_delta_adjusted", "delta", True),
              (patients, "all22_delta_extension", "delta", False), (crc, "crc20_baseline_control", "baseline", False),
              (covered, "crc16_min20_delta", "delta", False), (covered, "crc16_min20_delta_adjusted", "delta", True)]
    associations, contrasts, bootstrap, leave_one = [], [], [], []
    for i, (frame, label, timing, adjusted) in enumerate(frames):
        print("Analyzing", label, "n =", len(frame), flush=True)
        a, b, l, c = analyze_frame(frame, label, timing, adjusted, SEED + i * 100)
        associations.append(a); bootstrap.append(b); leave_one.append(l)
        if not c.empty:
            contrasts.append(c)
    results = pd.concat(associations, ignore_index=True)
    differences = pd.concat(contrasts, ignore_index=True)
    results.to_csv(OUT / "clinical_associations.tsv", sep="\t", index=False)
    differences.to_csv(OUT / "clinical_direct_contrasts.tsv", sep="\t", index=False)
    pd.concat(leave_one, ignore_index=True).to_csv(OUT / "clinical_leave_one_patient_out.tsv", sep="\t", index=False)
    pd.concat(bootstrap, ignore_index=True).to_csv(OUT / "clinical_bootstrap_rhos.tsv.gz", sep="\t", index=False,
                                                compression={"method": "gzip", "mtime": 0})
    manifest = [{"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                 "size_bytes": path.stat().st_size} for path in INPUTS + [Path(__file__)]]
    pd.DataFrame(manifest).to_csv(OUT / "clinical_source_manifest.tsv", sep="\t", index=False)
    summary = {"status": "computed_not_independent_validation", "crc_patients": len(crc),
               "expanded_patients": len(patients), "both_stages_ge20_crc_patients": len(covered),
               "endpoints": len(FEATURES), "seed": SEED,
               "permutations_per_frame": PERMUTATIONS, "bootstraps_per_frame": BOOTSTRAPS,
               "primary_holm_supported": results.loc[results.analysis.eq("crc20_delta") &
                                                      results.holm_p_7_endpoints.le(0.05), "feature"].tolist()}
    (OUT / "clinical_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(results.loc[results.analysis.str.startswith("crc20_delta"),
                      ["analysis", "feature", "rho", "ci_low", "ci_high", "holm_p_7_endpoints"]].to_string(index=False))
    print(differences.to_string(index=False))


if __name__ == "__main__":
    main()
