from __future__ import annotations

import hashlib

import itertools

from scipy import stats

import numpy as np

import pandas as pd

BASE_SEED = 20260828

BOOTSTRAPS = 10_000

PRIMARY_MIN_CELLS = 20

MODULES = {
    "mhcii_transcription": ["CIITA", "RFX5", "RFXANK", "RFXAP"],
    "endosomal_processing_loading": ["CTSS", "IFI30", "CD74", "HLA-DMA", "HLA-DMB"],
    "surface_mhcii_heterodimers": [
        "HLA-DRA",
        "HLA-DRB1",
        "HLA-DPA1",
        "HLA-DPB1",
        "HLA-DQA1",
        "HLA-DQB1",
    ],
    "costimulation": ["CD40", "CD80", "CD86"],
    "checkpoint_counterregulation": ["CD274", "PDCD1LG2"],
}

CORE_MODULES = [
    "mhcii_transcription",
    "endosomal_processing_loading",
    "surface_mhcii_heterodimers",
    "costimulation",
]

PRIMARY_MODULE = "surface_mhcii_heterodimers"

CLAIM_BOUNDARY = (
    "Small observational post-treatment pCR association in dMMR/MSI-H CRC; targeted external "
    "mechanistic decomposition, not a pristine result-blind replication, response classifier, "
    "within-patient treatment effect, causal mechanism, pMMR/MSS generalization, surface protein, "
    "peptide loading, antigen-specific T-cell activation or SPP1-mediated regulation."
)

def stable_seed(*parts: object) -> int:
    key = "|".join([str(BASE_SEED), *map(str, parts)])
    return int.from_bytes(hashlib.sha256(key.encode("utf-8")).digest()[:8], "little")

def rank_z(values: np.ndarray) -> np.ndarray:
    ranks = stats.rankdata(np.asarray(values, dtype=float), method="average")
    scale = float(np.std(ranks, ddof=0))
    if scale == 0:
        return np.full(len(ranks), np.nan)
    return (ranks - np.mean(ranks)) / scale

def cliff_delta(case: np.ndarray, control: np.ndarray) -> float:
    if not len(case) or not len(control):
        return np.nan
    return float(np.sign(case[:, None] - control[None, :]).mean())

def response_effect(values: np.ndarray, response: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    response = np.asarray(response, dtype=int)
    return cliff_delta(values[response == 1], values[response == 0])

def stratified_effect(
    values: np.ndarray, response: np.ndarray, strata: np.ndarray
) -> float:
    numerator = 0.0
    denominator = 0
    for group in pd.unique(strata):
        in_group = strata == group
        case = values[in_group & (response == 1)]
        control = values[in_group & (response == 0)]
        if not len(case) or not len(control):
            continue
        signs = np.sign(case[:, None] - control[None, :])
        numerator += float(signs.sum())
        denominator += int(signs.size)
    return numerator / denominator if denominator else np.nan

def enumerate_non_pcr_masks(
    response: np.ndarray, strata: np.ndarray | None = None
) -> list[np.ndarray]:
    response = np.asarray(response, dtype=int)
    if strata is None:
        masks = []
        for indices in itertools.combinations(
            range(len(response)), int((response == 0).sum())
        ):
            mask = np.zeros(len(response), dtype=bool)
            mask[list(indices)] = True
            masks.append(mask)
        return masks

    group_options: list[list[tuple[int, ...]]] = []
    for group in pd.unique(strata):
        indices = np.flatnonzero(strata == group)
        n_non = int(((response == 0) & (strata == group)).sum())
        group_options.append(list(itertools.combinations(indices, n_non)))
    masks = []
    for selected in itertools.product(*group_options):
        mask = np.zeros(len(response), dtype=bool)
        for indices in selected:
            mask[list(indices)] = True
        masks.append(mask)
    return masks

def permutation_effects(
    values: np.ndarray,
    response: np.ndarray,
    strata: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(values, dtype=float)
    if matrix.ndim == 1:
        matrix = matrix[:, None]
    masks = enumerate_non_pcr_masks(response, strata=strata)
    output = np.empty((len(masks), matrix.shape[1]), dtype=float)
    for row_index, non_mask in enumerate(masks):
        permuted_response = (~non_mask).astype(int)
        for column in range(matrix.shape[1]):
            if strata is None:
                output[row_index, column] = response_effect(
                    matrix[:, column], permuted_response
                )
            else:
                output[row_index, column] = stratified_effect(
                    matrix[:, column], permuted_response, strata
                )
    return output, np.vstack(masks)

def exact_p_values(permuted: np.ndarray, observed: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    tolerance = 1e-12
    one_sided = np.mean(permuted >= observed[None, :] - tolerance, axis=0)
    two_sided = np.mean(
        np.abs(permuted) >= np.abs(observed)[None, :] - tolerance, axis=0
    )
    return one_sided, two_sided

def bootstrap_effect(
    values: np.ndarray, response: np.ndarray, label: str
) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    case = values[response == 1]
    control = values[response == 0]
    rng = np.random.default_rng(stable_seed("bootstrap", label))
    case_index = rng.integers(0, len(case), size=(BOOTSTRAPS, len(case)))
    control_index = rng.integers(0, len(control), size=(BOOTSTRAPS, len(control)))
    case_draw = case[case_index]
    control_draw = control[control_index]
    cliff = np.sign(case_draw[:, :, None] - control_draw[:, None, :]).mean(
        axis=(1, 2)
    )
    median_difference = np.median(case_draw, axis=1) - np.median(control_draw, axis=1)
    return cliff, median_difference

def loo_non_pcr(values: np.ndarray, response: np.ndarray) -> np.ndarray:
    output = []
    for omit in np.flatnonzero(response == 0):
        keep = np.arange(len(response)) != omit
        output.append(response_effect(values[keep], response[keep]))
    return np.asarray(output, dtype=float)

def select_analysis_set(
    data: pd.DataFrame,
    scenario: str,
    minimum_cells: int,
    regimen: str | None = None,
) -> pd.DataFrame:
    selected = data[
        data["sampling_stage"].eq("post_treatment_tumor")
        & data["qc_scenario"].eq(scenario)
        & data["n_myeloid_cells"].ge(minimum_cells)
    ].copy()
    if regimen is not None:
        selected = selected[selected["regimen_class"].eq(regimen)]
    return selected.drop_duplicates("patient_id").sort_values("patient_id")

def build_primary_data(data: pd.DataFrame) -> pd.DataFrame:
    primary = select_analysis_set(data, "primary_robust_mito", PRIMARY_MIN_CELLS)
    if len(primary) != 13 or primary["pcr"].value_counts().to_dict() != {1: 9, 0: 4}:
        raise ValueError("Primary GSE205506 cohort is not the frozen 13-patient 9/4 set")
    for module, genes in MODULES.items():
        recomputed = primary[[f"gene_{gene}" for gene in genes]].mean(axis=1)
        if not np.allclose(
            recomputed,
            primary[f"module_{module}"],
            rtol=0,
            atol=1e-12,
        ):
            raise ValueError(f"Module reconstruction mismatch: {module}")
    return primary

def core_analysis(
    primary: pd.DataFrame,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
]:
    response = primary["pcr"].to_numpy(dtype=int)
    raw = primary[[f"module_{module}" for module in CORE_MODULES]].to_numpy(dtype=float)
    observed = np.asarray(
        [response_effect(raw[:, index], response) for index in range(raw.shape[1])]
    )
    permuted, masks = permutation_effects(raw, response)
    one_sided, two_sided = exact_p_values(permuted, observed)
    max_abs = np.max(np.abs(permuted), axis=1)
    max_t = np.asarray(
        [np.mean(max_abs >= abs(value) - 1e-12) for value in observed]
    )

    rows = []
    bootstrap_columns: dict[str, np.ndarray] = {}
    for index, module in enumerate(CORE_MODULES):
        values = raw[:, index]
        cliff_boot, median_boot = bootstrap_effect(values, response, module)
        cliff_interval = np.quantile(cliff_boot, [0.025, 0.975])
        median_interval = np.quantile(median_boot, [0.025, 0.975])
        loo = loo_non_pcr(values, response)
        pcr_values = values[response == 1]
        non_values = values[response == 0]
        rows.append(
            {
                "feature_type": "core_module",
                "feature": module,
                "n_patients": len(primary),
                "n_pcr": int((response == 1).sum()),
                "n_non_pcr": int((response == 0).sum()),
                "pcr_median": float(np.median(pcr_values)),
                "non_pcr_median": float(np.median(non_values)),
                "median_pcr_minus_non_pcr": float(
                    np.median(pcr_values) - np.median(non_values)
                ),
                "median_difference_ci_low": float(median_interval[0]),
                "median_difference_ci_high": float(median_interval[1]),
                "oriented_cliff_delta": observed[index],
                "cliff_ci_low": float(cliff_interval[0]),
                "cliff_ci_high": float(cliff_interval[1]),
                "exact_p_one_sided": one_sided[index],
                "exact_p_two_sided": two_sided[index],
                "westfall_young_max_abs_fwer": max_t[index],
                "n_exact_label_allocations": len(permuted),
                "loo_non_pcr_positive_fraction": float(np.mean(loo > 0)),
                "loo_non_pcr_min_effect": float(np.min(loo)),
                "loo_non_pcr_max_effect": float(np.max(loo)),
                "claim_boundary": CLAIM_BOUNDARY,
            }
        )
        bootstrap_columns[f"cliff_{module}"] = cliff_boot
        bootstrap_columns[f"median_difference_{module}"] = median_boot

    standardized = np.column_stack([rank_z(raw[:, index]) for index in range(raw.shape[1])])
    common_score = np.sum(standardized, axis=1) / 2.0
    surface_index = CORE_MODULES.index(PRIMARY_MODULE)
    other_indices = [i for i in range(len(CORE_MODULES)) if i != surface_index]
    localization = standardized[:, surface_index] - np.mean(
        standardized[:, other_indices], axis=1
    )
    derived_rows = []
    derived_permutations: dict[str, np.ndarray] = {}
    for name, values in [
        ("common_chain_rank_score", common_score),
        ("surface_vs_other_localization", localization),
    ]:
        effect = response_effect(values, response)
        permutation, _ = permutation_effects(values, response)
        p_one, p_two = exact_p_values(permutation, np.asarray([effect]))
        cliff_boot, median_boot = bootstrap_effect(values, response, name)
        interval = np.quantile(cliff_boot, [0.025, 0.975])
        median_interval = np.quantile(median_boot, [0.025, 0.975])
        loo = loo_non_pcr(values, response)
        derived_rows.append(
            {
                "feature_type": "derived_outcome_independent_score",
                "feature": name,
                "n_patients": len(primary),
                "n_pcr": int((response == 1).sum()),
                "n_non_pcr": int((response == 0).sum()),
                "pcr_median": float(np.median(values[response == 1])),
                "non_pcr_median": float(np.median(values[response == 0])),
                "median_pcr_minus_non_pcr": float(
                    np.median(values[response == 1])
                    - np.median(values[response == 0])
                ),
                "median_difference_ci_low": float(median_interval[0]),
                "median_difference_ci_high": float(median_interval[1]),
                "oriented_cliff_delta": effect,
                "cliff_ci_low": float(interval[0]),
                "cliff_ci_high": float(interval[1]),
                "exact_p_one_sided": float(p_one[0]),
                "exact_p_two_sided": float(p_two[0]),
                "westfall_young_max_abs_fwer": np.nan,
                "n_exact_label_allocations": len(permutation),
                "loo_non_pcr_positive_fraction": float(np.mean(loo > 0)),
                "loo_non_pcr_min_effect": float(np.min(loo)),
                "loo_non_pcr_max_effect": float(np.max(loo)),
                "claim_boundary": CLAIM_BOUNDARY,
            }
        )
        bootstrap_columns[f"cliff_{name}"] = cliff_boot
        bootstrap_columns[f"median_difference_{name}"] = median_boot
        derived_permutations[name] = permutation[:, 0]

    association = pd.concat(
        [pd.DataFrame(rows), pd.DataFrame(derived_rows)], ignore_index=True
    )
    bootstrap = pd.DataFrame(
        {"bootstrap_replicate": np.arange(1, BOOTSTRAPS + 1), **bootstrap_columns}
    )
    permutation = pd.DataFrame(
        {
            "allocation": np.arange(1, len(permuted) + 1),
            **{
                f"cliff_{module}": permuted[:, index]
                for index, module in enumerate(CORE_MODULES)
            },
            "max_abs_core_module_cliff": max_abs,
            "min_core_module_cliff": np.min(permuted, axis=1),
            "cliff_common_chain_rank_score": derived_permutations[
                "common_chain_rank_score"
            ],
            "cliff_surface_vs_other_localization": derived_permutations[
                "surface_vs_other_localization"
            ],
        }
    )
    for index in range(masks.shape[1]):
        permutation[f"non_pcr_position_{index + 1}"] = masks[:, index].astype(int)

    observed_min = float(np.min(observed))
    minimum_p = float(
        np.mean(np.min(permuted, axis=1) >= observed_min - 1e-12)
    )

    pair_rows = []
    pair_bootstrap_values = []
    rng = np.random.default_rng(stable_seed("coherence", "bootstrap"))
    bootstrap_index = rng.integers(0, len(primary), size=(BOOTSTRAPS, len(primary)))
    for left_index, right_index in itertools.combinations(range(len(CORE_MODULES)), 2):
        left = CORE_MODULES[left_index]
        right = CORE_MODULES[right_index]
        rho = float(stats.spearmanr(raw[:, left_index], raw[:, right_index]).statistic)
        boot_values = np.asarray(
            [
                stats.spearmanr(
                    raw[index, left_index], raw[index, right_index]
                ).statistic
                for index in bootstrap_index
            ],
            dtype=float,
        )
        pair_bootstrap_values.append(boot_values)
        pair_rows.append(
            {
                "module_left": left,
                "module_right": right,
                "spearman_rho": rho,
                "claim_boundary": "Outcome-independent module coherence in 13 patient pseudobulks.",
            }
        )
    pair_matrix = np.column_stack(pair_bootstrap_values)
    median_pairwise = float(np.median([row["spearman_rho"] for row in pair_rows]))
    bootstrap_median_pairwise = np.nanmedian(pair_matrix, axis=1)
    coherence_interval = np.quantile(
        bootstrap_median_pairwise[np.isfinite(bootstrap_median_pairwise)],
        [0.025, 0.975],
    )

    _, singular_values, vt = np.linalg.svd(standardized, full_matrices=False)
    loadings = vt[0].copy()
    if np.sum(loadings) < 0:
        loadings *= -1
    pc1_variance = float(singular_values[0] ** 2 / np.sum(singular_values**2))
    pca = pd.DataFrame(
        {
            "module": CORE_MODULES,
            "oriented_pc1_loading": loadings,
            "pc1_variance_explained": pc1_variance,
        }
    )
    coherence = pd.DataFrame(pair_rows)
    coherence_bootstrap = pd.DataFrame(
        {
            "bootstrap_replicate": np.arange(1, BOOTSTRAPS + 1),
            "median_pairwise_spearman_rho": bootstrap_median_pairwise,
        }
    )
    extras: dict[str, object] = {
        "standardized": standardized,
        "common_score": common_score,
        "localization": localization,
        "minimum_observed_effect": observed_min,
        "minimum_effect_p_one_sided": minimum_p,
        "median_pairwise_rho": median_pairwise,
        "coherence_ci_low": float(coherence_interval[0]),
        "coherence_ci_high": float(coherence_interval[1]),
        "pc1_variance": pc1_variance,
        "pca_loadings": loadings,
    }
    return association, bootstrap, permutation, coherence, coherence_bootstrap, pca, extras
