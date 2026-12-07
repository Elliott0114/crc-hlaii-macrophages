"""Paired PICC tumour expression and pathological regression."""

from itertools import permutations
import re

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import rankdata, spearmanr

from src.clinical.longitudinal import rank_effect

CHAINS = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"]
PRE, POST = "pre_treatment_tumor", "post_treatment_tumor"


def trial_tables(pdf, pages):
    for page in pages:
        (table,) = pdf[page].find_tables().tables
        for row in table.extract():
            yield [re.sub(r"\s+", " ", str(value or "")).strip() for value in row]


def paired_pathology(inputs):
    import pymupdf

    with pymupdf.open(inputs / "picc_phase2_supp2.pdf") as pdf:
        participants = {int(row[0]): row for row in trial_tables(pdf, range(3, 6)) if row[0].isdigit()}
        lesions = {}
        for row in trial_tables(pdf, range(6, 9)):
            if row[0].isdigit():
                number = int(row[0])
            elif row[0] or "(ascending colon)" not in row[2]:
                continue
            site = (
                "rectum"
                if "rectum" in row[2]
                else "ascending"
                if "ascending colon" in row[2]
                else "single"
            )
            lesions[number, site] = (row[2], row[7], float(row[8]))
        reviewed = {}
        for row in trial_tables(pdf, range(9, 14)):
            case = re.match(r"^(\d+)\b", row[0])
            if case and row[1] and row[2] == "Pathologist 1":
                site = (
                    "rectum"
                    if "rectal" in row[0].lower()
                    else "ascending"
                    if "colon" in row[0].lower()
                    else "single"
                )
                reviewed[int(case[1]), site] = float(row[1])
        if (
            len(participants) != 34
            or len(lesions) != 36
            or {k: v[2] for k, v in lesions.items()} != reviewed
        ):
            raise ValueError(
                "Pathology tables disagree on lesion identity or residual tumour percentage"
            )

    rows = []
    book = load_workbook(inputs / "picc_s1.xlsx", read_only=True, data_only=True)
    try:
        regimen = None
        for r in list(book.active.values)[3:]:
            if not re.fullmatch(r"P[0-9]+", str(r[1])):
                continue
            if r[0]:
                regimen = "T + C" if "celecoxib" in r[0] else "T"
            if r[8:10] != ("Y", "Y"):
                continue
            patient = int(r[1][1:])
            demo = participants[patient]
            site = r[2].lower().replace(" of colon", "")
            lesions_for_person = [
                (label, values) for (person, label), values in lesions.items() if person == patient
            ]
            ((ctnm, stage, residual),) = [
                values for label, values in lesions_for_person if label == "single" or label in site
            ]
            if not all(
                (
                    demo[2][0] == r[6],
                    int(demo[3]) == r[7],
                    regimen == demo[1],
                    site in demo[4].lower(),
                    ctnm.split("-")[0] == r[5].split("-")[0],
                    (r[11] == "pCR") == ("ypT0N0" in stage),
                )
            ):
                raise ValueError("Paired pathology and single-cell records disagree on a linkage field")
            rows.append(
                (
                    r[1],
                    100 - residual,
                    r[11],
                    len(lesions_for_person) == 1,
                    r[3].replace(" ", "") == demo[5].replace(" ", ""),
                )
            )
    finally:
        book.close()
    frame = pd.DataFrame(
        rows, columns=["patient_id", "regression", "response", "single_primary", "matching_mmr"]
    ).set_index("patient_id")
    if len(frame) != 8 or not frame.index.is_unique:
        raise ValueError("Unexpected number of linked tumour pairs")
    return frame


def expression_changes(original, pathology):
    directory = original / "results/source_tables"
    main = pd.read_csv(
        directory / "gse205506_antigen_machinery_sample_features.csv", dtype={"sample_id": str}
    )
    spp1 = pd.read_csv(directory / "gse205506_response_sample_features.csv", dtype={"sample_id": str})
    keys = [
        "patient_id",
        "sample_id",
        "sampling_stage",
        "qc_scenario",
        "n_myeloid_cells",
        "myeloid_library_sum",
        "treatment_response",
    ]
    joined = main.merge(spp1[keys + ["target_SPP1"]], on=keys, validate="one_to_one")
    sample = joined[
        joined.qc_scenario.eq("primary_robust_mito")
        & joined.patient_id.isin(pathology.index)
        & joined.sampling_stage.isin([PRE, POST])
    ].copy()
    if (
        len(sample) != 16
        or not sample.treatment_response.eq(sample.patient_id.map(pathology.response)).all()
    ):
        raise ValueError(
            "Sample stages, libraries or response categories do not match the paired substudy"
        )
    sample["six_chain"] = np.log1p(
        sample[["raw_gene_" + g for g in CHAINS]].div(sample.myeloid_library_sum, axis=0) * 1e6
    ).mean(axis=1)
    np.testing.assert_allclose(
        sample.six_chain, sample.module_surface_mhcii_heterodimers, rtol=0, atol=1e-12
    )
    pre, post = (
        sample[sample.sampling_stage.eq(stage)]
        .set_index("patient_id", verify_integrity=True)
        .sort_index()
        for stage in [PRE, POST]
    )
    if not pre.index.equals(post.index) or set(pre.index) != set(pathology.index):
        raise ValueError("Both tumour stages must map to each substudy participant")
    change = post[["six_chain", "target_SPP1"]] - pre[["six_chain", "target_SPP1"]]
    change = change.rename(columns={"target_SPP1": "SPP1"}).join(pathology)
    change["adequate"] = (pre.n_myeloid_cells >= 20) & (post.n_myeloid_cells >= 20)
    return change


def trial_estimate(sample, gene):
    x, y = sample[gene].to_numpy(), sample.regression.to_numpy()
    n = len(sample)
    observed = spearmanr(x, y).statistic
    # Enumerate the distinct assignments of the observed tied responses.
    assignments = np.asarray(sorted(set(permutations(y))))
    rx = rankdata(x) - rankdata(x).mean()
    ry = rankdata(assignments, axis=1)
    ry -= ry.mean(axis=1, keepdims=True)
    null = (ry @ rx) / np.sqrt((ry * ry).sum(axis=1) * (rx * rx).sum())
    idx = np.random.default_rng(42).integers(n, size=(20_000, n))
    draws = rank_effect(x[idx, None], y[idx]).ravel()
    valid = np.isfinite(draws)
    low, high = np.quantile(draws[valid], [0.025, 0.975])
    return dict(
        n=n,
        distinct_outcomes=len(np.unique(y)),
        rho=observed,
        exact_two_sided_p=np.mean(abs(null) >= abs(observed) - 1e-12),
        unique_permutations=len(null),
        max_attainable_abs_rho=np.abs(null).max(),
        bootstrap_draws=len(draws),
        bootstrap_estimable=valid.sum(),
        boot_unestimable_fraction=1 - valid.mean(),
        conditional_lo=low,
        conditional_hi=high,
        estimable_leave_one_out=sum(
            np.ptp(np.delete(y, i)) > 0 and np.ptp(np.delete(x, i)) > 0 for i in range(n)
        ),
    )


def run(original, inputs, out):
    pairs = expression_changes(original, paired_pathology(inputs))
    covered = pairs[pairs.adequate]
    frames = {
        "all_eight": pairs,
        "at_least20": covered,
        "all_single_primaries": pairs[pairs.single_primary],
        "all_matching_MMR_loss_list": pairs[pairs.matching_mmr],
        "covered_matching_MMR_loss_list": covered[covered.matching_mmr],
    }
    rows = [
        dict(frame=name, endpoint=gene, **trial_estimate(frame, gene))
        for name, frame in frames.items()
        for gene in ("six_chain", "SPP1")
    ]
    pd.DataFrame(rows).to_csv(out / "picc_continuous_regression.csv", index=False)
