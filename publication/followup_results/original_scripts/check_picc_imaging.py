"""Compare the fixed PICC RNA changes with reported maximum-diameter shrinkage.

Run in the project environment. All inputs are read-only; only aggregate results
and input checksums are written beside this script.
"""
import hashlib
import itertools
import json
import platform
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pymupdf
import scipy
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "external_validation"
PDF = SOURCE / "sources/picc_phase2_supp2.pdf"
SHEET = SOURCE / "sources/picc_s1.xlsx"
PAIRED = SOURCE / "work/picc_paired_verified_local.csv"
STAGES = SOURCE / "work/picc_stages_local.csv"
PATHOLOGY = SOURCE / "results/picc_continuous_regression.csv"
CHAIN_GENES = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1"]
SEED, DRAWS = 42, 20000


def published_lesions():
    lesions = []
    patient_number = None
    with pymupdf.open(PDF) as document:
        for page_no in (7, 8, 9):
            tables = document[page_no - 1].find_tables().tables
            assert len(tables) == 1
            for cells in tables[0].extract():
                row = [" ".join((cell or "").split()) for cell in cells]
                if row[0] == "Patient number":
                    assert "Radiological change in maximum tumor diameter" in row[6]
                    assert "Residual viable tumor" in row[8]
                    continue
                if row[0].isdigit():
                    patient_number = int(row[0])
                elif not (row[0] == "" and "(ascending colon)" in row[2]):
                    continue
                assert patient_number is not None and len(row) == 10
                match = re.search(r"\(([^)]+)\)", row[2])
                lesions.append(dict(number=patient_number, site=(match[1].lower() if match else ""),
                                    clinical_tnm=row[2].split("-")[0], baseline=float(row[3]),
                                    after=float(row[5]), imaging=float(row[6]),
                                    viable=float(row[8]), pdf_page=page_no))
    lesions = pd.DataFrame(lesions)
    assert lesions.number.nunique() == 34 and len(lesions) == 36
    assert not lesions.duplicated(["number", "site"]).any()
    assert lesions.baseline.gt(0).all() and lesions.after.ge(0).all()
    lesions["imaging_from_diameters"] = 100 * (1 - lesions.after / lesions.baseline)
    return lesions


def joined_cases():
    paired = pd.read_csv(PAIRED).set_index("patient_id", verify_integrity=True)
    assert len(paired) == 8 and paired.tumour_pair.all() and paired.sex_age_regimen_ctnm_verified.all()
    sheet = openpyxl.load_workbook(SHEET, read_only=True, data_only=True)
    cases = {r[1]: r for r in list(sheet.active.values)[3:]
             if isinstance(r[1], str) and re.fullmatch(r"P\d+", r[1]) and r[8:10] == ("Y", "Y")}
    sheet.close()
    assert set(cases) == set(paired.index)
    lesions = published_lesions()
    for patient, row in paired.iterrows():
        choices = lesions[lesions.number.eq(int(patient[1:]))]
        assert (len(choices) > 1) == bool(row.multiple_primaries)
        if len(choices) > 1:
            site = cases[patient][2].lower().replace(" of colon", "")
            choices = choices[choices.site.map(lambda lesion: bool(lesion) and lesion in site)]
        assert len(choices) == 1
        lesion = choices.iloc[0]
        assert lesion.clinical_tnm == cases[patient][5].split("-")[0]
        assert lesion.viable == row.residual_primary_pct
        paired.loc[patient, "imaging"] = lesion.imaging
        paired.loc[patient, "imaging_from_diameters"] = lesion.imaging_from_diameters

    stage = pd.read_csv(STAGES)
    assert len(stage) == 16 and set(stage.patient_id) == set(paired.index)
    counts = stage[["raw_gene_" + gene for gene in CHAIN_GENES]]
    stage["six_chain_check"] = np.log1p(counts.div(stage.myeloid_library_sum, axis="index") * 1e6).mean(axis=1)
    stage["SPP1_check"] = np.log1p(1e6 * stage.raw_gene_SPP1 / stage.myeloid_library_sum)
    for column in ("six_chain", "SPP1"):
        stages = stage.pivot(index="patient_id", columns="sampling_stage", values=column + "_check").loc[paired.index]
        np.testing.assert_allclose(stages.post_treatment_tumor - stages.pre_treatment_tumor,
                                   paired[column], rtol=0, atol=1e-12)
    cell_counts = stage.pivot(index="patient_id", columns="sampling_stage", values="n_myeloid_cells").loc[paired.index]
    np.testing.assert_array_equal(cell_counts.pre_treatment_tumor, paired.pre_cells)
    np.testing.assert_array_equal(cell_counts.post_treatment_tumor, paired.post_cells)
    return paired, lesions


def cor_stats(x, y):
    n = len(y)
    rho = float(spearmanr(x, y).statistic)
    x_rank = rankdata(x) - (n + 1) / 2
    y_rank = rankdata(y) - (n + 1) / 2
    perms = np.asarray(list(itertools.permutations(y_rank)))
    null = (perms @ x_rank) / (np.linalg.norm(x_rank) * np.linalg.norm(y_rank))
    tail = int(np.count_nonzero(np.abs(null) >= abs(rho) - 1e-12))
    idx = np.random.default_rng(SEED).integers(0, n, size=(DRAWS, n))
    xr = rankdata(x[idx], axis=1) - (n + 1) / 2
    yr = rankdata(y[idx], axis=1) - (n + 1) / 2
    norms = np.linalg.norm(xr, axis=1) * np.linalg.norm(yr, axis=1)
    good = norms > 0
    boot = (xr[good] * yr[good]).sum(axis=1) / norms[good]
    low, high = np.quantile(boot, [0.025, 0.975])
    leave = []
    for i in range(n):
        v, w = np.delete(x, i), np.delete(y, i)
        if len(np.unique(v)) > 1 and len(np.unique(w)) > 1:
            leave.append(spearmanr(v, w).statistic)
    return dict(rho=rho, ci95_low=low, ci95_high=high, exact_two_sided_p=tail/len(null),
                extreme_permutations=tail, total_permutations=len(null),
                n_boot_valid=int(good.sum()), n_boot=DRAWS, n_loo_valid=len(leave),
                loo_min=min(leave), loo_max=max(leave))


def main():
    paired, lesions = joined_cases()
    covered = paired[(paired.pre_cells >= 20) & (paired.post_cells >= 20)]
    assert len(covered) == 6
    frames = {"all_eight": paired, "at_least20": covered,
              "all_single_primaries": paired[~paired.multiple_primaries],
              "all_matching_MMR_loss_list": paired[paired.mmr_loss_identical],
              "covered_matching_MMR_loss_list": covered[covered.mmr_loss_identical]}
    rows = []
    for frame, cells in frames.items():
        for outcome in ("imaging", "imaging_from_diameters", "primary_regression_pct"):
            y = cells[outcome].to_numpy()
            for marker in ("six_chain", "SPP1"):
                rows.append(dict(frame=frame, outcome=outcome, marker=marker, n=len(y),
                                 distinct_outcomes=len(np.unique(y)), minimum_pct=y.min(),
                                 maximum_pct=y.max(), **cor_stats(cells[marker].to_numpy(), y)))
    result = pd.DataFrame(rows)
    prior = pd.read_csv(PATHOLOGY)
    check = result.query("outcome=='primary_regression_pct'").merge(
        prior, left_on=["frame", "marker"], right_on=["frame", "endpoint"],
        validate="one_to_one", suffixes=("", "_old"))
    assert len(check) == len(prior) == 10
    for lhs, rhs in [("rho", "rho_old"), ("exact_two_sided_p", "exact_two_sided_p_old"),
                     ("ci95_low", "conditional_lo"), ("ci95_high", "conditional_hi")]:
        np.testing.assert_allclose(check[lhs], check[rhs], atol=1e-12, rtol=0)
    raw_difference = (lesions.imaging - lesions.imaging_from_diameters).abs()
    paired_difference = (paired.imaging - paired.imaging_from_diameters).abs()
    checksums = {}
    for file in (PDF, SHEET, PAIRED, STAGES, PATHOLOGY, Path(__file__).resolve()):
        with file.open("rb") as handle:
            checksums[str(file.relative_to(HERE.parent))] = hashlib.file_digest(handle, "sha256").hexdigest()
    qc = dict(trial_patients=34, trial_lesions=36, paired_patients=len(paired),
              paired_double_primaries=int(paired.multiple_primaries.sum()), covered_patients=len(covered),
              all_lesions_max_abs_pp=float(raw_difference.max()),
              all_lesions_over_half_pp=int((raw_difference > 0.5 + 1e-9).sum()),
              paired_max_abs_pp=float(paired_difference.max()),
              paired_over_half_pp=int((paired_difference > 0.5 + 1e-9).sum()),
              paired_lesion_assigned_from_substudy=True, stage_counts_reconstructed=16,
              pathology_aggregate_controls=len(check), bootstrap_seed=SEED,
              versions=dict(python=platform.python_version(), numpy=np.__version__,
                            scipy=scipy.__version__, pandas=pd.__version__, pymupdf=pymupdf.VersionBind,
                            openpyxl=openpyxl.__version__), sha256=checksums)
    result.to_csv(HERE / "picc_endpoints.csv", index=False, encoding="utf-8")
    (HERE / "picc_provenance.json").write_text(json.dumps(qc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(result.query("frame in ['all_eight','at_least20'] and outcome != 'imaging_from_diameters'")[
        ["frame","outcome","marker","n","distinct_outcomes","minimum_pct","maximum_pct","rho","ci95_low","ci95_high","exact_two_sided_p","loo_min","loo_max"]].to_string(index=False))


if __name__ == "__main__":
    main()
