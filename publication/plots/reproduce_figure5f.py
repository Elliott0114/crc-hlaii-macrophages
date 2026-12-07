"""Reproduce the two locally matched rows of Fig. 5c from pairs or from their source data."""

import argparse
import gzip
import hashlib
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
KEY = ["patient", "region", "high_cell_row", "low_cell_row"]
COUNTS = {"Matusiak": (14, 181, 0.50605), "Schürch": (30, 180, 0.52035)}
PAIR_FILES = {"Matusiak": "matusiak_pairs.csv", "Schürch": "schurch_pairs.csv"}
checks_rng = np.random.default_rng(5893)


def neighbours(xy, uid, k):
    tree = cKDTree(xy)
    rad = tree.query(xy, k=k + 1)[0][:, -1]
    ans = []
    for i, other in enumerate(tree.query_ball_point(xy, rad + 1e-7)):
        j = np.asarray([w for w in other if w != i])
        dist = ((xy[j] - xy[i]) ** 2).sum(axis=1)
        ans.append(j[np.lexsort((uid[j], dist))[:k]])
    return ans


def joins(mark, edges):
    return np.bincount(mark[edges].sum(axis=1), minlength=3)


def local(xy, ids, strata, mark, t):
    graph = [set() for i in ids]
    for i, nn in enumerate(neighbours(xy, ids, 4)):
        for j in nn:
            graph[i].add(j)
            graph[j].add(i)
    edges = np.array([(i, j) for i, nn in enumerate(graph) for j in nn if i < j])
    orig = joins(mark, edges)
    candidates = []
    supported = []
    weighted = []
    weights = []
    for s in np.unique(strata):
        ind = np.flatnonzero(strata == s)
        high = mark[ind].astype(bool)
        a, b = high.sum(), (~high).sum()
        if min(a, b) < 3:
            continue
        supported.extend(ind)
        weighted.append((t[ind[high]].mean() - t[ind[~high]].mean()) * 100)
        weights.append(2 * a * b / (a + b))
        near = {i: ind[j[0]] for i, j in zip(ind, neighbours(xy[ind], ids[ind], 1))}
        for i, j in near.items():
            if near[j] == i and ids[i] < ids[j]:
                candidates.append((((xy[i] - xy[j]) ** 2).sum(), ids[i], ids[j], i, j))
    eligible = set()
    swapped = []
    blocked = set()
    separated = 0
    for _, _, _, i, j in sorted(candidates):
        if i in blocked or j in blocked:
            continue
        separated += 1
        blocked.update(graph[i] | graph[j] | {i, j})
        fi, fj = graph[i] - {j}, graph[j] - {i}
        if mark[i] == mark[j] or len(fi) != len(fj):
            continue
        if sum(mark[list(fi)]) != sum(mark[list(fj)]):
            continue
        h, l = (i, j) if mark[i] else (j, i)
        swapped.append((h, l))
    for z in range(32):
        changed = mark.copy()
        for i, j in swapped:
            if checks_rng.integers(2):
                changed[i], changed[j] = changed[j], changed[i]
        assert np.array_equal(joins(changed, edges), orig) and np.array_equal(
            np.bincount(strata, weights=changed), np.bincount(strata, weights=mark)
        )
    if not supported:
        return None, []
    ind = np.array(supported)
    hi = mark[ind].astype(bool)
    result = dict(
        high=int(hi.sum()),
        low=int((~hi).sum()),
        unadjusted_pp=100 * (t[ind[hi]].mean() - t[ind[~hi]].mean()),
        conditional_pp=np.average(weighted, weights=weights),
        geometry_candidates=len(candidates),
        separated=separated,
        swappable=len(swapped),
    )
    return result, [(ids[h], ids[l], 100 * (t[h] - t[l])) for h, l in swapped]


def grid(xy):
    span = np.ptp(xy, axis=0)
    g = np.minimum(
        3, np.floor(4 * (xy - xy.min(axis=0)) / np.where(span, span, 1)).astype(int)
    )
    return g[:, 0] * 4 + g[:, 1]


def quartet(h, sel):
    lo, hi = np.quantile(h[sel], [0.25, 0.75])
    return sel & (h >= hi) & (h > lo), sel & (h <= lo) & (h < hi)


def require(value, message):
    if not value:
        raise ValueError(message)


def sha_file(path, compressed=False):
    opener = gzip.open if compressed else open
    with opener(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def public_matusiak(source):
    # The repository supplies the classifier helper. The companion data archive records source checksums.
    if not (ROOT / "rebuild_spatial.py").is_file():
        raise ValueError(
            "Run the public-input refit from the extracted analysis directory."
        )
    import h5py

    sys.path.insert(0, str(ROOT))
    from rebuild_spatial import make_table

    table = make_table(source)
    with h5py.File(
        source / "CODEX_AnnData_combined_expression_and_metadata.h5ad"
    ) as handle:
        obs = handle["obs"]
        categories = obs["__categories"]
        colon = list(categories["sample"][:]).index(b"Colon")
        regions = np.asarray(categories["region_num"][:]).astype(str)[
            obs["region_num"][:]
        ]
        celltypes = np.asarray(categories["cell_type"][:]).astype(str)[
            obs["cell_type"][:]
        ]
        row_ids = np.flatnonzero(
            (obs["sample"][:] == colon) & np.isin(regions, table.region.unique())
        )
        row_ids = row_ids[np.argsort(regions[row_ids], kind="stable")]
        for raw, reconstructed in [
            (regions[row_ids], table.region),
            (celltypes[row_ids], table.author_cell_type),
            (obs["x"][:][row_ids], table.x),
            (obs["y"][:][row_ids], table.y),
        ]:
            np.testing.assert_array_equal(raw, reconstructed)
    table["cell_row"] = row_ids
    # Use the same CSV parser as the recorded spatial fit, including its floating-point conversion.
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "geometry.tsv"
        table.to_csv(path, sep="\t", index=False)
        return pd.read_csv(path, sep="\t")


def original_pairs(table, frozen):
    require(
        len(table) == 307382
        and table.region.nunique() == 21
        and table.patient_id.nunique() == 14
        and table.cell_row.is_unique,
        "Unexpected coverage or duplicate source row IDs.",
    )
    output = []
    supported = anchors = 0
    for (patient, region), cells in table.groupby(["patient_id", "region"], sort=True):
        xy = cells[["x", "y"]].to_numpy()
        sel = cells.patient_crossfit.to_numpy(bool)
        high, low = quartet(cells.HLADR.to_numpy(), sel)
        extreme = high | low
        epithelial = cells.author_cell_type.isin(["Epi", "CA9_Epi"]).to_numpy()
        dist = cKDTree(xy[epithelial]).query(xy)[0]
        bins = np.searchsorted(
            np.quantile(dist[sel], [1 / 3, 2 / 3]), dist, side="right"
        )
        counts, pairs = local(
            xy[extreme],
            cells.cell_row.to_numpy()[extreme],
            (3 * grid(xy) + bins)[extreme],
            high[extreme].astype(int),
            cells.totalT.to_numpy()[extreme],
        )
        anchors += int(extreme.sum())
        if counts is not None:
            supported += int(counts["high"] + counts["low"])
        output.extend(
            (patient, region, hi, lo, difference) for hi, lo, difference in pairs
        )
    expected = (23410, 11722, 9297) if frozen else (23409, 11720, 9296)
    observed = (int(table.patient_crossfit.sum()), anchors, supported)
    print(
        "Classifier-selected, quartile and anatomically supported macrophages:",
        observed,
    )
    require(
        observed == expected,
        f"Observed counts {observed} differ from the recorded input {expected}.",
    )
    return pd.DataFrame(output, columns=KEY + ["difference_pp"])


def independent_pairs(src):
    require(
        sha_file(src)
        == "416cc3926a7a900ce3b22a33be699535ca35ae85fca4585a8ba5dad6d7f3c677",
        "Unexpected Schürch source CSV checksum.",
    )
    m = {
        "HLA-DR - MHC-II:Cyc_5_ch_2": "hla",
        "CD163 - macrophages:Cyc_17_ch_3": "cd163",
        "CD68 - macrophages:Cyc_18_ch_4": "cd68",
        "CD3 - T cells:Cyc_16_ch_4": "cd3",
        "Cytokeratin - epithelia:Cyc_10_ch_2": "ck",
        "X:X": "x",
        "Y:Y": "y",
        "File Name": "core",
        "ClusterName": "cell",
        "patients": "patient",
    }
    d = pd.read_csv(src, usecols=[*m, "CellID"]).rename(columns=m).sort_values("CellID")
    assert (
        len(d.groupby("core")) == 140
        and d.patient.nunique() == 35
        and d.CellID.is_unique
    )
    d = d[
        d.cell.ne("dirt")
        & np.isfinite(d[["x", "y", "hla", "cd163", "cd68", "cd3", "ck"]]).all(axis=1)
    ]
    t_labels = [
        "CD8+ T cells",
        "CD4+ T cells CD45RO+",
        "Tregs",
        "CD4+ T cells",
        "CD3+ T cells",
        "CD4+ T cells GATA3+",
    ]
    rows = []
    pairs = []
    flow = []
    for core, g in d.groupby("core"):
        xy = g[["x", "y"]].to_numpy()
        pid = int(g.patient.iloc[0])
        lab = g.cell.eq("tumor cells").to_numpy()

        def rank(g):
            return g.rank(method="average") / (len(g) + 1)

        sel = (
            (np.maximum(rank(g.cd68), rank(g.cd163)) >= 0.8)
            & (rank(g.ck) < 0.5)
            & (rank(g.cd3) < 0.75)
        ).to_numpy()
        reason = "eligible"
        if sel.sum() < 50:
            reason = "fewer_than_50_macrophages"
        elif not lab.any():
            reason = "no_source_tumor_label"
        else:
            hi, lo = quartet(g.hla.to_numpy(), sel)
            if min(hi.sum(), lo.sum()) < 10:
                reason = "quartile_cell_requirement"
        if reason == "eligible":
            _, inds = cKDTree(xy).query(xy, k=32)
            nn = np.stack([j[j != i][:20] for i, j in enumerate(inds)])
            t = g.cell.isin(t_labels).to_numpy()[nn].mean(axis=1)
            dist = cKDTree(xy[lab]).query(xy)[0]
            bins = np.searchsorted(np.quantile(dist, [1 / 3, 2 / 3]), dist, "right")
            inc = hi | lo
            stat, p = local(
                xy[inc],
                g.CellID.to_numpy()[inc],
                (3 * grid(xy) + bins)[inc],
                hi[inc].astype(int),
                t[inc],
            )
            if stat is None:
                reason = "no_stratum_with_three_high_and_low"
            else:
                rows.append(dict(patient=pid, core=core, **stat))
                pairs.extend(
                    dict(patient=pid, core=core, high=a, low=b, difference_pp=c)
                    for a, b, c in p
                )
        flow.append(dict(patient=pid, core=core, support=reason))
    r = pd.DataFrame(rows)
    p = pd.DataFrame(pairs)

    require(len(r) == 107, "Expected 107 eligible, anatomically supported cores.")
    return p.rename(
        columns={"core": "region", "high": "high_cell_row", "low": "low_cell_row"}
    )[KEY + ["difference_pp"]]


def read_reference(cohort):
    return pd.read_csv(
        ROOT / "figures/figure5f_pairs" / PAIR_FILES[cohort],
        float_precision="round_trip",
    )


def check_members(pairs, reference):
    test = pairs.merge(
        reference,
        on=KEY,
        how="outer",
        validate="one_to_one",
        indicator=True,
        suffixes=("", "_archived"),
    )
    require(
        test["_merge"].eq("both").all(),
        "At least one matched pair differs from the archived pair IDs.",
    )
    np.testing.assert_allclose(
        test.difference_pp, test.difference_pp_archived, atol=1e-12, rtol=0
    )


def summarize(cohort, pairs):
    patients, pair_count, expected_p = COUNTS[cohort]
    require(
        len(pairs) == pair_count and pairs.patient.nunique() == patients,
        "Unexpected pair or patient count.",
    )
    require(not pairs.duplicated(KEY).any(), "Duplicate matched pair.")
    patient_means = (
        pairs.groupby(["patient", "region"])
        .difference_pp.mean()
        .groupby("patient")
        .mean()
        .to_numpy()
    )
    estimate = patient_means.mean()
    draws = np.random.default_rng(42).integers(patients, size=(20000, patients))
    lower, upper = np.quantile(patient_means[draws].mean(axis=1), [0.025, 0.975])
    region_count = pairs.groupby("patient").region.transform("nunique")
    pair_count_region = pairs.groupby(["patient", "region"]).region.transform("size")
    contributions = (
        pairs.difference_pp.to_numpy()
        / (patients * region_count * pair_count_region).to_numpy()
    )
    np.testing.assert_allclose(contributions.sum(), estimate, atol=1e-12, rtol=0)
    generator = np.random.default_rng(42)
    exceed = 0
    for start in range(0, 19999, 500):
        signs = (
            2 * generator.integers(2, size=(min(500, 19999 - start), len(pairs))) - 1
        )
        exceed += np.count_nonzero(
            np.abs(signs @ contributions) >= abs(estimate) - 1e-12
        )
    p = (1 + exceed) / 20000
    values = pd.read_csv(ROOT / "figures/Figure_5F_values.csv")
    row = values.loc[
        (values.analysis == "local matching") & (values.cohort == cohort)
    ].iloc[0]
    require(
        row.patients == patients and row.matched_pairs == len(pairs),
        "Plotted sample counts differ.",
    )
    np.testing.assert_allclose(
        [estimate, lower, upper, p],
        [row.estimate_pp, row.low95_pp, row.high95_pp, expected_p],
        rtol=0,
        atol=1e-10,
    )
    return dict(
        cohort=cohort,
        patients=patients,
        pairs=len(pairs),
        estimate_pp=estimate,
        lower95_pp=lower,
        upper95_pp=upper,
        randomization_p=p,
    )


def check_anatomical_rows():
    values = pd.read_csv(ROOT / "figures/Figure_5F_values.csv")
    anatomy = values.loc[values.analysis.eq("anatomy")]
    original = pd.read_csv(ROOT / "replay/stage2/codex_anatomy_summary.csv")
    original = original.loc[original.method.eq("grid_and_epi_tertile")]
    independent = pd.read_csv(ROOT / "replay/schurch/bern_summary.csv")
    for cohort, label, source in [
        (
            "Matusiak",
            "before adjustment",
            original.loc[original.measure.eq("unadjusted_pp")],
        ),
        (
            "Matusiak",
            "after adjustment",
            original.loc[original.measure.eq("conditioned_pp")],
        ),
        (
            "Schürch",
            "after adjustment",
            independent.query(
                "definition == 'marker_gate' and method == 'grid_tumour_proxy' and subset == 'all' and metric == 'conditional_pp'"
            ),
        ),
    ]:
        drawn = anatomy.loc[
            anatomy.cohort.eq(cohort) & anatomy.comparison_label.eq(label)
        ]
        require(
            len(source) == len(drawn) == 1,
            "Anatomical source row is missing or ambiguous.",
        )
        np.testing.assert_allclose(
            source[["patients", "estimate", "lo", "hi"]].to_numpy(),
            drawn[["patients", "estimate_pp", "low95_pp", "high95_pp"]].to_numpy(),
            atol=1e-12,
            rtol=0,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--matusiak-frozen", type=Path, metavar="SPATIAL_CELLS_TSV_GZ")
    choice.add_argument("--matusiak-public", type=Path, metavar="SOURCE_DIRECTORY")
    choice.add_argument("--schurch", type=Path, metavar="SOURCE_CSV")
    args = parser.parse_args()
    check_anatomical_rows()
    if args.matusiak_frozen:
        require(
            sha_file(args.matusiak_frozen, compressed=True)
            == "00fcaed366ab73f22ba31c75d7f936b3996bdb27bb114818e1d11ba376beb749",
            "Uncompressed input differs from the frozen Matusiak intermediate.",
        )
        table = pd.read_csv(
            args.matusiak_frozen,
            sep="\t",
            usecols=[
                "patient_id",
                "region",
                "cell_row",
                "x",
                "y",
                "totalT",
                "HLADR",
                "patient_crossfit",
                "author_cell_type",
            ],
        )
        results = {"Matusiak": original_pairs(table, frozen=True)}
    elif args.matusiak_public:
        results = {
            "Matusiak": original_pairs(
                public_matusiak(args.matusiak_public), frozen=False
            )
        }
    elif args.schurch:
        results = {"Schürch": independent_pairs(args.schurch)}
    else:
        results = {cohort: read_reference(cohort) for cohort in COUNTS}
    rows = []
    for cohort, pairs in results.items():
        check_members(pairs, read_reference(cohort))
        rows.append(summarize(cohort, pairs))
    print(pd.DataFrame(rows).to_csv(index=False), end="")


if __name__ == "__main__":
    main()
