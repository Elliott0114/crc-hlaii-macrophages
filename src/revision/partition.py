"""Unique and shared within-patient rank R² for five expression programmes."""

from math import factorial
import numpy as np
import pandas as pd
from scipy.stats import rankdata

base = ["SPP1", "CXCL9", "background_umi"]
programmes = ["resident_associated", "inflammatory", "C1Q", "monocyte_associated", "IFNG_response"]
ends = ["HLAII", "DR"]
names = ["FOLR2-related", "Inflammatory", "C1Q", "Monocyte-associated", "Interferon-response"]
masks = np.arange(1, 32)
contained = np.array([[(a & b) == b for b in masks] for a in masks], dtype=float)


def partition(f, output):
    assert (
        len(f) == 26110
        and f.groupby(["study_id", "donor_id"]).ngroups == 51
        and f.study_id.nunique() == 9
    )
    assert not f[base + programmes + ends].isna().any().any()
    groups = []
    effects = []
    for (study, donor), g in f.groupby(["study_id", "donor_id"], sort=True):
        a = rankdata(g[base + programmes + ends].to_numpy(), axis=0)
        a -= a.mean(axis=0)
        y = a[:, -2:]
        total = (y * y).sum(axis=0)
        r2 = np.empty((32, 2))
        for m in range(32):
            cols = [0, 1, 2] + [j + 3 for j in range(5) if m & (1 << j)]
            X = a[:, cols]
            res = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
            r2[m] = 1 - (res * res).sum(axis=0) / total
        # For every set of predictors removed, the loss is the sum of the exact
        # commonality terms whose predictor sets are contained in the removed set.
        terms = np.linalg.solve(contained, r2[31] - r2[31 ^ masks])
        unique = terms[[0, 1, 3, 7, 15]].sum(axis=0)
        combined = r2[31] - r2[0]
        np.testing.assert_allclose(terms.sum(axis=0), combined, rtol=0, atol=1e-13)
        shapley = []
        for j in range(5):
            shapley.append(
                sum(
                    factorial(m.bit_count())
                    * factorial(4 - m.bit_count())
                    / factorial(5)
                    * (r2[m | (1 << j)] - r2[m])
                    for m in range(32)
                    if not m & (1 << j)
                )
            )
        np.testing.assert_allclose(np.sum(shapley, axis=0), combined, rtol=0, atol=1e-13)
        effects.append(np.vstack((terms, unique, combined - unique, combined, shapley)))
        groups.append(study)
    # Use synchronous study-then-patient draws for each component and both outcomes.
    effects = np.stack(effects)
    studies = np.array(groups)
    labels = sorted(set(groups))
    k = len(labels)
    rng = np.random.default_rng(42)
    choices = rng.integers(k, size=(20000, k))
    weights = np.zeros((len(choices), len(groups)))
    for j, s in enumerate(labels):
        patients = np.where(studies == s)[0]
        row = np.where(choices == j)[0]
        picks = rng.choice(patients, size=(len(row), len(patients)), replace=True)
        np.add.at(weights, (np.broadcast_to(row[:, None], picks.shape), picks), 1 / (k * len(patients)))
    assert np.allclose(weights.sum(axis=1), 1)
    point = np.mean([effects[studies == s].mean(axis=0) for s in labels], axis=0)
    draws = (weights @ effects.reshape(len(groups), -1)).reshape(len(weights), *point.shape)
    lo, hi = np.quantile(draws, [0.025, 0.975], axis=0)
    rows = []
    quantities = [
        (
            "unique" if m.bit_count() == 1 else "shared",
            " + ".join(names[j] for j in range(5) if m & (1 << j)),
            str(m),
        )
        for m in range(1, 32)
    ]
    quantities += [
        ("total", "Unique combined", ""),
        ("total", "Shared combined", ""),
        ("total", "All five", ""),
    ] + [("order-averaged allocation", n, "") for n in names]
    for i, (typ, component, mask) in enumerate(quantities):
        for j, e in enumerate(ends):
            rows.append(
                dict(
                    endpoint=e,
                    quantity=typ,
                    component=component,
                    mask=mask,
                    patients=len(groups),
                    studies=k,
                    cells=len(f),
                    rank_R2=point[i, j],
                    ci_low=lo[i, j],
                    ci_high=hi[i, j],
                )
            )
    output.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    table.to_csv(output / "variance_partition.csv", index=False)
