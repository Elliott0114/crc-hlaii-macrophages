"""Refit signed DoRothEA scores from the original Atlas outputs and verify the archive."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src.common.refined import fisher, partial, summarize

FACTORS = ["CIITA", "STAT1", "IRF1"]
CONTEXT = ["C1Q", "monocyte_associated", "IFNG_response", "resident_associated", "inflammatory"]


def network(file, expected):
    if hashlib.sha256(file.read_bytes()).hexdigest() != expected:
        raise ValueError("The human DoRothEA file does not match the archived release")
    script = """
    load(commandArgs(TRUE)[1])
    keep <- dorothea_hs$tf %in% c('CIITA','STAT1','IRF1') & dorothea_hs$confidence %in% c('A','B')
    write.table(dorothea_hs[keep, c('tf','target','mor','confidence')], file=stdout(),
                sep='\\t', row.names=FALSE, quote=FALSE)
    """
    return pd.read_csv(io.BytesIO(subprocess.check_output(
        ["Rscript", "--vanilla", "-e", script, str(file.resolve())])), sep="\t")


def atlas(atlas_dir, cell_values, genes):
    frame = pd.read_csv(cell_values, sep="\t", float_precision="round_trip")
    if (len(frame), frame.groupby(["study_id", "donor_id"]).ngroups, frame.study_id.nunique()) != (26110, 51, 9):
        raise ValueError("Unexpected Atlas population")
    ids = pd.read_csv(atlas_dir / "atlas_macrophage_cells.tsv.gz", sep="\t", usecols=["atlas_row"])
    take = pd.Index(ids.atlas_row).get_indexer(frame.atlas_row)
    if (take < 0).any() or not frame.atlas_row.is_unique or not frame.sample_type.eq("tumor").all():
        raise ValueError("Unexpected or missing Atlas cell identifiers")
    raw = sparse.load_npz(atlas_dir / "atlas_macrophage_counts.npz").tocsr()[take]
    np.testing.assert_array_equal(raw.sum(axis=1).A1, frame.total_umi)
    features = pd.read_csv(atlas_dir / "atlas_macrophage_features.tsv", sep="\t")
    columns = (features.sort_values(["atlas_n_cells", "gene_index"], ascending=[False, True])
               .drop_duplicates("gene_symbol").set_index("gene_symbol").gene_index)

    def expression(symbols):
        x = raw[:, columns.loc[list(symbols)].to_numpy()].toarray()
        return np.log1p(10000 * x / frame.total_umi.to_numpy()[:, None])

    np.testing.assert_allclose(expression(genes["endpoints"]["HLAII"]).mean(axis=1),
                               frame.HLAII, rtol=0, atol=1e-12)
    return frame, columns, expression


def run(args):
    with zipfile.ZipFile(args.archive) as archive:
        genes = json.loads(archive.read("method/gene_definitions.json"))
        rules = json.loads(archive.read("method/identity_rules.json"))
        cfg = json.loads(archive.read("method/parameters.json"))
        env = json.loads(archive.read("sensitivity/environment.json"))
        references = {
            "regulon_summary.csv": archive.read("sensitivity/preceding_aggregate_results/regulon_summary.csv"),
            "regulon_target_ledger.csv": archive.read(
                "workflow/reports/sensitivity/ambient_and_spatial/results/regulon_target_ledger.csv")
        }
    edges = network(args.dorothea, env["dorothea_sha256"])
    frame, columns, expression = atlas(args.atlas_dir, args.cell_values, genes)
    exclude = set(genes["depth_exclusion_genes"]).union(*rules["gates"].values(),
                                                    cfg["monocyte_markers"], FACTORS)
    ledger, rows, models = [], [], []
    for tf in FACTORS:
        source = edges[edges.tf == tf]
        targets = {}
        for gene, group in source.groupby("target"):
            signs = np.unique(np.sign(group.mor).astype(int))
            if gene in exclude or gene.startswith("HLA-D"):
                status = "tested/excluded gene"
            elif gene not in columns:
                status = "absent from atlas gene map"
            elif len(signs) != 1 or signs[0] not in (-1, 1):
                status = "ambiguous or null direction"
            else:
                status = "used"
                targets[gene] = signs[0]
            ledger.append(dict(tf=tf, gene=gene, confidence="/".join(sorted(set(group.confidence))),
                               directions="/".join(map(str, signs)), status=status))
        row = dict(tf=tf, source_AB_targets=source.target.nunique(), retained=len(targets),
                   direct_positive=sum(x > 0 for x in targets.values()),
                   direct_negative=sum(x < 0 for x in targets.values()))
        if len(targets) < 5:
            row.update(status="insufficient curated targets", p=np.nan)
        else:
            frame["footprint"] = (expression(targets) * np.array(list(targets.values()))).mean(axis=1)
            fits = pd.DataFrame([
                dict(tf=tf, study_id=study, donor_id=donor,
                     **partial(f, "footprint", "HLAII", cfg["baseline_covariates"] + CONTEXT))
                for (study, donor), f in frame.groupby(["study_id", "donor_id"])
            ])
            fits["effect"] = fisher(fits.rho)
            models.append(fits)
            s = summarize(fits, correlation=True, seed=42)
            row.update(status="computed", p=s["p"], n_patients=s["n_units"], n_studies=s["n_clusters"],
                       estimate=s["estimate"], ci_low=s["ci_low"], ci_high=s["ci_high"],
                       positive_studies=s["positive_clusters"], negative_studies=s["negative_clusters"],
                       weighting="equal_study", interval="pointwise hierarchical study/patient bootstrap")
        rows.append(row)
    table = pd.DataFrame(rows)
    # The three-test correction retains a slot for the unestimable score.
    table["holm_across_three"] = multipletests(table.p.fillna(1), method="holm")[1]
    table.loc[table.p.isna(), "holm_across_three"] = np.nan
    outputs = {"regulon_summary.csv": table, "regulon_target_ledger.csv": pd.DataFrame(ledger)}
    for name, actual in outputs.items():
        expected = pd.read_csv(io.BytesIO(references[name]), float_precision="round_trip",
                               dtype={"directions": str} if name.endswith("ledger.csv") else None)
        pd.testing.assert_frame_equal(actual, expected, check_dtype=False, check_exact=False, atol=1e-12, rtol=0)
    args.out.mkdir(parents=True, exist_ok=False)
    for name, actual in outputs.items():
        actual.to_csv(args.out / name, index=False)
    pd.concat(models, ignore_index=True).to_csv(args.out / "regulon_patient_models.csv", index=False)
    print("Verified the complete target ledger and all three regulator rows against the data archive.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["archive", "dorothea", "atlas-dir", "cell-values", "out"]:
        parser.add_argument("--" + option, type=Path, required=True)
    run(parser.parse_args())
