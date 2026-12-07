"""Reanalyse the two independent CRC tumour series from their deposited count matrices."""

import gzip
import io
import re
import tarfile

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.io import mmread

from .scoring import IDENTITY, cohort_summary, gates, patient_models, score_cells


def sample_titles(soft):
    with gzip.open(soft, "rt", encoding="utf-8") as stream:
        chunks = stream.read().split("^SAMPLE = ")[1:]
    return {
        chunk.splitlines()[0]: re.search(r"^!Sample_title = (.+)$", chunk, re.M).group(1)
        for chunk in chunks
    }


def clinical_cases(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = iter(book["Sup data 1"].values)
        for row in rows:
            if row[0] == "Specimens for scRNA sequencing":
                break
        cases = [row[0] for row in rows if re.fullmatch(r"T\d+", str(row[0]))]
    finally:
        book.close()
    if len(cases) != 11 or len(set(cases)) != len(cases):
        raise ValueError("Unexpected clinical-table case list")
    return set(cases)


def matrix_frame(counts, symbols, barcodes, genes):
    if counts.shape != (len(symbols), len(barcodes)) or np.any(counts.data < 0):
        raise ValueError("Feature, barcode or count dimensions disagree")
    if not np.array_equal(counts.data, np.floor(counts.data)):
        raise ValueError("Expected nonnegative integer UMI counts")
    symbols = symbols.replace(IDENTITY["aliases"])
    wanted = set(genes["depth_exclusion_genes"]).union(*gates().values())
    by_gene = symbols.groupby(symbols, sort=False).indices
    available = sorted(wanted.intersection(by_gene))
    raw = pd.DataFrame({gene: counts[by_gene[gene]].sum(axis=0).A1 for gene in available})
    return score_cells(raw, counts.sum(axis=0).A1.astype(float), genes)


def read_302903(inputs, genes):
    titles = sample_titles(inputs / "GSE302903_family.soft.gz")
    if len(titles) != 12 or len(set(titles.values())) != 12:
        raise ValueError("Unexpected number of primary tumours in GSE302903")
    with tarfile.open(inputs / "GSE302903_RAW.tar") as archive:
        seen = set()
        for member in archive.getmembers():
            sample = member.name.split("_")[0]
            if sample not in titles or sample in seen:
                raise ValueError(f"Unexpected sample archive: {sample}")
            seen.add(sample)
            with tarfile.open(
                fileobj=io.BytesIO(archive.extractfile(member).read()), mode="r:gz"
            ) as inner:
                features = pd.read_csv(
                    inner.extractfile("./genes.tsv"), sep="\t", header=None, dtype=str
                )
                barcodes = pd.read_csv(inner.extractfile("./barcodes.tsv"), header=None)[0]
                counts = mmread(io.BytesIO(inner.extractfile("./matrix.mtx").read())).tocsr()
            frame, masks = matrix_frame(counts, features[1], barcodes, genes)
            yield titles[sample], frame, masks, len(barcodes), len(barcodes)
        if seen != set(titles):
            raise ValueError("The raw archive and GEO sample list differ")


def read_294300(inputs, genes):
    titles = sample_titles(inputs / "GSE294300_family.soft.gz")
    tumour = {
        sample: title.split(", ")[1]
        for sample, title in titles.items()
        if title.startswith("colorectal cancer")
    }
    if len(tumour) != 18 or len(set(tumour.values())) != 18:
        raise ValueError("Expected the 18 in-house primary tumours")
    batches = pd.read_csv(inputs / "GSE294300_cell_batch.tsv.gz", sep="\t")
    with tarfile.open(inputs / "GSE294300_RAW.tar") as archive:
        names = archive.getnames()
        for sample, patient in tumour.items():
            (matrix_name,) = [
                n for n in names if n.startswith(sample + "_") and n.endswith("_matrix.mtx.gz")
            ]
            stem = matrix_name.removesuffix("_matrix.mtx.gz")
            batch = stem.removeprefix(sample + "_")

            def member(suffix):
                return gzip.GzipFile(fileobj=archive.extractfile(stem + suffix))

            with member("_features.tsv.gz") as f:
                features = pd.read_csv(f, sep="\t", header=None, dtype=str)
            with member("_barcodes.tsv.gz") as f:
                barcodes = pd.read_csv(f, header=None, dtype=str)[0]
            with member("_matrix.mtx.gz") as f:
                counts = mmread(io.BytesIO(f.read())).tocsr()
            if (
                counts.shape != (len(features), len(barcodes))
                or not features[2].eq("Gene Expression").all()
            ):
                raise ValueError("GSE294300 matrix dimensions or feature types differ")
            # The published cell list renumbers barcode suffixes by batch.
            listed = batches.loc[batches.batch.eq(batch), "Cell"].str.replace(r"-\d+$", "", regex=True)
            raw_ids = barcodes.str.replace(r"-\d+$", "", regex=True)
            if (
                listed.empty
                or not listed.is_unique
                or not raw_ids.is_unique
                or not listed.isin(raw_ids).all()
            ):
                raise ValueError("Cell-list barcodes do not map one-to-one within the specified batch")
            counts = counts[:, raw_ids.isin(listed).to_numpy()]
            total = counts.sum(axis=0).A1
            detected = (counts > 0).sum(axis=0).A1
            mito = counts[features[1].str.startswith("MT-").to_numpy()].sum(axis=0).A1 / np.maximum(
                total, 1
            )
            keep = (total >= 1500) & (detected >= 200) & (detected <= 6000) & (mito <= 0.20)
            counts = counts[:, keep]
            frame, masks = matrix_frame(
                counts, features[1], barcodes[raw_ids.isin(listed)].to_numpy()[keep], genes
            )
            yield patient, frame, masks, len(barcodes), len(listed)


def run(inputs, genes, output):
    listed = clinical_cases(inputs / "xu_supplementary_data.xlsx")
    for cohort, samples in [("GSE302903", read_302903), ("GSE294300", read_294300)]:
        models, coverage = [], []
        for donor, frame, masks, n_source, n_listed in samples(inputs, genes):
            models.extend(patient_models(frame, masks, donor))
            for pop, keep in masks.items():
                coverage.append(
                    dict(
                        donor_id=donor,
                        population=pop,
                        raw_barcodes=n_source,
                        listed_barcodes=n_listed,
                        retained_cells=int(keep.sum()),
                    )
                )
        patients = pd.DataFrame(models)
        if cohort == "GSE294300":
            # The original patient-level fits traverse donors in sorted order.
            patients = patients.sort_values("donor_id", kind="stable")
        patients.to_csv(output / f"{cohort}_patients.csv", index=False)
        pd.DataFrame(coverage).to_csv(output / f"{cohort}_coverage.csv", index=False)
        summary = cohort_summary(patients)
        summary.to_csv(output / f"{cohort}_summary.csv", index=False)
        if cohort == "GSE302903":
            if not listed.issubset(set(patients.donor_id)):
                raise ValueError("Clinical-table cases do not match the GEO sample titles")
            cohort_summary(patients[patients.donor_id.isin(listed)], clinical_table_subset=True).to_csv(
                output / "GSE302903_listed_summary.csv", index=False
            )
