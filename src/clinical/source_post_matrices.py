from __future__ import annotations

from pathlib import Path

import csv

import gzip

import tarfile

import pandas as pd

from workflow_paths import ROOT, CODE_ROOT

DATA_DIR = ROOT / "data" / "external_validation" / "gse205506"

RAW_DIR = DATA_DIR / "raw"

ARCHIVE = DATA_DIR / "GSE205506_RAW.tar"

SERIES_MATRICES = [
    DATA_DIR / "GSE205506-GPL24676_series_matrix.txt.gz",
    DATA_DIR / "GSE205506-GPL29480_series_matrix.txt.gz",
]

def rel(path: Path) -> str:
    return str(path.relative_to(ROOT)).replace("\\", "/")

def ensure_raw_files() -> None:
    matrices=list(RAW_DIR.glob("*_matrix.mtx.gz"))
    if len(matrices)==40 and all((RAW_DIR/(m.name.removesuffix('_matrix.mtx.gz')+suffix)).is_file()
                                 for m in matrices for suffix in ['_features.tsv.gz','_barcodes.tsv.gz']):
        return
    if not ARCHIVE.exists():
        raise FileNotFoundError(ARCHIVE)
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    suffixes = ("_matrix.mtx.gz", "_features.tsv.gz", "_barcodes.tsv.gz")
    with tarfile.open(ARCHIVE) as handle:
        members = []
        for member in handle.getmembers():
            if member.name.startswith("/") or ".." in Path(member.name).parts:
                raise ValueError(f"Unsafe tar member path: {member.name}")
            if member.name.endswith(suffixes):
                if not member.isfile():
                    raise ValueError(f"Expected a regular matrix file in archive: {member.name}")
                members.append(member)
        if not members:
            raise ValueError(f"No required 10x MTX files found in {ARCHIVE}")
        handle.extractall(RAW_DIR, members=members)

def parse_tsv_line(line: str) -> list[str]:
    return next(csv.reader([line.rstrip("\n")], delimiter="\t"))

def normalize_treatment(raw: str) -> tuple[str, str]:
    value = str(raw).strip()
    lower = value.lower()
    if "untreated" in lower:
        return "untreated", "untreated"
    if "celecoxib" in lower:
        return "anti_pd1_celecoxib", "treated"
    if "pd-1" in lower or "pd1" in lower:
        return "anti_pd1", "treated"
    return lower.replace(" ", "_").replace("+", "_"), "unknown"

def parse_series_matrix(path: Path) -> pd.DataFrame:
    rows: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("!Sample_"):
                continue
            parts = parse_tsv_line(line)
            if len(parts) < 2:
                continue
            rows.setdefault(parts[0], []).append(parts[1:])
    titles = rows.get("!Sample_title", [[]])[0]
    accessions = rows.get("!Sample_geo_accession", [[]])[0]
    sources = rows.get("!Sample_source_name_ch1", [[]])[0] if rows.get("!Sample_source_name_ch1") else [""] * len(titles)
    platforms = rows.get("!Sample_platform_id", [[]])[0] if rows.get("!Sample_platform_id") else [path.name.split("-")[1].split("_")[0]] * len(titles)
    characteristics = [{} for _ in titles]
    for values in rows.get("!Sample_characteristics_ch1", []):
        for idx, value in enumerate(values):
            if idx >= len(characteristics) or ":" not in value:
                continue
            key, raw_value = value.split(":", 1)
            characteristics[idx][key.strip().lower().replace(" ", "_")] = raw_value.strip()

    parsed = []
    for idx, title in enumerate(titles):
        char = characteristics[idx]
        treatment_class, ici_exposure = normalize_treatment(char.get("treatment", ""))
        sample_label = title.split(":", 1)[0].strip()
        tissue_status = str(char.get("genotype", "")).strip().lower()
        parsed.append(
            {
                "geo_accession": accessions[idx],
                "sample_title": title,
                "sample_label": sample_label,
                "patient_id": char.get("subject", ""),
                "source_name": sources[idx] if idx < len(sources) else "",
                "platform_id": platforms[idx] if idx < len(platforms) else "",
                "anatomic_site": char.get("tissue", ""),
                "tissue_status": tissue_status,
                "treatment_raw": char.get("treatment", ""),
                "treatment_class": treatment_class,
                "ici_exposure": ici_exposure,
                "metadata_source": path.name,
            }
        )
    return pd.DataFrame(parsed)

def sample_metadata() -> pd.DataFrame:
    samples = pd.concat([parse_series_matrix(path) for path in SERIES_MATRICES], ignore_index=True)
    files = {}
    for matrix_path in sorted(RAW_DIR.glob("*_matrix.mtx.gz")):
        accession = matrix_path.name.split("_", 1)[0]
        prefix = matrix_path.name.removesuffix("_matrix.mtx.gz")
        if accession in files:
            raise ValueError(f"Multiple matrices map to sample: {accession}")
        for suffix in ['_features.tsv.gz','_barcodes.tsv.gz']:
            if not (RAW_DIR/f'{prefix}{suffix}').is_file():
                raise FileNotFoundError(f"Incomplete matrix bundle for {accession}: {prefix}{suffix}")
        files[accession] = {
            "sample_id": prefix,
            "matrix_file": rel(matrix_path),
            "features_file": rel(RAW_DIR / f"{prefix}_features.tsv.gz"),
            "barcodes_file": rel(RAW_DIR / f"{prefix}_barcodes.tsv.gz"),
        }
    file_table = pd.DataFrame([{"geo_accession": key, **value} for key, value in files.items()])
    merged = samples.merge(file_table, on="geo_accession", how="left", validate="one_to_one")
    if merged["matrix_file"].isna().any():
        missing = merged.loc[merged["matrix_file"].isna(), "geo_accession"].tolist()
        raise FileNotFoundError(f"Missing matrix files for samples: {missing}")
    merged["claim_boundary"] = "Sample metadata support tissue and treatment-context summaries only; response labels are not harmonized here."
    return merged.sort_values(["patient_id", "tissue_status", "treatment_class", "geo_accession"]).reset_index(drop=True)
