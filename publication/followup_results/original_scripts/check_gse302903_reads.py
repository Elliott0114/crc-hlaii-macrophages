"""Test small paired FASTQ prefixes against called barcodes, without storing reads."""
import argparse
import collections
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import re
import tarfile
import zlib
from pathlib import Path

import pandas as pd
import requests

BASE = Path(__file__).resolve().parent
PROJECT = BASE.parents[2]
SERIES = PROJECT / "reports/external_rna/downloads"
FIELDS = ("run_accession,experiment_accession,sample_alias,library_name,library_layout,"
          "read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,sra_ftp,sra_bytes,submitted_ftp")
session = requests.Session()
session.trust_env = False


def first_reads(url):
    byte_limit = 524288
    with session.get(url, headers={"Range": f"bytes=0-{byte_limit-1}"}, stream=True,
                     timeout=(12, 48)) as response:
        response.raise_for_status()
        block = response.raw.read(byte_limit)
        decoded = zlib.decompressobj(31).decompress(block)
        lines = decoded.splitlines()
        reads, names = [], []
        for k in range(0, len(lines) - 4, 4):
            label, seq, separator, quality = lines[k:k+4]
            assert label.startswith(b"@") and separator.startswith(b"+") and len(seq) == len(quality)
            names.append(label.split()[0].removesuffix(b"/1").removesuffix(b"/2"))
            reads.append(seq)
        return names, reads, len(block)


def called_barcodes():
    by_sample = {}
    with tarfile.open(SERIES / "GSE302903_RAW.tar") as outer:
        for member in outer.getmembers():
            sample = member.name.split("_")[0]
            with tarfile.open(fileobj=outer.extractfile(member), mode="r|gz") as inner:
                for item in inner:
                    if "barcodes.tsv" not in item.name:
                        continue
                    raw = inner.extractfile(item)
                    handle = gzip.GzipFile(fileobj=raw) if item.name.endswith(".gz") else raw
                    by_sample[sample] = {v.strip().split(b"-")[0] for v in handle if v.strip()}
                    break
    return by_sample


def check_layout(reads, barcodes):
    counts = collections.Counter()
    for read in reads:
        v1 = read[0:8] + read[24:32] + read[48:56]
        v2 = read[0:9] + read[25:34] + read[50:59]
        counts["V1"] += v1 in barcodes
        counts["V2"] += v2 in barcodes
        v3 = [read[o:o+9] + read[o+15:o+24] + read[o+30:o+39] for o in range(4)]
        counts["V3_any_offset"] += any(b in barcodes for b in v3)
    return dict(counts)


def prefix_check(row, barcodes):
    result = dict(sample=row.sample_alias, run=row.run_accession, called_barcodes=len(barcodes),
                  barcode_lengths=",".join(map(str, sorted({len(b) for b in barcodes}))))
    files = list(filter(None, row.fastq_ftp.split(";")))
    if len(files) != 2:
        url = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"
        response = session.get(url, params={"acc": row.run_accession}, timeout=(8, 16))
        response.raise_for_status()
        found = response.json()["result"][0]
        archives = [f for f in found.get("files", []) if f.get("type") == "sra" and f.get("locations")]
        result.update(prefix_status="NCBI SRA locator only", sra_archive_listed=bool(archives))
        return result
    try:
        names1, reads1, nbytes1 = first_reads("https://" + files[0])
        names2, reads2, nbytes2 = first_reads("https://" + files[1])
        n = min(len(reads1), len(reads2), 2000)
        assert n > 0 and names1[:n] == names2[:n]
        result.update(prefix_status="paired prefixes checked", read_pairs_compared=n,
                      R1_prefix_bytes=nbytes1, R2_prefix_bytes=nbytes2)
        for mate, reads in (("R1", reads1), ("R2", reads2)):
            for key, count in check_layout(reads[:n], barcodes).items():
                result[mate + "_" + key] = count
    except (requests.RequestException, OSError, zlib.error) as error:
        result.update(prefix_status=type(error).__name__)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retry-incomplete", action="store_true")
    options = parser.parse_args()
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport"
    params = dict(accession="PRJNA1292798", result="read_run", fields=FIELDS, format="json", limit=100)
    response = session.get(url, params=params, timeout=(8,20))
    response.raise_for_status()
    runs = pd.DataFrame(response.json()).sort_values(["sample_alias", "run_accession"])
    manifest = BASE / "run_manifest.tsv"
    per_run = BASE / "barcode_checks.tsv"
    completed = pd.DataFrame()
    if options.retry_incomplete:
        prior = pd.read_csv(manifest, sep="\t", keep_default_na=False)
        pd.testing.assert_frame_equal(prior[["run_accession", "fastq_md5"]].reset_index(drop=True),
                                      runs[["run_accession", "fastq_md5"]].reset_index(drop=True))
        completed = pd.read_csv(per_run, sep="\t")
        completed = completed[completed.prefix_status.isin(["paired prefixes checked", "NCBI SRA locator only"])]
    runs.to_csv(manifest, sep="\t", index=False, encoding="utf-8")
    by_sample = called_barcodes()
    assert set(by_sample) == set(runs.sample_alias)
    assert all(re.fullmatch(rb"[ACGT]+", barcode) for s in by_sample.values() for barcode in s)
    paths = runs.fastq_ftp.str.split(";").map(lambda names: [n for n in names if n])
    sizes = sum(int(size) for entry in runs.fastq_bytes for size in entry.split(";") if size)
    qc = dict(bioproject="PRJNA1292798", ena_runs=len(runs), geo_samples=runs.sample_alias.nunique(),
              paired_end=int(runs.library_layout.eq("PAIRED").sum()),
              runs_with_two_ena_fastqs=int(paths.map(len).eq(2).sum()), ena_fastq_total_bytes=sizes)
    keep = set(completed["run"]) if len(completed) else set()
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(prefix_check, row, by_sample[row.sample_alias])
                   for row in runs.itertuples() if row.run_accession not in keep]
        probes = pd.concat([completed, pd.DataFrame([task.result() for task in futures])], ignore_index=True)
    probes = probes.sort_values(["sample", "run"])
    assert len(probes) == probes.run.nunique() == len(runs)
    probes.to_csv(per_run, sep="\t", index=False, encoding="utf-8")
    verified = probes[probes.prefix_status.eq("paired prefixes checked")]
    qc.update(checked_runs=len(verified), checked_samples=verified["sample"].nunique(),
              positive_R1_V2_runs=int(verified.R1_V2.gt(0).sum()),
              read_pairs_checked=int(verified.read_pairs_compared.sum()),
              R1_V2_total=int(verified.R1_V2.sum()), R2_V2_total=int(verified.R2_V2.sum()),
              sra_locator_only=int(probes.get("sra_archive_listed", pd.Series(dtype=bool)).eq(True).sum()))
    (BASE / "barcode_provenance.json").write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
