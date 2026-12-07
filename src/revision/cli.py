"""Run the revision analyses from public inputs or local supplementary measurements."""

import argparse
import hashlib
import json
import tempfile
from pathlib import Path
from zipfile import ZipFile

from workflow_paths import CODE_ROOT

CONFIG = CODE_ROOT / "config" / "revision_inputs.json"


def check_file(path, digest):
    with path.open("rb") as handle:
        observed = hashlib.file_digest(handle, "sha256").hexdigest()
    if observed != digest:
        raise ValueError(f"Input differs from the recorded version: {path.name}")


def definitions(path):
    if path.suffix.lower() == ".zip":
        with ZipFile(path) as archive:
            data = json.loads(archive.read("method/gene_definitions.json"))
    else:
        data = json.loads(path.read_text(encoding="utf-8"))
    keys = ["programs", "endpoints", "controls", "depth_exclusion_genes"]
    scientific = {key: data[key] for key in keys}
    digest = hashlib.sha256(json.dumps(scientific, sort_keys=True).encode()).hexdigest()
    if digest != json.loads(CONFIG.read_text(encoding="utf-8"))["definitions_sha256"]:
        raise ValueError(
            "Gene programmes, endpoints or background-depth exclusions differ from the study definitions"
        )
    return scientific


def main(argv):
    parser = argparse.ArgumentParser(prog="python run.py revision", description=__doc__)
    tasks = parser.add_subparsers(dest="task", required=True)
    atlas = tasks.add_parser(
        "atlas", help="Primary associations, five-programme variance partition and held-out study fits"
    )
    atlas.add_argument(
        "--original-run",
        type=Path,
        required=True,
        help="Output directory from the original rna workflow",
    )
    external = tasks.add_parser(
        "external-rna",
        help="Fit the two independent tumour series and the nested clinical-table subset",
    )
    external.add_argument(
        "--inputs",
        type=Path,
        required=True,
        help="Directory with the six external files in config/revision_inputs.json",
    )
    external.add_argument(
        "--definitions",
        type=Path,
        required=True,
        help="Original gene_definitions.json or Revision_data.zip",
    )
    spatial = tasks.add_parser(
        "spatial", help="Refit the main classifier and estimate T-cell neighbourhood contrasts"
    )
    spatial.add_argument(
        "--inputs",
        type=Path,
        required=True,
        help="Directory containing the two released Matusiak files",
    )
    clinical = tasks.add_parser(
        "clinical-validation", help="Link paired PICC tumour expression to trial pathology"
    )
    clinical.add_argument(
        "--inputs", type=Path, required=True, help="Directory with the two published PICC supplements"
    )
    clinical.add_argument(
        "--original-run",
        type=Path,
        required=True,
        help="Output directory from the original clinical workflow",
    )
    replay = tasks.add_parser(
        "replay", help="Recalculate manuscript estimates from local supplementary analysis-unit data"
    )
    replay.add_argument(
        "--supplement",
        type=Path,
        required=True,
        help="Revision_data.zip with the analysis-unit data",
    )
    for task in (atlas, external, spatial, clinical, replay):
        task.add_argument("--out-dir", type=Path, required=True, help="New directory for this analysis")
    args = parser.parse_args(argv)
    dest = args.out_dir.resolve()
    if dest.exists():
        parser.error(f"Choose a new output directory: {dest}")
    settings = json.loads(CONFIG.read_text(encoding="utf-8"))
    dest.parent.mkdir(parents=True, exist_ok=True)
    from threadpoolctl import threadpool_limits

    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".crc-revision-") as tmp:
        result = Path(tmp) / "results"
        result.mkdir()
        if args.task in ("external-rna", "spatial", "clinical-validation"):
            for record in settings[args.task]:
                check_file(args.inputs / record["file"], record["sha256"])
        if args.task == "atlas":
            from .atlas import run

            original = args.original_run.resolve() / "results"
            genes = definitions(original / "expanded/rna/gene_definitions.json")
            with threadpool_limits(limits=1):
                run(original, genes, result)
        elif args.task == "external-rna":
            from .external import run

            with threadpool_limits(limits=1):
                run(args.inputs, definitions(args.definitions), result)
        elif args.task == "spatial":
            from .spatial import run

            with threadpool_limits(limits=1):
                run(args.inputs, result)
        elif args.task == "clinical-validation":
            from .clinical import run

            with threadpool_limits(limits=1):
                run(args.original_run, args.inputs, result)
        else:
            from .replay import run

            run(args.supplement, result)
        result.rename(dest)
    print(f"Wrote {args.task} results to {dest}")
