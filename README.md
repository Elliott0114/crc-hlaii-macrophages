# CRC macrophage HLA-II analyses

Code for *Cellular and spatial correlates of HLA-II expression in colorectal cancer macrophages*, by Yiming Lv, Xiya Jia, Runzi Cheng, Yiyi Chen, Sijie Yin and Sheng Dai.

The repository contains code, configuration and documentation. The only image asset is the set of four schematic symbols for Fig. 1a. Data, tables and rendered figures stay outside the repository. The core analyses start with deposited expression matrices, cell annotations, coordinates and clinical metadata. A separate barcode check reads short FASTQ prefixes. The ambient RNA sensitivity uses archived background profiles. Python and R statistical implementations, seeds, ordering, inclusion rules and separate testing families are retained.

The [Figshare archive](https://doi.org/10.6084/m9.figshare.34276665) contains the measurements, estimates and figure inputs in `CRC_macrophage_HLA-II_supporting_data.zip`. The archive README identifies the analysis commit at deposit. The plotting workflow here uses the same inputs and supports both v2 and v1. With the environment below active, choose a new output directory outside this repository and run

    python publication/check_release.py /path/to/CRC_macrophage_HLA-II_supporting_data.zip /path/to/new-output --figures

This offline check verifies the archive, recomputes seven summaries from six fixed inputs, checks the plotting data and local matches, and draws **Figs. 1–6 and S1–S8** in `new-output/art`. Main figures are exported as 600 dpi TIFFs and PDFs, and supplementary figures as individual PDFs. Use Arial Regular and Bold for the manuscript layout. See the [plotting guide](publication/plots/README.md) for font fallback and individual figures. The [analysis guide](docs/revision.md) describes separate fits from source data. The remaining original workflow and its workbook numbers refer to the earlier analysis.

## Setup

Use Linux, Conda, `gzip` and `rg` (ripgrep). The validated environment uses Python 3.11.15 and R 4.5.3. Create a new environment; do not update an existing research environment to satisfy this file.

```bash
unset HTTP_PROXY HTTPS_PROXY ALL_PROXY http_proxy https_proxy all_proxy
conda env create -f environment.yml
conda activate crc-hlaii-publication
```

The configuration preserves the original mix of Conda and PyPI distributions. `config/environment_versions.json` records the versions checked by the runner. The existing project environment was used for local validation without installing or changing packages. Environment creation on another machine is a separate check; this release does not claim to have rebuilt that environment from scratch. See [environment notes](docs/environment.md).

## Obtain and check inputs

```bash
export CRC_DATA="/path/to/public-inputs"
export CRC_OUTPUT="/path/to/analysis-run"
python run.py download --data-root "$CRC_DATA"
python run.py check --data-root "$CRC_DATA"
```

There are 21 required files, approximately 38.4 GB. The pinned CRC Atlas accounts for 30.9 GB. Allow additional space for extracted matrices, working files and outputs. [Data acquisition](docs/data_acquisition.md) gives sources, exact versions, names, bytes and SHA-256 checksums. All HTTP requests are direct and ignore proxy variables. A failed request or checksum mismatch stops with an explicit error; it never substitutes another dataset version. Publisher files can also be acquired manually from the cited article supplements.

Existing inputs can be used with the same directory layout, or with a private JSON map passed as `--input-map`: each key is a `path` from `config/inputs.json`, and each value is the corresponding source filename on your computer. Do not commit this private map. The runner stages individual source files by symlink, verifies their hashes, and creates derived files in the selected output directory.

## Run the original workflow

```bash
python run.py all --data-root "$CRC_DATA" --out-dir "$CRC_OUTPUT"
python run.py validate --out-dir "$CRC_OUTPUT"
```

The full run executes the dependency order in `run.py`. Analysis modules can also be run independently:

```bash
python run.py rna --data-root "$CRC_DATA" --out-dir "$CRC_OUTPUT"
python run.py protein --data-root "$CRC_DATA" --out-dir "$CRC_OUTPUT"
python run.py clinical --data-root "$CRC_DATA" --out-dir "$CRC_OUTPUT"
python run.py prepare --out-dir "$CRC_OUTPUT"
python run.py figures --out-dir "$CRC_OUTPUT"
python run.py tables --out-dir "$CRC_OUTPUT"
```

After running the three analysis modules separately, `prepare` assembles their plotting inputs and cohort summaries; `all` already includes this step. `figures` reads these existing computed results and does not refit analysis models. `tables` needs the completed analysis outputs and figure source records because Additional file 3 includes the full figure index and plotted values. Use `--figure 3 S3` to redraw selected figures. `python run.py steps` lists stage names; `--steps STAGE ...` executes selected stages in dependency order and requires their upstream outputs. Ordinary runs recompute selected stages. Raw extraction caches are restricted to the chosen output directory.

Outputs appear under `results/` (computed intermediates), `publication/` (figures, graphical abstract, Table 1 and both workbooks), and `logs/` (per-stage output, execution times, code hashes and validation). The original manuscript, historical project directories and private neighboring projects are never runtime inputs.

## Original workflow reference

Use Index.csv in CRC_macrophage_HLA-II_supporting_data.zip for the current figures and tables. The [original figure and table index](docs/figure_table_index.md) describes the earlier numbering. [Detailed analysis definitions](docs/analysis_index.tsv) preserve endpoint, population, aggregation and testing-family distinctions. [Statistical invariants](docs/statistics.md) explain the separate BH, Holm and maxT families and RNA depth definitions.

The runner uses two numerical-library threads, with 32 threads for the original protein sensitivity stage. These settings reproduce the original classifiers at the retained probability cutoffs; numerical optimization close to a cutoff is sensitive to arithmetic execution. Do not alter these settings, seeds, cell order or gene order when comparing to the manuscript.

`validate` checks populations, linkage, family sizes/corrections, figure layout and workbook structure. If the manuscript's private frozen package is available, add `--reference-dir /path/to/frozen-package` to compare all figure sources, plotted records, PNG pixels and Excel cell values. Comparisons ignore workbook-container timestamps and normalize documented source-path changes. They use relative tolerance 1e-10 and absolute tolerance 1e-12, with no relaxed tolerance for statistical discrepancies. The frozen reference package and the full local acceptance record are deliberately not distributed here.

## Citation and licence

See [CITATION.cff](CITATION.cff), [MIT license](LICENSE), and [third-party notices](THIRD_PARTY_NOTICES.md). Cite the source studies and gene-set resource when using their data. MIT applies to the original analysis code and does not relicense downloaded data or third-party software.


[中文快速指南](QUICKSTART_zh.md)
