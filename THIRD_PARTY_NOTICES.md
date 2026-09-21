# Sources and third-party terms

The MIT license in this repository applies to the original analysis code. Downloaded datasets, gene sets and installed software retain their original terms. No expression matrix, clinical workbook, source gene-set file, or third-party software distribution is bundled. The input manifest records file identities and download locations; it does not grant additional rights to those resources.

## Data studies

| Resource | Source study and provider |
|---|---|
| GSE132465 | Lee et al. (2020), [Nature Genetics](https://doi.org/10.1038/s41588-020-0636-z); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) |
| GSE146771 | Zhang et al. (2020), [Cell](https://doi.org/10.1016/j.cell.2020.03.048); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146771) |
| GSE200997 | Khaliq et al. (2022), [Genome Biology](https://doi.org/10.1186/s13059-022-02677-z); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200997) |
| CRC Atlas | Marteau et al. (2026), [Cancer Cell](https://doi.org/10.1016/j.ccell.2025.12.003); [CELLxGENE collection](https://cellxgene.cziscience.com/collections/3a844375-60ea-474b-adf1-98e76928baee). Use the collection and dataset versions in `config/inputs.json`. The generated study-resource table also identifies the contributing studies. |
| CODEX | Matusiak et al. (2024), [Cancer Discovery](https://doi.org/10.1158/2159-8290.CD-23-1300); [authors' catalogue](https://magdalenamat.github.io/Spatial_MAC_Map/#/files), [catalogue source at the pinned commit](https://github.com/MagdalenaMat/Spatial_MAC_Map/tree/d4d945c78c21a7af4d0268a096945af6fc71aed3). Data are downloaded directly from the authors' Google Cloud bucket. |
| GSE236581 | Chen et al. (2024), [Cancer Cell](https://doi.org/10.1016/j.ccell.2024.06.009); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236581). Clinical metadata are from the article's supplementary Table S1. |
| GSE205506 | Li et al. (2023), [Cancer Cell](https://doi.org/10.1016/j.ccell.2023.04.011); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205506). Clinical metadata are from the article's supplementary Table S1. |
| GSE214695 | Garrido-Trigo et al. (2023), [Nature Communications](https://doi.org/10.1038/s41467-023-40156-6); [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214695) |

Retain the original study attribution and any terms accompanying the provider's files, article supplements and dataset records. Consult the provider when a resource does not state a redistribution license. This code release does not redistribute or relicense those files.

## Gene sets

The expanded interferon-gamma-response background uses the **MSigDB Hallmark 2020** library distributed by Enrichr, with exact bytes pinned in the input manifest. The code applies the manuscript's exclusions at runtime. Cite Liberzon et al. (2015), [Cell Systems](https://doi.org/10.1016/j.cels.2015.12.004), and acknowledge [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/) and [Enrichr](https://maayanlab.cloud/Enrichr/).

MSigDB's applicable releases are distributed under CC BY 4.0, with additional restrictions for certain other collections. The Hallmark resource used here is subject to the [MSigDB license terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp). Copyright belongs to the Broad Institute, Massachusetts Institute of Technology and Regents of the University of California. No KEGG or other enrichment library is used by this workflow. Small explicitly defined gene programmes remain in the source code and Table S1 configuration, with their manuscript definitions.

## Software

Python, R, NumPy, SciPy, pandas, scikit-learn, statsmodels, AnnData, Scanpy, h5py, Matplotlib, Pillow, openpyxl, requests, tabulate, threadpoolctl, dplyr, BLAS/LAPACK, gzip and ripgrep retain their respective licenses. They are installed from their package providers, not vendored into this repository. See `environment.yml`, `requirements-pypi.txt` and `config/environment_versions.json` for the required versions. For Scanpy, cite Wolf et al. (2018), [Genome Biology](https://doi.org/10.1186/s13059-017-1382-0).

The original analysis-file provenance is in `config/source_code_map.json`. Historical filenames identify source code only; those earlier project directories are not runtime dependencies.
