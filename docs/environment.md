# Environment and runtime

The supplied Conda configuration uses the actual project versions, preserving Conda numerical libraries and the PyPI NumPy/scikit-learn distributions. Exact Conda builds are retained for Python, SciPy and the BLAS/LAPACK libraries. `requirements-pypi.txt` pins the directly used PyPI packages. The only directly used R add-on is dplyr 1.2.1; it is installed inside the project Conda environment, not a user R library.

The validated host is Linux x86_64. `gzip` and `rg` must be available for streaming the clinical sparse matrix. All subprocesses inherit the active Conda executable paths. The runner checks Python, R and directly used package versions before analysis. Neither the runner nor the analysis scripts install software.

Create a new environment with `conda env create -f environment.yml`. Use the configured package mirrors for your host (the development host uses Tsinghua mirrors). Installation and data requests must be direct; clear proxy environment variables. Do not update a protected existing research environment. New-environment installation has not been exercised during this delivery; validation uses the existing, unchanged project environment.

Classifiers at the frozen probability cutoffs depend on floating-point execution. Two numerical-library threads reproduce the current patient-held-out classifiers. The older direct-protein sensitivity uses 32 threads. Both its full and feature-reduced classifiers are verified under this setting. The runner applies the stage-specific settings and records them in the execution log. Do not substitute another BLAS implementation or silently upgrade packages when performing strict reference comparison.

Peak memory depends on the matrix reader and decompression; use a workstation with sufficient RAM and disk for the deposited matrices plus uncompressed working files. The Atlas is read in windows instead of loading its full 30.9-GB file into memory. Extracted GSE205506 matrices, sparse-count subsets and clinical caches are generated under the selected output directory. The local source files are never edited.
