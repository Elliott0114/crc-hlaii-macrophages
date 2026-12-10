# Reproducing the revised analyses

Run these commands from the repository root in the environment described in the README. Use paths outside the checkout for inputs and outputs. Each command requires a new output directory. The commands read local files and write results after a successful run. The original `rna`, `clinical` and `all` tasks still produce the inputs used by the September analysis.

| Analysis | Inputs | Principal outputs |
|---|---|---|
| `atlas` | Output of `python run.py rna` | `conditional_summary.csv`, `component_summary.csv`, `leave_one_study_out_summary.csv`, `variance_partition.csv`, `programme_cv_summary.csv`, `matched_control_comparison.csv` |
| `external-rna` | Six external files plus the original gene definitions | Coverage, patient-level fits and full model summaries for GSE294300, GSE302903 and its nested clinical-table subset |
| `spatial` | Released Matusiak CODEX expression/centroid file and region metadata | `primary_neighbourhood_contrasts.csv`, `spatial_scale_region.csv`, `spatial_scale_summary.csv` |
| `clinical-validation` | Output of `python run.py clinical` and two published PICC supplements | `picc_continuous_regression.csv` |
| `replay` | CRC_macrophage_HLA-II_supporting_data.zip | `atlas_rna.csv`, `heldout_HLAII.csv`, `state_four_stages.csv`, `state_paired_differences.csv`, `frozen_neighbourhood.csv`, `clinical_correlations.csv`, `clinical_influence.csv` |

### Running the analyses

Set `ORIGINAL` to the output root used for the original workflows. The four private paths below can be chosen independently. The [input manifest](../config/revision_inputs.json) gives public download URLs, local filenames, byte counts, checksums and the name of the source clinical worksheet archive. The original `download` command covers the original resource list. Obtain the additional external files listed under each revision task and save them under the indicated local names.

```bash
ORIGINAL=/path/to/original-run
INPUTS=/path/to/revision-inputs
SUPPLEMENT=/path/to/CRC_macrophage_HLA-II_supporting_data.zip
OUT=/path/to/revision-output

python run.py revision atlas --original-run "$ORIGINAL" --out-dir "$OUT/atlas"
python run.py revision external-rna --inputs "$INPUTS/external-rna" \
  --definitions "$ORIGINAL/results/expanded/rna/gene_definitions.json" --out-dir "$OUT/external-rna"
python run.py revision spatial --inputs "$INPUTS/spatial" --out-dir "$OUT/spatial"
python run.py revision clinical-validation --original-run "$ORIGINAL" \
  --inputs "$INPUTS/clinical-validation" --out-dir "$OUT/clinical-validation"
python run.py revision replay --supplement "$SUPPLEMENT" --out-dir "$OUT/replay"
```

The two GEO cohorts can be fitted without an Atlas run by passing `--definitions "$SUPPLEMENT"`. This reads the programme definitions from the ZIP. `replay` reads six checksum-verified CSVs directly from the ZIP. The input manifest pins their contents independently of ZIP compression. The PICC command also uses PyMuPDF 1.28.2 to recover tables from the trial supplement. To run that command in a new reproduction environment, install the optional reader there with `python -m pip install PyMuPDF==1.28.2`.

For a quick installation check using synthetic data, run `python -m unittest discover -s tests -p test_revision.py`. It exercises paired state comparisons, tied pathological responses and exclusion of the central cell from spatial neighbourhoods.

### Signed regulator scores

Use the original RNA outputs and the human DoRothEA network in addition to the data archive. Obtain 'data/dorothea_hs.rda' from the saezlab/dorothea repository at commit 396d63b8187b479eb91770290a81e0e366c316b8. The refit checks the file against the SHA-256 value in 'sensitivity/environment.json'. It requires Rscript on the path. Run from the repository root, with ORIGINAL, INPUTS, SUPPLEMENT and OUT as above.

~~~bash
python publication/method/refit_regulons.py --archive "$SUPPLEMENT" \
  --dorothea "$INPUTS/dorothea_hs.rda" \
  --atlas-dir "$ORIGINAL/results/atlas" \
  --cell-values "$ORIGINAL/results/refined/rna/cell_values.tsv.gz" \
  --out "$OUT/regulons"
~~~

The script reconstructs the signed targets from confidence levels A and B, checks the cell and gene mapping, fits the within-patient models, and compares the target ledger and study-level summary against the archive. The patient-level fits are generated locally. The separate check in publication/method/check_regulon_holm.py only verifies the multiple-testing correction from the reported P values.

### Interpreting the outputs

The October submission included the two three-gene scores, RNA endpoints, background-adjusted models, testing families and primary macrophage definitions. During revision, the authors added independent tumour series, separate held-study programme increments and matched controls, target-excluded state comparisons and anatomical conditioning. The retrieved score-definition script precedes the association output in the same run. The available record documents within-run ordering. See `model_checks/score_chronology_checked.tsv` in the data archive for the dated records.

- **Atlas RNA.** The input frame contains 26,110 tumour macrophages from 51 patients in nine studies. Cell keys, total counts, background depth, scores and individual genes are checked against the count matrix. Partial rank correlations are estimated within patients, combined on the Fisher scale with equal study weights, and returned on the correlation scale. The component table includes both scores and their six individual genes for the original population and the independent low-monocyte-marker gate. The original conditional table uses seed 20260920 and preserves the four-test Holm family for the fully adjusted programme/endpoint comparisons. The revision component and study-omission tables use seed 42. Source roles and overlap for the Atlas, additional patients and reprocessed studies are recorded in `sources/` in CRC_macrophage_HLA-II_supporting_data.zip.
- **Variation and prediction.** The five-programme commonality partition uses all subsets above the SPP1, CXCL9 and background-depth covariates. The held-study analysis reports paired increments for FOLR2-related, inflammatory and joint models with 1,000 refitted study/patient bootstrap draws. Control genes are matched on training-study expression and detection, with 100 sets per fold. The matched-control quantiles describe this control distribution. The variance partition and within-tumour effects use 20,000 biological-unit draws.
- **External RNA.** GSE294300 uses the 18 in-house tumour libraries and deposited cell list. For GSE302903 the full GEO series and patients also listed in the publication's clinical table are reported separately. The latter is a subset of the same series. Coverage tables give the cell counts. Patient tables include reasons for non-estimable fits. Cohort intervals resample patients. The six-gene HLA-II RNA module and the DR secondary endpoint are specified in the original definitions.
- **Spatial.** The classifier holds out each patient in turn. The primary comparison uses within-region HLA-DR quartiles and the 20 nearest non-self cells. Anatomical conditioning compares the same supported cells within grid and epithelial-distance strata. Regions are averaged within patient. The geometry tables also report 10/20/40 neighbours, rotated grids, CD3 components and 32 non-overlapping selections. Distance to labelled epithelium is a proxy. The fresh classifier fit has 9,296 supported quartile cells. The frozen fit used for the manuscript has 9,297. `spatial` reproduces the public-input refit and `replay` reproduces the manuscript estimates. In `frozen_neighbourhood.csv` the sign-flip test uses patients as units.
- **Macrophage states.** `replay` starts with the frozen within-patient A, B and C estimates. The four stages distinguish the full population, common patients, supported cells in those patients (B), and state adjustment using exactly those same cells (C). The interval for C minus B uses synchronous resampling. The multi-state external subsets with fewer than ten patients are reported descriptively. State model training and cell-level fits are documented separately in the companion scripts below.
- **Clinical comparisons.** `replay` uses the supplied paired expression changes to recompute correlations with regression in whole myeloid cells and the macrophage lineage, plus their dependent correlation difference for all 20 patients and the common 10. The differences use the original 97.5% paired intervals. `clinical-validation` separately links GSE205506/PICC paired tumour expression to trial pathology, cross-checks the lesion in two pathology tables and tests Spearman correlations with all distinct allocations of the observed tied responses. The result includes the number of estimable bootstrap draws. The clinical six-chain endpoint is the mean of DRA/DRB1, DPA1/DPB1 and DQA1/DQB1 log expression.

### Checking the data archive

Use Python 3.11 or later in the project environment. From the repository root run

    python publication/check_release.py /path/to/CRC_macrophage_HLA-II_supporting_data.zip /path/to/new-output --figures

This verifies the manifest and six pinned inputs, replays the seven summaries, checks numerical plotting inputs and both matched-pair calculations, and redraws Fig. 3A–D and Figs. S2, S3, S5, S6, S7 and S8 in `new-output/art`. Omit --figures for numerical checks alone. It combines the data and source files in new-output/analysis, restoring shared paths from publication/layout.json. Use that directory for the instructions below. The command can run without network access. It does not refit the cohorts. The original workflow is retained for provenance. Its historical workbook and panel numbers apply only to that workflow.

| Topic | In the analysis directory |
|---|---|
| Current tables, panels, selection rules and models | Index.csv |
| Parameters, gene definitions and cohort membership | method/ and sources/ |
| State coverage and within-state estimates | workflow/reports/cell_states/scripts/ |
| RNA, protein and tissue decomposition | workflow/reports/primary/ and src/rna/states.py (repository root) |
| Eligibility and variance partition | model_checks/ |
| Invasive front, ambient RNA and local exchange | workflow/companion/invasive_front/ and sensitivity/REPLAY.md |
| CPTAC, PICC and tissue reconstruction | external_validation_followup/REPRODUCE.md |
| Public spatial inputs and local matches | method/spatial_reproduction.md and method/figure5f.md |
| Replotted panels, stable source keys and untouched original artwork | plots/README.md |

Original microscopy remains with the authors of the source dataset. Reconstructed territories show a separate segmentation. CPTAC measurements are tissue-level. Public-source refits require separate downloads and the listed software versions.

### Additional analyses

For the companion Atlas preparation, start in a fresh analysis directory created by the checker. Link the original RNA run's results as shown below. Use absolute paths for both inputs. The historical five-gene instructions in followup_results/README.md use a separate working directory.

```bash
ln -s "$ORIGINAL/results" workflow/results
export CRC_ATLAS_H5AD=/path/to/crc_atlas_core_czi.h5ad
python workflow/reports/primary/scripts/prepare_data.py
```

The checker combines the repository with the data archive under the chosen output directory. Use the paths in the table above relative to its analysis directory. The six pinned inputs support the summary checks. Re-estimation from source measurements requires the original cohorts and the software specified in the relevant guide.

- Follow-up RNA and clinical analyses are described in followup_results/README.md. These include the historical score, PICC imaging, barcode checks and the single-library ambient RNA sensitivity.
- For the target-excluded state analysis, use workflow/reports/cell_states/inputs/frozen_protocol.json and excluded_symbols.csv. The state workflow generates the allowed feature list and excluded aliases from the source matrices. In the adjacent scripts directory run prepare_features.py, fit_states.py, estimate.py, multistate_coverage.py and validate.py. The source runs must supply the study-specific cell tables listed in shared.py and the two GEO archives in workflow/reports/external_rna/downloads/. Set CRC_ATLAS_H5AD to the absolute path of crc_atlas_core_czi.h5ad before running prepare_data.py or prepare_features.py. The check of the data archive alone does not train the state model.
- For primary and supplementary artwork use plots/README.md. For the tissue proteomics and reconstructed field analyses use external_validation_followup/REPRODUCE.md. Obtain licensed material directly from the providers.

### Score, study and endpoint sensitivities

This repository documents the analysis workflows, column definitions, and verification checks supporting the macrophage score sensitivity, state marker, and external fixed-model transfer outputs in Figure 2c and Tables S5 and S6. Execution is organised into a from-source regeneration path on processed study inputs and a separate set of seven summary checks run on six fixed inputs.

Effect tables evaluate original three-gene inflammatory and FOLR2 scores across original and strict low-monocyte gates, equal-patient Fisher z reweighting, and nine strict omissions. Exploratory contrasts substitute mean log-normalised S100A8 and S100A9 or, in Atlas cells, test the three-gene score against mean HLA-DRA, HLA-DRB1, HLA-DPA1, and HLA-DPB1 transcripts excluding CD74 and CIITA, keeping original cells, eligibility, depth, and the three-gene covariate for FOLR2. Paired rho differences in identical patients and cells use 20,000 hierarchical study-patient bootstraps for pointwise 95% intervals without new multiplicity claims or establishing antigen presentation function.

Frozen study-specific summaries cover 27 original three-state tumour profiles, not paired four-state sets, numbered by study without new subtyping. Markers are shown as percentages with >0 measured UMI across all originally labelled macrophages before the strict gate for C1QA, FOLR2, SPP1, FCN1, S100A8, S100A9, IL1B, and HLA-DRA. Nine states under 20 cells show counts without identity.

Fixed-model external transfer refits M1, M1+inflammatory, M1+FOLR2, and M2 on all 51 Atlas patients weighted equally by study, then patient, then cell, applying unchanged coefficients to centred within-patient ranks of strictly gated low-monocyte external cells. Patient means and 20,000 paired external patient bootstraps are conditional on the fixed training fit without estimating training uncertainty. Targets are expression ranks rather than clinical prediction or antigen presentation function, distinguishing fitted relationships from original signatures.

Run this source-based route on Linux with the repository environment. Start from the original source downloads and the output of `python run.py all` (see the repository README), the Atlas H5AD and the external RNA downloads in `config/revision_inputs.json`. First use `publication/check_release.py` to unpack a matching archive into a fresh directory. In that directory set `ORIGINAL`, `INPUTS` and `CRC_ATLAS_H5AD` to the absolute locations described above, then run from its `analysis/` subdirectory:

```bash
export CRC_ATLAS_H5AD
ln -s "$ORIGINAL/results" workflow/results
PRIMARY=workflow/reports/primary
EXTERNAL=workflow/reports/external_rna
STATES=workflow/reports/cell_states
mkdir -p "$STATES/cache" "$STATES/models" "$STATES/results" "$EXTERNAL/results" "$EXTERNAL/provenance"
ln -s "$INPUTS/external-rna" "$EXTERNAL/downloads"
python "$PRIMARY/scripts/prepare_data.py"
python "$PRIMARY/scripts/rna_identity.py"
python "$PRIMARY/scripts/reproduce.py"
python "$PRIMARY/scripts/rna_crossvalidation.py"
python "$EXTERNAL/scripts/external_rna.py"
python "$EXTERNAL/scripts/external_second_cohort.py"
python "$STATES/scripts/prepare_features.py"
python "$STATES/scripts/fit_states.py"
python method/score_sensitivity.py --atlas "$PRIMARY/results/rna" --external "$EXTERNAL/results" \
  --states "$STATES/results" --out refitted_scores
```

The same final command can take previously generated cell-level inputs. Check them against `sources/numerical_input_checksums.csv` where available. The script independently checks every held-out patient's reference and augmented model scores against the original folds. The generated `sensitivity.csv`, `fixed_model.csv` and `markers.csv` correspond to the three archived `rna/` tables. Patient-level outputs are generated locally. No new biological state assignments are made by this last command.

The paired Atlas table is `$ORIGINAL/results/source_tables/crc_atlas_external_paired_patient_deltas.csv.gz`. Both preparation and eligibility checks use this file. The 77 paired patients include 51 in the primary analysis.

For the clinical checks, start in a fresh combined `analysis/` directory on Linux. Use the same original output root, including the clinical matrices under `data/`. Run:

```bash
ln -s "$ORIGINAL/results" workflow/results
ln -s "$ORIGINAL/data" workflow/data
PYTHONPATH="$PWD/workflow/reports/primary/scripts" python workflow/reports/primary/models/clinical.py
python workflow/reports/sensitivity/scripts/clinical_context.py
python workflow/reports/sensitivity/scripts/clinical_composition.py
```

The separate PICC imaging instructions in `followup_results/README.md` copy two input tables into a private working directory. Keep that layout for those scripts.

For Fig. 6e, select `Figure panel = Figure_6E` and `endpoint = delta_heterodimer` in `figures/source_rows.csv` (row 311 including the header). The reported difference uses the paired 97.5% bounds. The independent calculation in `results/reported_and_recalculated.csv` uses a separate bootstrap stream.
