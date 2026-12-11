# Figure and table code index

The from-source path recomputes the score correlations, paired bootstrap contrasts, frozen tumour-state marker percentages, and Atlas-trained external rank transfers from processed expression inputs.

| Manuscript display | Code from repository root | Numerical input or source |
|---|---|---|
| Figs. 1–6 and S1–S8 | `python publication/check_release.py ARCHIVE OUTPUT --figures` | [Plotting guide](../publication/plots/README.md) and `Index.csv` in the archive. Use `--select` in the prepared analysis directory for individual figures. |
| Fig. 1a | `publication/plots/draw_figures.py` | `results/cohort_flow_verified.csv`, `results/external_rna_flow.csv` and the four fixed schematic symbols |
| Fig. 2c and Fig. 5c | `publication/plots/check_display_data.py` and `publication/plots/reproduce_figure5f.py` | `rna/sensitivity.csv` and the two pair tables in `figures/figure5f_pairs/` |
| Fig. 3a–d | `publication/plots/figure3.py` and `publication/plots/draw_figures.py` | `figures/source_rows.csv`, keys `Figure_3A` through `Figure_3D`, including both patient differences and equal-study estimates |
| Figs. S1 and S4 | `src/reporting/figures.py`, via the same plotting command | `figures/source_rows.csv`, keys `Figure_S1A` through `Figure_S1E` and `Figure_S4A` through `Figure_S4C` |
| Table 1 | `src/reporting/table_sources.py` and public study accessions | Resource inventory `tables/D01.csv` and the cited source studies |
| Table 2 | `publication/workflow/reports/primary/scripts/rna_identity.py` and `publication/workflow/reports/external_rna/scripts/` | See the four population-specific Table 2 entries in `Index.csv` |
| Tables S1–S4 and A1–A2 | See `Index.csv` by table and the [workflow guide](revision.md) | Gene definitions, clinical measures, tissue protein and paired imaging summaries |
| Tables S5 and S6 | `publication/method/score_sensitivity.py` | `rna/sensitivity.csv`, `rna/fixed_model.csv`, `rna/markers.csv` |

The original workflow index follows.

Each row links a retained result to its numerical code, inputs and source resources. `config/result_index.json` also records exact input-file paths, a complete workflow command and a redraw command for each result. `python run.py steps` lists the dependency order. `all` includes `prepare`, `figures` and `tables`; run these after the three analysis modules if those modules were run separately. Source bytes are pinned in `config/inputs.json`. Fixed layout/definition rows use configuration files; their resource column is empty when no measurements are read.

| Result | Analysis code | Public inputs | Generated inputs or configuration |
|---|---|---|---|
| Figure_1A | `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py` | CRC Atlas; GSE132465; GSE146771; GSE200997 | `results/atlas/manuscript_core_numbers.json`; `config/table1_layout.json` |
| Figure_1B | `src/reporting/prepare.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py` | CRC Atlas; GSE132465; GSE146771; GSE200997 | `results/atlas/manuscript_core_numbers.json`; `results/figure_inputs/figure1_external_summary.tsv` |
| Figure_1C | `src/reporting/prepare.py`; `src/rna/depth_standardization.py` | CRC Atlas | `results/figure_inputs/figure1_depth_summary.tsv` |
| Figure_1D | `src/rna/context.py` | CRC Atlas | `results/context/rna_within_summary.tsv` |
| Figure_2A | `src/rna/context.py` | CRC Atlas | `results/context/rna_context_summary.tsv` |
| Figure_2B | `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/conditional_summary.tsv` |
| Figure_2C | `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/conditional_studies.tsv` |
| Figure_2D | `src/rna/sensitivity.py` | CRC Atlas | `results/context/rna_context_sensitivity_summary.tsv` |
| Figure_2E | `src/rna/components.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/rna/component_summary.tsv` |
| Figure_3A | `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_patient_effects.tsv`; `results/matching_spatial/rna_summary.tsv` |
| Figure_3B | `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_summary.tsv` |
| Figure_3C | `src/rna/additional_sources.py` | CRC Atlas | `results/context/additional_source_relationship_summary.tsv` |
| Figure_3D | `src/rna/raw_counts.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/replication/primary_eight_comparisons.tsv` |
| Figure_3E | `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_studies.tsv`; `results/refined/rna/held_out_summary.tsv` |
| Figure_4A | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_spatial_cells.tsv.gz` |
| Figure_4B | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_spatial_cells.tsv.gz` |
| Figure_4C | `src/protein/identity_and_magnitude.py`; `src/protein/neighborhoods.py`; `src/protein/panel_sensitivity.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_panel_summary.tsv`; `results/matching_spatial/protein_summary.tsv`; `results/refined/protein/anchor_diagnostic_summary.tsv` |
| Figure_4D | `src/protein/classification.py` | Matusiak 2024 CODEX | `results/context/protein_correlation_summary.tsv` |
| Figure_4E | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| Figure_5A | `src/protein/identity_and_magnitude.py` | Matusiak 2024 CODEX | `results/refined/protein/quartile_patients.tsv` |
| Figure_5B | `src/protein/identity_and_magnitude.py` | Matusiak 2024 CODEX | `results/refined/protein/quartile_patients.tsv`; `results/refined/protein/quartile_summary.tsv` |
| Figure_5C | `src/protein/classification.py`; `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_summary.tsv`; `results/matching_spatial/protein_summary.tsv` |
| Figure_5D | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| Figure_5E | `src/protein/sensitivity.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_sensitivity_summary.tsv` |
| Figure_6A | `src/clinical/longitudinal.py`; `src/reporting/prepare.py` | GSE236581 | `results/figure_inputs/figure4_clinical_associations.tsv` |
| Figure_6B | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_alignment_associations.tsv` |
| Figure_6C | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_alignment_associations.tsv` |
| Figure_6D | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_lineage_patient_deltas.tsv` |
| Figure_6E | `src/clinical/compartment_contrasts.py` | GSE236581 | `results/context/clinical_dependent_lineage_contrasts.tsv` |
| Figure_6F | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py` | GSE236581 | `results/refined/clinical/baseline_sensitivity.tsv` |
| Figure_S1A | `src/reporting/prepare.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py` | CRC Atlas; GSE132465; GSE146771; GSE200997 | `results/atlas/manuscript_core_numbers.json`; `results/figure_inputs/figure1_external_summary.tsv`; `results/figure_inputs/figure1_study_effects.tsv` |
| Figure_S1B | `src/reporting/prepare.py`; `src/rna/depth_standardization.py` | CRC Atlas | `results/figure_inputs/figureS1_depth_studies.tsv` |
| Figure_S1C | `src/reporting/prepare.py`; `src/rna/lineage_decomposition.py` | CRC Atlas | `results/figure_inputs/figure1_lineage_components.tsv` |
| Figure_S1D | `src/reporting/prepare.py`; `src/rna/states.py` | CRC Atlas | `results/figure_inputs/figureS2_state_support.tsv` |
| Figure_S1E | `src/reporting/prepare.py`; `src/rna/states.py` | CRC Atlas | `results/figure_inputs/figure2_state_decomposition.tsv` |
| Figure_S2A | `src/reporting/prepare.py`; `src/rna/normalization.py` | CRC Atlas | `results/figure_inputs/figureS3_normalization.tsv` |
| Figure_S2B | `src/rna/context.py` | CRC Atlas | `results/context/rna_within_summary.tsv` |
| Figure_S2C | `src/rna/sensitivity.py` | CRC Atlas | `results/context/rna_context_sensitivity_summary.tsv` |
| Figure_S2D | `src/rna/sensitivity.py` | CRC Atlas | `results/context/rna_context_sensitivity_summary.tsv` |
| Figure_S2E | `src/rna/components.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/rna/component_summary.tsv` |
| Figure_S2F | `src/rna/context.py` | CRC Atlas | `results/context/rna_between_summary.tsv`; `results/context/rna_within_summary.tsv` |
| Figure_S3A | `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_matching_balance.tsv` |
| Figure_S3B | `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_coverage.tsv` |
| Figure_S3C | `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_studies.tsv`; `results/refined/rna/held_out_summary.tsv` |
| Figure_S3D | `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_studies.tsv` |
| Figure_S4A | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| Figure_S4B | `src/protein/neighborhoods.py`; `src/protein/panel_sensitivity.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_panel_summary.tsv`; `results/matching_spatial/protein_summary.tsv` |
| Figure_S4C | `src/protein/identity_and_magnitude.py` | Matusiak 2024 CODEX | `results/refined/protein/anchor_diagnostic_phenotypes.tsv` |
| Figure_S5A | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| Figure_S5B | `src/protein/neighborhoods.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| Figure_S5C | `src/protein/classification.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_summary.tsv` |
| Figure_S5D | `src/protein/sensitivity.py` | Matusiak 2024 CODEX | `results/context/protein_spatial_leave_patient_out.tsv` |
| Figure_S5E | `src/protein/classification.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_summary.tsv` |
| Figure_S6A | `src/clinical/longitudinal.py`; `src/reporting/prepare.py` | GSE236581 | `results/figure_inputs/figure4_clinical_associations.tsv` |
| Figure_S6B | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_alignment_associations.tsv` |
| Figure_S6C | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_composition_associations.tsv` |
| Figure_S6D | `src/clinical/lineage_alignment.py` | GSE236581 | `results/context/clinical_direct_delta_correlations.tsv` |
| Figure_S6E | `src/clinical/longitudinal.py`; `src/reporting/prepare.py` | GSE236581 | `results/figure_inputs/figureS5_direct_contrasts.tsv` |
| Figure_S6F | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py` | GSE205506 | `results/refined/clinical/costimulation_patients.tsv` |
| D01 | `src/clinical/inflammation.py`; `src/clinical/longitudinal.py`; `src/data/atlas_metadata.py`; `src/data/clinical.py`; `src/data/discovery.py`; `src/protein/classification.py`; `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/depth_standardization.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py`; `src/rna/states.py` | CRC Atlas; GSE132465; GSE146771; GSE200997; GSE214695; GSE236581; Matusiak 2024 CODEX | `results/source_tables/patient_level_singlecell_paired_deltas.csv`; `results/source_tables/crc_atlas_external_paired_meta_summary.csv`; `results/figure_inputs/figure1_study_effects.tsv`; `results/figure_inputs/figureS1_depth_studies.tsv`; `results/figure_inputs/figure2_macrophage_patient_differences.tsv`; `results/atlas/state_common_support.tsv`; `results/atlas/atlas_study_resources.tsv`; `config/resource_roles.json`; `results/context/protein_marker_gate_definition.tsv`; `results/atlas/ibd_patient_endpoints.tsv`; `results/longitudinal/clinical_patient_frame.tsv`; `data/external_validation/gse236581/S1535610824002344_mmc2_table_s1.xlsx` |
| D02 | `src/data/atlas_metadata.py`; `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/depth_standardization.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py`; `src/rna/states.py` | CRC Atlas; GSE132465; GSE146771; GSE200997 | `results/figure_inputs/figure1_study_effects.tsv`; `results/figure_inputs/figureS1_depth_studies.tsv`; `results/figure_inputs/figure2_macrophage_patient_differences.tsv`; `results/atlas/state_common_support.tsv`; `results/atlas/atlas_study_resources.tsv` |
| D03 | `src/reporting/tables.py` |  | `config/resource_roles.json` |
| D04 | `src/reporting/tables.py`; `src/rna/additional_sources.py` | CRC Atlas | `results/context/additional_source_final_frame.tsv` |
| D05 | `src/reporting/tables.py`; `src/rna/additional_sources.py` | CRC Atlas | `results/context/additional_source_metadata_frame.tsv` |
| D06 | `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/states.py` | CRC Atlas | `results/figure_inputs/figure2_macrophage_summary.tsv`; `results/figure_inputs/table_macrophage_abundance_summary.tsv` |
| D07 | `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/discovery.R`; `src/rna/paired_atlas.py` | CRC Atlas; GSE132465; GSE146771; GSE200997 | `results/figure_inputs/figure1_study_effects.tsv` |
| D08 | `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/lineage_decomposition.py` | CRC Atlas | `results/figure_inputs/figure1_lineage_components.tsv` |
| D09 | `src/reporting/tables.py`; `src/rna/states.py` | CRC Atlas | `results/atlas/state_decomposition_summary.tsv` |
| D10 | `src/reporting/tables.py`; `src/rna/states.py` | CRC Atlas | `results/atlas/state_common_support.tsv` |
| D11 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/state_leave_study_out.tsv` |
| D12 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_within_summary.tsv` |
| D13 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_context_summary.tsv` |
| D14 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_context_patients.tsv` |
| D15 | `src/reporting/tables.py`; `src/rna/states.py` | CRC Atlas | `results/atlas/cxcl9_spp1_hlaii_relationship_summary.tsv` |
| D16 | `src/reporting/tables.py`; `src/rna/normalization.py` | CRC Atlas | `results/atlas/normalization_relationship_summary.tsv` |
| D17 | `src/reporting/tables.py`; `src/rna/sensitivity.py` | CRC Atlas | `results/context/rna_context_sensitivity_summary.tsv` |
| D18 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_between_summary.tsv` |
| D19 | `src/reporting/tables.py`; `src/rna/sensitivity.py` | CRC Atlas | `results/context/rna_sparse_normal_sensitivity.tsv` |
| D20 | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_tissue_matched_summary.tsv` |
| D21 | `src/reporting/tables.py`; `src/rna/additional_sources.py` | CRC Atlas | `results/context/additional_source_relationship_summary.tsv` |
| D22 | `src/reporting/tables.py`; `src/rna/additional_sources.py` | CRC Atlas | `results/context/additional_source_study_effects.tsv` |
| D23 | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_constant_covariates.tsv` |
| D24 | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_coverage.tsv` |
| D25 | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_matching_balance.tsv` |
| D26 | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_patient_effects.tsv` |
| D27 | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_summary.tsv` |
| D28 | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_marker_gate_definition.tsv` |
| D29 | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_patient_holdout_cv.tsv` |
| D30 | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_withheld_spp1_recall.tsv` |
| D31 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_classifier_cv.tsv` |
| D32 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_folr2_measurement_quality.tsv` |
| D33 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_withheld_phenotype_assignment.tsv` |
| D34 | `src/protein/original_sensitivity.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/source_tables/matusiak2024_codex_topology_summary.csv` |
| D35 | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_correlation_summary.tsv` |
| D36 | `src/protein/panel_sensitivity.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_panel_summary.tsv` |
| D37 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_summary.tsv` |
| D38 | `src/protein/sensitivity.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_sensitivity_summary.tsv` |
| D39 | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_neighborhood_summary.tsv` |
| D40 | `src/protein/sensitivity.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_spatial_leave_patient_out.tsv` |
| D41 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_spatial_coverage.tsv` |
| D42 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_tcell_label_markers.tsv` |
| D43 | `src/protein/neighborhoods.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/matching_spatial/protein_patient_effects.tsv` |
| D44 | `src/clinical/longitudinal.py`; `src/reporting/tables.py` | GSE236581 | `results/longitudinal/clinical_associations.tsv` |
| D45 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_alignment_associations.tsv` |
| D46 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_composition_associations.tsv` |
| D47 | `src/clinical/compartment_contrasts.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_dependent_lineage_contrasts.tsv` |
| D48 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_direct_delta_correlations.tsv` |
| D49 | `src/clinical/longitudinal.py`; `src/reporting/tables.py` | GSE236581 | `results/longitudinal/clinical_direct_contrasts.tsv` |
| D50 | `src/clinical/longitudinal.py`; `src/data/clinical.py`; `src/reporting/tables.py` | GSE236581 | `results/longitudinal/clinical_patient_frame.tsv`; `data/external_validation/gse236581/S1535610824002344_mmc2_table_s1.xlsx` |
| D51 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_analysis_coverage.tsv` |
| D52 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_lineage_patient_deltas.tsv` |
| D53 | `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/context/clinical_myeloid_composition.tsv` |
| D54 | `src/clinical/inflammation.py`; `src/reporting/tables.py` | GSE214695 | `results/atlas/ibd_patient_endpoints.tsv` |
| D55 | `src/clinical/inflammation.py`; `src/reporting/tables.py` | GSE214695 | `results/atlas/ibd_sample_flow.tsv` |
| D56 | `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/source_tables/gse205506_response_primary_associations.csv` |
| D57 | `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/source_tables/gse205506_antigen_machinery_core_associations.csv` |
| 18_RNA_backgrounds: Background-adjusted summaries | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/conditional_summary.tsv` |
| 18_RNA_backgrounds: Patient estimates and estimability | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/conditional_patients.tsv` |
| 18_RNA_backgrounds: Study-specific conditional estimates | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/conditional_studies.tsv` |
| 19_RNA_components: Four-component family | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/component_summary.tsv` |
| 19_RNA_components: Patient component estimates and non-estimable reasons | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/component_patients.tsv` |
| 19_RNA_components: Complete original nine inflammatory-component comparisons | `src/reporting/tables.py`; `src/rna/components.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/rna/component_summary.tsv` |
| 20_Study_holdout: Descriptive equal-study performance; no CI or P | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_summary.tsv` |
| 20_Study_holdout: Held-out studies and paired increments | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_studies.tsv` |
| 20_Study_holdout: Held-out patient performance | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_patients.tsv` |
| 20_Study_holdout: Training/test separation | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_folds.tsv` |
| 20_Study_holdout: Fitted model coefficients | `src/reporting/tables.py`; `src/rna/conditional_and_holdout.py` | CRC Atlas; MSigDB Hallmark | `results/refined/rna/held_out_coefficients.tsv` |
| 21_Protein_identity: Selected counts per patient | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/definition_coverage.tsv` |
| 21_Protein_identity: Patient definition intersections / unions | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/definition_overlap.tsv` |
| 21_Protein_identity: Source phenotype assignments: classifiers versus gates | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/definition_phenotype_assignment.tsv` |
| 21_Protein_identity: Selected / excluded lineage-marker profiles; regional all-cell ranks | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/selected_excluded_marker_profiles.tsv` |
| 22_Training_coverage: Fixed diagnostic: remove versus retain phenotype anchors | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/anchor_diagnostic_cv.tsv` |
| 22_Training_coverage: Source phenotype recognition per patient | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/anchor_diagnostic_phenotypes.tsv` |
| 22_Training_coverage: Descriptive FOLR2-HLA-DR diagnostic summaries | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/anchor_diagnostic_summary.tsv` |
| 22_Training_coverage: Patient diagnostic correlations | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/anchor_diagnostic_patient_effects.tsv` |
| 22_Training_coverage: Original main classifier: patient-held-out anchor performance | `src/protein/classification.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_patient_holdout_cv.tsv` |
| 23_Local_T_magnitude: Descriptive high-low difference in percentage points | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/quartile_summary.tsv` |
| 23_Local_T_magnitude: Patient high-low differences | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/quartile_patients.tsv` |
| 23_Local_T_magnitude: Region quartile definitions and coverage | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/quartile_regions.tsv` |
| 23_Local_T_magnitude: Exact neighbour recomputation checks | `src/protein/identity_and_magnitude.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/refined/protein/neighbor_recomputation.tsv` |
| 24_Clinical_baseline: Patient baseline and changes in two compartments | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/refined/clinical/longitudinal_patients.tsv` |
| 24_Clinical_baseline: Descriptive baseline-adjusted associations | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/refined/clinical/baseline_sensitivity.tsv` |
| 24_Clinical_baseline: Stage-specific pseudobulk and gene measurements | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/refined/clinical/patient_stage_values.tsv` |
| 25_Costimulation: Individual post-treatment values and raw counts | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/refined/clinical/costimulation_patients.tsv` |
| 25_Costimulation: Gene presence and pseudobulk detection; not per-cell positivity | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/refined/clinical/costimulation_gene_coverage.tsv` |
| 25_Costimulation: Reproduced four-module exact maxT results | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/refined/clinical/post_treatment_recomputation.tsv` |
| 26_Gene_depth_definitions: Explicit gene sets; original and expanded depth remain distinct | `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/gene_definitions.py` | CRC Atlas; MSigDB Hallmark | `results/refined/gene_depth_definitions.tsv` |
| 26_Gene_depth_definitions: Aligned endpoint memberships | `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas | `results/context/rna_endpoint_definitions.tsv` |
| 27_Raw_count_sensitivity: Eight pre-existing comparisons; overlapping discovery resources | `src/reporting/tables.py`; `src/rna/raw_counts.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/replication/primary_eight_comparisons.tsv` |
| 27_Raw_count_sensitivity: Patient associations and specifications | `src/reporting/tables.py`; `src/rna/raw_counts.py` | CRC Atlas; GSE132465; GSE200997; MSigDB Hallmark | `results/expanded/replication/patient_associations.tsv` |
| 28_Matched_cell_pairs: Original matched-cell pair identifiers; no replacement | `src/reporting/tables.py`; `src/rna/matching.py` | CRC Atlas | `results/matching_spatial/rna_matched_pairs.tsv.gz` |
| Table 1 | `src/clinical/baseline_and_costimulation.py`; `src/clinical/inflammation.py`; `src/clinical/longitudinal.py`; `src/clinical/post_treatment.py`; `src/data/atlas_metadata.py`; `src/data/clinical.py`; `src/data/discovery.py`; `src/protein/classification.py`; `src/protein/identity_and_magnitude.py`; `src/reporting/prepare.py`; `src/reporting/tables.py`; `src/rna/additional_sources.py`; `src/rna/depth_standardization.py`; `src/rna/discovery.R`; `src/rna/matching.py`; `src/rna/paired_atlas.py`; `src/rna/states.py` | CRC Atlas; GSE132465; GSE146771; GSE200997; GSE205506; GSE214695; GSE236581; Matusiak 2024 CODEX | `results/source_tables/patient_level_singlecell_paired_deltas.csv`; `results/source_tables/crc_atlas_external_paired_meta_summary.csv`; `results/figure_inputs/figure1_study_effects.tsv`; `results/figure_inputs/figureS1_depth_studies.tsv`; `results/figure_inputs/figure2_macrophage_patient_differences.tsv`; `results/atlas/state_common_support.tsv`; `results/atlas/atlas_study_resources.tsv`; `config/table1_layout.json`; `results/context/additional_source_relationship_summary.tsv`; `results/matching_spatial/rna_summary.tsv`; `results/refined/protein/definition_coverage.tsv`; `results/context/protein_marker_gate_definition.tsv`; `results/atlas/ibd_patient_endpoints.tsv`; `results/longitudinal/clinical_patient_frame.tsv`; `data/external_validation/gse236581/S1535610824002344_mmc2_table_s1.xlsx`; `results/refined/clinical/costimulation_patients.tsv` |
| Table S1 | `src/reporting/tables.py`; `src/rna/background_scores.py`; `src/rna/gene_definitions.py` | CRC Atlas; MSigDB Hallmark | `config/supplement_layout.json`; `results/expanded/rna/gene_definitions.json` |
| Table S2 | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py`; `src/clinical/longitudinal.py`; `src/data/clinical.py`; `src/reporting/tables.py` | GSE236581 | `config/supplement_layout.json`; `results/longitudinal/clinical_patient_frame.tsv`; `data/external_validation/gse236581/S1535610824002344_mmc2_table_s1.xlsx`; `results/refined/clinical/longitudinal_patients.tsv` |
| Table S3 | `src/clinical/inflammation.py`; `src/reporting/tables.py` | GSE214695 | `config/supplement_layout.json`; `results/atlas/ibd_comparison_summary.tsv` |
| Table S4 | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `config/supplement_layout.json`; `results/source_tables/gse205506_response_primary_associations.csv`; `results/source_tables/gse205506_antigen_machinery_core_associations.csv`; `results/refined/clinical/costimulation_patients.tsv` |
| Graphical abstract | `src/protein/identity_and_magnitude.py`; `src/protein/neighborhoods.py`; `src/reporting/graphical_abstract.py`; `src/reporting/tables.py`; `src/rna/context.py` | CRC Atlas; Matusiak 2024 CODEX | `results/context/rna_context_summary.tsv`; `results/matching_spatial/protein_summary.tsv`; `results/refined/protein/quartile_summary.tsv` |
| 17_Analysis_index | `src/reporting/tables.py` |  | `docs/analysis_index.tsv` |
| 29_Figure_locations | `src/reporting/figures.py`; `src/reporting/tables.py` | CRC Atlas; GSE132465; GSE146771; GSE200997; GSE205506; GSE214695; GSE236581; MSigDB Hallmark; Matusiak 2024 CODEX | `publication/panel_manifest.json`; `publication/plotted_source_records.json` |
| 30_Figure_values | `src/reporting/figures.py`; `src/reporting/tables.py` | CRC Atlas; GSE132465; GSE146771; GSE200997; GSE205506; GSE214695; GSE236581; MSigDB Hallmark; Matusiak 2024 CODEX | `publication/plotted_source_records.json` |
| 31_Post_treatment_patients | `src/clinical/baseline_and_costimulation.py`; `src/clinical/post_treatment.py`; `src/reporting/tables.py` | GSE205506 | `results/refined/clinical/costimulation_patients.tsv` |
| 32_Baseline_associations | `src/clinical/baseline_and_costimulation.py`; `src/clinical/lineage_alignment.py`; `src/reporting/tables.py` | GSE236581 | `results/refined/clinical/baseline_sensitivity.tsv` |
| Additional file 3: original eight-target BH family | `src/reporting/tables.py`; `src/rna/paired_atlas.py` | CRC Atlas | `results/source_tables/crc_atlas_external_paired_meta_summary.csv` |
| Additional file 3: Figure S5d patient display index | `src/protein/sensitivity.py`; `src/reporting/tables.py` | Matusiak 2024 CODEX | `results/context/protein_spatial_leave_patient_out.tsv` |
