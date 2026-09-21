#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE)

root <- normalizePath(Sys.getenv("CRC_HLAII_OUTPUT"), mustWork=TRUE)

table_dir <- file.path(root, "results", "source_tables")
report_dir <- file.path(root, "reports")
figure_dir <- file.path(root, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

targets <- c("CSF1R", "MMP9", "S100A9", "CXCL8", "SPP1", "PADI4", "ARG1", "CXCR2")
lead_targets <- c("CSF1R", "MMP9")
primary_min_cells <- 20L
primary_gse200997_gate <- 0.05
primary_bootstrap_iterations <- 10000L
sensitivity_bootstrap_iterations <- 2000L
base_seed <- 20260710L

global_boundary <- paste(
  "Patient-level single-cell aggregation treats paired patients, not cells, as the biological units.",
  "Detection-prevalence differences are cross-platform robust summaries rather than formal count-model differential expression.",
  "They do not establish causal regulation, tissue protein localization, treatment response, target engagement, binding, efficacy, safety, or clinical actionability."
)

required_file <- function(path) {
  if (!file.exists(path)) stop("Required input is missing: ", path)
  path
}

ensure_targets <- function(data) {
  for (gene in setdiff(targets, names(data))) data[[gene]] <- NA_real_
  data[, targets, drop = FALSE]
}

seed_from <- function(...) {
  key <- paste(..., collapse = "|")
  as.integer((base_seed + sum(utf8ToInt(key)) * 104729) %% .Machine$integer.max)
}

read_gse132465 <- function() {
  expression <- read.csv(
    required_file(file.path(root, "results", "gse132465_marker_preflight", "extracted_marker_counts.csv")),
    check.names = FALSE
  )
  annotation <- read.delim(
    gzfile(required_file(file.path(root, "data", "metadata_cache", "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"))),
    check.names = FALSE
  )
  names(expression)[1] <- "cell_id"
  names(annotation)[1] <- "cell_id"
  keep <- annotation$Cell_type == "Myeloids" & annotation$Class %in% c("Tumor", "Normal")
  annotation <- annotation[keep, c("cell_id", "Patient", "Class"), drop = FALSE]
  idx <- match(annotation$cell_id, expression$cell_id)
  if (anyNA(idx)) stop("GSE132465 expression/annotation join is incomplete")
  values <- ensure_targets(expression[idx, , drop = FALSE])
  data.frame(
    dataset = "GSE132465",
    patient_id = annotation$Patient,
    condition = annotation$Class,
    myeloid_gate_score = 1,
    values,
    check.names = FALSE
  )
}

read_gse146771 <- function() {
  expression <- read.csv(
    required_file(file.path(root, "results", "gse146771_marker_preflight", "extracted_marker_tpm.csv")),
    check.names = FALSE
  )
  annotation <- read.delim(
    gzfile(required_file(file.path(root, "data", "metadata_cache", "GSE146771_CRC.Leukocyte.10x.Metadata.txt.gz"))),
    check.names = FALSE
  )
  keep <- grepl("Myeloid", annotation$Global_Cluster, ignore.case = TRUE) & annotation$Tissue %in% c("T", "N")
  annotation <- annotation[keep, c("CellName", "Sample", "Tissue"), drop = FALSE]
  idx <- match(annotation$CellName, expression$matrix_cell_id)
  if (anyNA(idx)) stop("GSE146771 expression/annotation join is incomplete")
  values <- ensure_targets(expression[idx, , drop = FALSE])
  data.frame(
    dataset = "GSE146771",
    patient_id = annotation$Sample,
    condition = ifelse(annotation$Tissue == "T", "Tumor", "Normal"),
    myeloid_gate_score = 1,
    values,
    check.names = FALSE
  )
}

read_gse200997 <- function() {
  cells <- read.csv(
    gzfile(required_file(file.path(root, "results", "gse200997_external_validation", "cell_level_scores.csv.gz"))),
    check.names = FALSE
  )
  target_cols <- paste0("target_", targets)
  missing <- setdiff(c("samples", "Condition", "marker_myeloid", target_cols), names(cells))
  if (length(missing)) stop("GSE200997 cell-level table is missing: ", paste(missing, collapse = ", "))
  values <- cells[, target_cols, drop = FALSE]
  names(values) <- targets
  data.frame(
    dataset = "GSE200997",
    patient_id = sub("^[BT]_", "", cells$samples),
    condition = cells$Condition,
    myeloid_gate_score = cells$marker_myeloid,
    values,
    check.names = FALSE
  )
}

cell_data <- bind_rows(read_gse132465(), read_gse146771(), read_gse200997())

build_paired_deltas <- function(min_cells = primary_min_cells, gse200997_gate = primary_gse200997_gate) {
  selected <- cell_data %>%
    filter(
      condition %in% c("Tumor", "Normal"),
      dataset != "GSE200997" | myeloid_gate_score > gse200997_gate
    )

  rows <- vector("list", length(targets))
  for (i in seq_along(targets)) {
    gene <- targets[[i]]
    summarized <- selected %>%
      group_by(dataset, patient_id, condition) %>%
      summarise(
        n_cells = n(),
        detection_fraction = mean(.data[[gene]] > 0, na.rm = TRUE),
        mean_expression = mean(.data[[gene]], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(target_gene = gene)

    tumor <- summarized %>%
      filter(condition == "Tumor") %>%
      select(dataset, patient_id, target_gene, n_tumor_cells = n_cells,
             tumor_detection_fraction = detection_fraction, tumor_mean_expression = mean_expression)
    normal <- summarized %>%
      filter(condition == "Normal") %>%
      select(dataset, patient_id, target_gene, n_normal_cells = n_cells,
             normal_detection_fraction = detection_fraction, normal_mean_expression = mean_expression)

    rows[[i]] <- inner_join(tumor, normal, by = c("dataset", "patient_id", "target_gene")) %>%
      filter(n_tumor_cells >= min_cells, n_normal_cells >= min_cells) %>%
      mutate(
        detection_delta_tumor_minus_normal = tumor_detection_fraction - normal_detection_fraction,
        expression_delta_tumor_minus_normal = tumor_mean_expression - normal_mean_expression,
        minimum_cells_per_condition = min_cells,
        gse200997_myeloid_gate_threshold = gse200997_gate,
        claim_boundary = global_boundary
      )
  }
  bind_rows(rows)
}

bootstrap_mean_ci <- function(values, n_boot = 5000L, seed = base_seed) {
  values <- values[is.finite(values)]
  if (!length(values)) return(c(low = NA_real_, high = NA_real_))
  if (length(values) == 1L) return(c(low = values, high = values))
  set.seed(seed)
  boot <- replicate(n_boot, mean(sample(values, length(values), replace = TRUE)))
  stats::quantile(boot, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
}

summarize_datasets <- function(paired, n_boot = 5000L) {
  valid <- paired[is.finite(paired$detection_delta_tumor_minus_normal), , drop = FALSE]
  keys <- unique(valid[, c("dataset", "target_gene")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    dataset <- keys$dataset[[i]]
    gene <- keys$target_gene[[i]]
    values <- valid$detection_delta_tumor_minus_normal[
      valid$dataset == dataset & valid$target_gene == gene
    ]
    values <- values[is.finite(values)]
    ci <- bootstrap_mean_ci(values, n_boot, seed_from("dataset", dataset, gene, n_boot))
    nonzero <- values[values != 0]
    sign_p <- if (length(nonzero)) {
      binom.test(sum(nonzero > 0), length(nonzero), p = 0.5, alternative = "greater")$p.value
    } else {
      1
    }
    wilcox_p <- if (length(values) >= 2L && any(values != 0)) {
      suppressWarnings(wilcox.test(values, mu = 0, alternative = "greater", exact = FALSE)$p.value)
    } else {
      1
    }
    data.frame(
      dataset = dataset,
      target_gene = gene,
      n_paired_patients = length(values),
      mean_detection_delta = mean(values),
      median_detection_delta = median(values),
      sd_detection_delta = if (length(values) > 1L) sd(values) else NA_real_,
      bootstrap_ci_low = ci[[1]],
      bootstrap_ci_high = ci[[2]],
      positive_patient_fraction = mean(values > 0),
      paired_cohens_dz = if (length(values) > 1L && sd(values) > 0) mean(values) / sd(values) else NA_real_,
      one_sided_sign_p = sign_p,
      one_sided_wilcoxon_p = wilcox_p,
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows(rows)
  out$sign_fdr_bh <- p.adjust(out$one_sided_sign_p, method = "BH")
  out$wilcoxon_fdr_bh <- p.adjust(out$one_sided_wilcoxon_p, method = "BH")
  out$claim_boundary <- global_boundary
  out
}

hierarchical_bootstrap <- function(paired_target, n_boot, seed) {
  values_by_dataset <- split(
    paired_target$detection_delta_tumor_minus_normal,
    paired_target$dataset
  )
  values_by_dataset <- lapply(values_by_dataset, function(x) x[is.finite(x)])
  values_by_dataset <- values_by_dataset[lengths(values_by_dataset) > 0]
  dataset_names <- names(values_by_dataset)
  if (!length(dataset_names)) return(rep(NA_real_, n_boot))
  set.seed(seed)
  replicate(n_boot, {
    sampled_datasets <- sample(dataset_names, length(dataset_names), replace = TRUE)
    sampled_means <- vapply(sampled_datasets, function(ds) {
      values <- values_by_dataset[[ds]]
      mean(sample(values, length(values), replace = TRUE))
    }, numeric(1))
    mean(sampled_means)
  })
}

summarize_meta <- function(paired, n_boot = primary_bootstrap_iterations) {
  rows <- lapply(targets, function(gene) {
    sub <- paired[paired$target_gene == gene, , drop = FALSE]
    sub <- sub[is.finite(sub$detection_delta_tumor_minus_normal), , drop = FALSE]
    dataset_means <- tapply(sub$detection_delta_tumor_minus_normal, sub$dataset, mean, na.rm = TRUE)
    dataset_means <- dataset_means[is.finite(dataset_means)]
    boot <- hierarchical_bootstrap(sub, n_boot, seed_from("meta", gene, n_boot))
    ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
    probability_positive <- mean(boot > 0, na.rm = TRUE)
    data.frame(
      target_gene = gene,
      n_datasets = length(dataset_means),
      n_paired_patients = length(unique(paste(sub$dataset, sub$patient_id, sep = ":"))),
      dataset_balanced_mean_delta = mean(dataset_means),
      hierarchical_bootstrap_ci_low = ci[[1]],
      hierarchical_bootstrap_ci_high = ci[[2]],
      bootstrap_probability_positive = probability_positive,
      positive_dataset_count = sum(dataset_means > 0),
      negative_or_zero_dataset_count = sum(dataset_means <= 0),
      dataset_mean_min = min(dataset_means),
      dataset_mean_max = max(dataset_means),
      bootstrap_iterations = n_boot,
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows(rows)
  out$replicate_aware_tier <- with(out, ifelse(
    hierarchical_bootstrap_ci_low > 0 & positive_dataset_count == n_datasets,
    "robust_positive_across_datasets",
    ifelse(
      dataset_balanced_mean_delta > 0 & positive_dataset_count == n_datasets & bootstrap_probability_positive >= 0.90,
      "directionally_concordant_but_imprecise",
      ifelse(
        dataset_balanced_mean_delta > 0 & positive_dataset_count >= 2 & bootstrap_probability_positive >= 0.95,
        "positive_with_between_dataset_heterogeneity",
        "mixed_or_uncertain_patient_level_shift"
      )
    )
  ))
  out$claim_boundary <- global_boundary
  out
}

primary_paired <- build_paired_deltas()
dataset_effects <- summarize_datasets(primary_paired)
meta_summary <- summarize_meta(primary_paired)

write.csv(primary_paired, file.path(table_dir, "patient_level_singlecell_paired_deltas.csv"), row.names=FALSE)
write.csv(dataset_effects, file.path(table_dir, "patient_level_singlecell_dataset_effects.csv"), row.names=FALSE)
write.csv(meta_summary, file.path(table_dir, "patient_level_singlecell_hierarchical_meta.csv"), row.names=FALSE)
