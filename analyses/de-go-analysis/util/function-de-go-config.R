############################################################################################################
#' Resolve de-go-analysis parameters when Rmd is knit without run-de-go-analysis.R
############################################################################################################

is_dego_param_placeholder <- function(x) {
  is.null(x) ||
    length(x) != 1L ||
    is.na(x) ||
    !nzchar(trimws(as.character(x))) ||
    identical(as.character(x), ".")
}

find_project_config_path <- function(root_dir = ".") {
  candidates <- unique(c(
    file.path(root_dir, "project_parameters.Config.yaml"),
    "../../project_parameters.Config.yaml",
    "../../../project_parameters.Config.yaml"
  ))
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0L) {
    return(NULL)
  }
  normalizePath(candidates[[1L]], mustWork = TRUE)
}

read_dego_project_yaml <- function(root_dir = ".") {
  cfg_path <- find_project_config_path(root_dir)
  if (is.null(cfg_path)) {
    return(NULL)
  }
  read_dego_config_yaml(cfg_path)
}

read_dego_config_yaml <- function(config_path) {
  if (!file.exists(config_path)) {
    stop("Configuration file not found: ", config_path)
  }
  lines <- readLines(config_path, encoding = "UTF-8", warn = FALSE)
  if (length(lines) == 0L) {
    stop("Configuration file is empty: ", config_path)
  }
  yaml::read_yaml(text = paste(lines, collapse = "\n"))
}

resolve_dego_string_param <- function(param_value,
                                      yaml_key,
                                      root_dir,
                                      label = yaml_key) {
  if (!is_dego_param_placeholder(param_value)) {
    return(as.character(param_value))
  }
  yaml_proj <- read_dego_project_yaml(root_dir)
  if (!is.null(yaml_proj) && !is.null(yaml_proj[[yaml_key]])) {
    val <- yaml_proj[[yaml_key]]
    if (!is_dego_param_placeholder(val)) {
      return(as.character(val))
    }
  }
  stop(
    label, " is not set. Use bash run-de-go-analysis.sh, or set ", yaml_key,
    " in project_parameters.Config.yaml (and pass root_dir in report params)."
  )
}

normalize_dego_mode_label <- function(mode) {
  mode <- tolower(gsub("-", "_", as.character(mode)))
  valid <- c("global_interaction", "within_celltype", "both")
  if (!mode %in% valid) {
    stop(
      "dego_condition_comparison_mode must be one of: ",
      paste(valid, collapse = ", "),
      "; got: ", mode
    )
  }
  mode
}

#' Mode-specific results: results/results_<mode>/01-de-analysis/
dego_results_de_dir <- function(analysis_dir, mode) {
  mode <- normalize_dego_mode_label(mode)
  file.path(analysis_dir, "results", paste0("results_", mode), "01-de-analysis")
}

#' Mode-specific plots root: plots/plots_<mode>/
dego_module_plots_dir <- function(analysis_dir, mode) {
  mode <- normalize_dego_mode_label(mode)
  file.path(analysis_dir, "plots", paste0("plots_", mode))
}

resolve_dego_min_cells_param <- function(param_value, root_dir = ".") {
  if (!is_dego_param_placeholder(param_value)) {
    val <- suppressWarnings(as.integer(param_value))
    if (length(val) == 1L && is.finite(val) && val > 0L) {
      return(val)
    }
  }
  yaml_proj <- read_dego_project_yaml(root_dir)
  if (!is.null(yaml_proj$min_cells_per_group_dego_module)) {
    val <- suppressWarnings(as.integer(yaml_proj$min_cells_per_group_dego_module))
    if (length(val) == 1L && is.finite(val) && val > 0L) {
      return(val)
    }
  }
  25L
}

dego_markers_context_label <- function(path, context = NULL) {
  if (!is.null(context) && nzchar(as.character(context))) {
    return(as.character(context))
  }
  if (is.null(path)) {
    return("markers")
  }
  base <- basename(path)
  if (grepl("_Markers_within_celltype_", base, fixed = TRUE)) {
    return(sub("^Res_[0-9.]+_Markers_within_celltype_(.+?)\\.tsv$", "within_\\1", base))
  }
  m <- sub("^Res_[0-9.]+_Markers_all_(.+?)\\.tsv$", "\\1", base)
  if (!identical(m, base)) {
    return(m)
  }
  if (grepl("_Markers_all\\.tsv$", base)) {
    return("overall")
  }
  sub("\\.tsv$", "", base)
}

assert_dego_markers_schema <- function(markers, path) {
  if (is.null(markers)) {
    stop("Marker table is NULL: ", path)
  }
  if (ncol(markers) == 0L) {
    stop("Marker file has no columns: ", path)
  }
  nm <- names(markers)
  missing_core <- setdiff(c("cluster", "avg_log2FC"), nm)
  if (length(missing_core) > 0L) {
    stop(
      "Marker file missing required column(s): ",
      paste(missing_core, collapse = ", "),
      " (file: ", path, "; columns: ",
      paste(nm, collapse = ", "),
      ")"
    )
  }
  if (!any(c("p_val", "p_val_adj") %in% nm)) {
    stop("Marker file must include p_val or p_val_adj (file: ", path, ")")
  }
  if (nrow(markers) > 0L && !"gene" %in% nm) {
    warning(
      "Marker file has no 'gene' column (file: ", path,
      "). Volcano and GO steps may fail or use row names only.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

add_cluster_cell_counts_to_markers <- function(markers,
                                                 idents_counts,
                                                 context = "markers",
                                                 warn = TRUE) {
  if (is.null(markers)) {
    if (isTRUE(warn)) {
      warning(
        "add_cluster_cell_counts_to_markers: markers is NULL (context: ", context, ")",
        call. = FALSE
      )
    }
    return(markers)
  }
  if (nrow(markers) == 0L) {
    if (isTRUE(warn)) {
      warning(
        "add_cluster_cell_counts_to_markers: marker table has 0 rows (context: ", context, ")",
        call. = FALSE
      )
    }
    return(markers)
  }
  if (!"cluster" %in% names(markers)) {
    if (isTRUE(warn)) {
      warning(
        "add_cluster_cell_counts_to_markers: missing 'cluster' column (",
        nrow(markers), " row(s); context: ", context,
        "). cluster_cell_count cannot be added.",
        call. = FALSE
      )
    }
    return(markers)
  }
  markers$cluster_cell_count <- as.integer(idents_counts[as.character(markers$cluster)])
  markers$cluster_cell_count[is.na(markers$cluster_cell_count)] <- 0L
  markers
}

filter_markers_min_cells <- function(markers,
                                     min_cells_per_group,
                                     context = "markers",
                                     path = NULL,
                                     warn = TRUE,
                                     warn_if_empty = warn) {
  raw_min <- min_cells_per_group
  min_cells_per_group <- as.integer(min_cells_per_group)
  if (length(min_cells_per_group) != 1L ||
      !is.finite(min_cells_per_group) ||
      min_cells_per_group <= 0L) {
    if (isTRUE(warn)) {
      warning(
        "filter_markers_min_cells: invalid min_cells_per_group (",
        paste(deparse(raw_min), collapse = " "),
        "); filtering skipped (context: ", context, ")",
        call. = FALSE
      )
    }
    return(markers)
  }
  if (is.null(markers) || nrow(markers) == 0L) {
    if (isTRUE(warn) && isTRUE(warn_if_empty)) {
      path_note <- if (!is.null(path) && nzchar(path)) paste0("; file: ", path) else ""
      warning(
        "filter_markers_min_cells: no marker rows to filter (context: ",
        context, path_note, ")",
        call. = FALSE
      )
    }
    return(markers)
  }
  n_before <- nrow(markers)
  if (all(c("n_ident1", "n_ident2") %in% names(markers))) {
    keep <- markers$n_ident1 >= min_cells_per_group & markers$n_ident2 >= min_cells_per_group
    out <- markers[keep, , drop = FALSE]
  } else if ("cluster_cell_count" %in% names(markers)) {
    out <- markers[markers$cluster_cell_count >= min_cells_per_group, , drop = FALSE]
  } else {
    if (isTRUE(warn)) {
      path_note <- if (!is.null(path) && nzchar(path)) paste0(" (", path, ")") else ""
      warning(
        "filter_markers_min_cells: min-cell filter skipped",
        path_note,
        " — missing n_ident1/n_ident2 and cluster_cell_count (context: ", context, ")",
        call. = FALSE
      )
    }
    return(markers)
  }
  n_after <- nrow(out)
  if (isTRUE(warn) && n_after == 0L && n_before > 0L) {
    path_note <- if (!is.null(path) && nzchar(path)) paste0(" (", path, ")") else ""
    warning(
      "filter_markers_min_cells: all ", n_before,
      " marker row(s) removed by min_cells_per_group=", min_cells_per_group,
      path_note, " (context: ", context,
      "). See Res_*_Low_cell_* and Res_*_Skipped_celltypes TSVs.",
      call. = FALSE
    )
  }
  out
}


dego_low_cell_exclusion_path <- function(results_dir, resolution_list, label) {
  file.path(results_dir, paste0("Res_", resolution_list, "_Low_cell_", label, ".tsv"))
}

write_low_cell_exclusion_tsv <- function(markers,
                                         min_cells_per_group,
                                         results_dir,
                                         resolution_list,
                                         label) {
  if (!"cluster_cell_count" %in% names(markers)) {
    return(invisible(NULL))
  }
  low_clusters <- unique(as.character(markers$cluster[markers$cluster_cell_count < min_cells_per_group]))
  if (length(low_clusters) == 0L) {
    return(invisible(NULL))
  }
  excl <- unique(markers[markers$cluster %in% low_clusters, c("cluster", "cluster_cell_count"), drop = FALSE])
  excl$min_cells_per_group <- min_cells_per_group
  excl$reason <- "below_min_cells_per_group"
  out_path <- dego_low_cell_exclusion_path(results_dir, resolution_list, label)
  write.table(excl, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(out_path)
}

finalize_markers_with_min_cells <- function(markers,
                                            idents_counts,
                                            min_cells_per_group,
                                            results_dir,
                                            resolution_list,
                                            exclusion_label,
                                            markers_filename) {
  min_cells_per_group <- resolve_dego_min_cells_param(min_cells_per_group)
  out_path <- file.path(results_dir, markers_filename)
  markers <- add_cluster_cell_counts_to_markers(
    markers,
    idents_counts,
    context = exclusion_label,
    warn = TRUE
  )
  excluded_path <- write_low_cell_exclusion_tsv(
    markers = markers,
    min_cells_per_group = min_cells_per_group,
    results_dir = results_dir,
    resolution_list = resolution_list,
    label = exclusion_label
  )
  markers <- filter_markers_min_cells(
    markers,
    min_cells_per_group,
    context = exclusion_label,
    path = out_path,
    warn = TRUE,
    warn_if_empty = FALSE
  )
  write.table(markers, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(list(
    markers = markers,
    path = out_path,
    excluded_path = excluded_path,
    min_cells_per_group = min_cells_per_group
  ))
}

finalize_overall_celltype_markers <- function(markers,
                                              idents_counts,
                                              min_cells_per_group,
                                              results_dir,
                                              resolution_list) {
  finalize_markers_with_min_cells(
    markers = markers,
    idents_counts = idents_counts,
    min_cells_per_group = min_cells_per_group,
    results_dir = results_dir,
    resolution_list = resolution_list,
    exclusion_label = "overall",
    markers_filename = paste0("Res_", resolution_list, "_Markers_all.tsv")
  )
}

finalize_global_interaction_markers <- function(markers,
                                                idents_counts,
                                                min_cells_per_group,
                                                results_dir,
                                                resolution_list,
                                                output_suffix) {
  finalize_markers_with_min_cells(
    markers = markers,
    idents_counts = idents_counts,
    min_cells_per_group = min_cells_per_group,
    results_dir = results_dir,
    resolution_list = resolution_list,
    exclusion_label = paste0("global_interaction_", output_suffix),
    markers_filename = paste0("Res_", resolution_list, "_Markers_all_", output_suffix, ".tsv")
  )
}

read_dego_markers_filtered <- function(path,
                                       min_cells_per_group,
                                       context = NULL) {
  if (!file.exists(path)) {
    stop("Marker file not found: ", path)
  }
  df <- read.delim(path, stringsAsFactors = FALSE)
  # Drop stray row names (e.g. Seurat gene symbols) so knitr/DT do not add a spurious index column.
  rownames(df) <- NULL
  assert_dego_markers_schema(df, path)
  ctx <- dego_markers_context_label(path, context)
  report <- isTRUE(getOption("dego_markers_report_quality", FALSE))
  if (report && nrow(df) == 0L) {
    warning(
      "read_dego_markers_filtered: marker file has 0 rows (context: ",
      ctx, "; ", path, ")",
      call. = FALSE
    )
  }
  filter_markers_min_cells(
    df,
    min_cells_per_group,
    context = ctx,
    path = path,
    warn = report,
    warn_if_empty = report
  )
}

read_low_cell_exclusion_table <- function(results_dir, resolution_list, label) {
  path <- dego_low_cell_exclusion_path(results_dir, resolution_list, label)
  if (!file.exists(path)) {
    return(NULL)
  }
  read.delim(path, stringsAsFactors = FALSE)
}

dego_within_contrast_path <- function(results_dir, resolution_list, suffix) {
  file.path(results_dir, paste0("Res_", resolution_list, "_Within_contrast_", suffix, ".tsv"))
}

read_within_celltype_contrast <- function(results_dir,
                                          resolution_list,
                                          suffix,
                                          markers = NULL) {
  if (!is.null(markers) && nrow(markers) > 0L && all(c("ident1", "ident2") %in% names(markers))) {
    return(data.frame(
      condition_column = if ("condition_column" %in% names(markers)) {
        as.character(markers$condition_column[[1L]])
      } else {
        NA_character_
      },
      ident1 = as.character(markers$ident1[[1L]]),
      ident2 = as.character(markers$ident2[[1L]]),
      ident1_role = "ident.1 (positive avg_log2FC = higher expression vs ident.2)",
      ident2_role = "ident.2 (reference)",
      all_levels_in_column = NA_character_,
      min_cells_per_group = NA_integer_,
      stringsAsFactors = FALSE
    ))
  }
  path <- dego_within_contrast_path(results_dir, resolution_list, suffix)
  if (!file.exists(path)) {
    return(NULL)
  }
  read.delim(path, stringsAsFactors = FALSE)
}

within_celltype_contrast_cell_counts <- function(markers) {
  if (is.null(markers) || nrow(markers) == 0L || !"cluster" %in% names(markers)) {
    return(NULL)
  }
  cols <- intersect(c("cluster", "ident1", "ident2", "n_ident1", "n_ident2"), names(markers))
  if (!all(c("cluster", "n_ident1", "n_ident2") %in% cols)) {
    return(NULL)
  }
  out <- unique(markers[, cols, drop = FALSE])
  # Avoid knitr row-number column from Seurat output row indices (rownames)
  rownames(out) <- NULL
  names(out)[names(out) == "cluster"] <- "cell_type"
  out
}

cat_within_celltype_contrast_report <- function(contrast,
                                                markers = NULL,
                                                condition_label = NULL) {
  if (is.null(contrast) || nrow(contrast) == 0L) {
    cat("\n\n*Within-cell-type contrast metadata not found. Re-run DE precompute to write `Res_*_Within_contrast_*.tsv`.*\n\n")
    return(invisible(NULL))
  }
  cond_col <- contrast$condition_column[[1L]]
  if (!is.na(condition_label) && nzchar(as.character(condition_label))) {
    cat("\n\n**Condition metadata column:** `", condition_label, "` (`", cond_col, "`)\n\n", sep = "")
  } else {
    cat("\n\n**Condition metadata column:** `", cond_col, "`\n\n", sep = "")
  }
  cat(
    "**FindMarkers contrast (same for every cell type in this section):**  \n",
    "- **ident.1 = ", contrast$ident1[[1L]], "** - genes with positive `avg_log2FC` are higher in this group.  \n",
    "- **ident.2 = ", contrast$ident2[[1L]], "** - reference group.  \n\n",
    sep = ""
  )
  if ("all_levels_in_column" %in% names(contrast) &&
      !is.na(contrast$all_levels_in_column[[1L]]) &&
      nzchar(as.character(contrast$all_levels_in_column[[1L]]))) {
    cat("All levels in column: ", contrast$all_levels_in_column[[1L]], ".\n\n", sep = "")
  }
  counts_tbl <- within_celltype_contrast_cell_counts(markers)
  if (!is.null(counts_tbl) && nrow(counts_tbl) > 0L) {
    cat("**Cells per cell type used in the contrast:**\n\n")
    print(knitr::kable(counts_tbl, row.names = FALSE))
    cat("\n")
  }
  invisible(NULL)
}

dego_yaml_yes <- function(x, default = TRUE) {
  if (is.null(x) || is.na(x) || x %in% c("NULL", ".", "")) {
    return(isTRUE(default))
  }
  identical(toupper(trimws(as.character(x))), "YES")
}

discover_within_celltype_file_suffixes <- function(results_dir, resolution_list, base_suffix) {
  prefix <- paste0("Res_", resolution_list, "_Markers_within_celltype_", base_suffix)
  files <- list.files(results_dir, pattern = paste0("^", prefix), full.names = FALSE)
  if (length(files) == 0L) {
    return(character(0L))
  }
  suffixes <- sub(
    paste0("^Res_", resolution_list, "_Markers_within_celltype_"),
    "",
    files
  )
  suffixes <- sub("\\.tsv$", "", suffixes)
  suffixes <- unique(suffixes)
  if (base_suffix %in% suffixes) {
    return(c(base_suffix, sort(setdiff(suffixes, base_suffix))))
  }
  sort(suffixes)
}

dego_within_pair_heading <- function(base_suffix, file_suffix) {
  if (identical(base_suffix, file_suffix) || !nzchar(file_suffix)) {
    return(NULL)
  }
  sub(paste0("^", base_suffix, "_"), "", file_suffix)
}

within_markers_path_for_suffix <- function(results_dir, resolution_list, file_suffix) {
  file.path(
    results_dir,
    paste0("Res_", resolution_list, "_Markers_within_celltype_", file_suffix, ".tsv")
  )
}

within_skipped_path_for_suffix <- function(results_dir, resolution_list, file_suffix) {
  file.path(
    results_dir,
    paste0("Res_", resolution_list, "_Skipped_celltypes_", file_suffix, ".tsv")
  )
}

dego_condition_configured <- function(condition_label) {
  !is.null(condition_label) &&
    !condition_label %in% c("NULL", ".", "") &&
    nzchar(trimws(as.character(condition_label)))
}

#' Filesystem-safe token for metadata column names in DE/GO output filenames
dego_sanitize_filename_token <- function(x) {
  x <- as.character(x)
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

#' Suffix used in Res_*_Markers_*_<suffix>.tsv (matches YAML condition metadata column)
dego_condition_file_suffix <- function(condition_col) {
  if (!dego_condition_configured(condition_col)) {
    return(NA_character_)
  }
  dego_sanitize_filename_token(condition_col)
}

#' Configured condition columns for DE precompute (col + file suffix per slot)
dego_list_condition_jobs <- function(yaml) {
  cols <- list(
    yaml$condition_value1,
    yaml$condition_value2,
    yaml$condition_value3
  )
  jobs <- Filter(dego_condition_configured, cols)
  lapply(jobs, function(col) {
    col <- as.character(col)
    list(col = col, suffix = dego_condition_file_suffix(col))
  })
}

#' Map CLI / parallel job suffix to the metadata column from project YAML
dego_resolve_condition_col_from_output_suffix <- function(yaml, suffix) {
  legacy <- switch(
    suffix,
    condition_value1 = yaml$condition_value1,
    condition_value2 = yaml$condition_value2,
    condition_value3 = yaml$condition_value3,
    NULL
  )
  if (dego_condition_configured(legacy)) {
    return(as.character(legacy))
  }
  for (job in dego_list_condition_jobs(yaml)) {
    if (identical(job$suffix, suffix) || identical(job$col, suffix)) {
      return(job$col)
    }
  }
  stop("Unknown condition output suffix: ", suffix)
}

#' Markdown section heading for within-cell-type report blocks (ASCII punctuation for PDF/HTML).
dego_cat_within_section_heading <- function(condition_label, pair_label = NULL) {
  cat("\n\n## Within cell type - `", condition_label, "`", sep = "")
  if (!is.null(pair_label) && nzchar(pair_label)) {
    cat(" - contrast `", pair_label, "`", sep = "")
  }
  cat("\n\n")
}

#' Markdown section heading for global-interaction report blocks (ASCII punctuation for PDF/HTML).
dego_cat_global_interaction_section_heading <- function(condition_label) {
  cat("\n\n## Global interaction - `", condition_label, "`\n\n", sep = "")
}

#' Render DE report sections for all within-cell-type outputs under one condition_value slot
dego_render_within_de_report_sections <- function(results_dir,
                                                  resolution_list,
                                                  min_cells_per_group,
                                                  base_suffix,
                                                  condition_label) {
  suffixes <- discover_within_celltype_file_suffixes(
    results_dir, resolution_list, base_suffix
  )
  if (length(suffixes) == 0L) {
    cat(
      "\n\n*No within-cell-type marker files found for `",
      base_suffix, "` (expected `Res_*_Markers_within_celltype_",
      base_suffix, "*.tsv`). Re-run DE precompute.*\n\n",
      sep = ""
    )
    return(invisible(NULL))
  }

  for (file_suffix in suffixes) {
    pair_label <- dego_within_pair_heading(base_suffix, file_suffix)
    dego_cat_within_section_heading(condition_label, pair_label)

    markers_path <- within_markers_path_for_suffix(
      results_dir, resolution_list, file_suffix
    )
    all.markers <- read_dego_markers_filtered(markers_path, min_cells_per_group)
    contrast <- read_within_celltype_contrast(
      results_dir, resolution_list, file_suffix, all.markers
    )
    cat_within_celltype_contrast_report(contrast, all.markers, condition_label)

    if (nrow(all.markers) > 0L) {
      print(DT::datatable(
        all.markers,
        rownames = FALSE,
        options = list(pageLength = 5, autoWidth = TRUE, server = TRUE),
        filter = "top"
      ))
    } else {
      cat("\n\n*No marker rows after filtering.*\n\n")
    }

    skipped_path <- within_skipped_path_for_suffix(
      results_dir, resolution_list, file_suffix
    )
    if (file.exists(skipped_path)) {
      skipped <- read.delim(skipped_path, stringsAsFactors = FALSE)
      if (nrow(skipped) > 0L) {
        cat("\n\n### Cell types skipped\n\n")
        print(knitr::kable(skipped, row.names = FALSE))
      }
    }
  }
  invisible(NULL)
}

dego_cat_within_volcano_contrast_reports <- function(results_dir,
                                                     resolution_list,
                                                     min_cells_per_group,
                                                     base_suffix,
                                                     condition_label) {
  suffixes <- discover_within_celltype_file_suffixes(
    results_dir, resolution_list, base_suffix
  )
  for (file_suffix in suffixes) {
    pair_label <- dego_within_pair_heading(base_suffix, file_suffix)
    dego_cat_within_section_heading(condition_label, pair_label)
    markers_path <- within_markers_path_for_suffix(
      results_dir, resolution_list, file_suffix
    )
    all.markers <- read_dego_markers_filtered(markers_path, min_cells_per_group)
    contrast <- read_within_celltype_contrast(
      results_dir, resolution_list, file_suffix, all.markers
    )
    cat_within_celltype_contrast_report(contrast, all.markers, condition_label)
  }
  invisible(NULL)
}

dego_run_within_volcano_for_base_suffix <- function(results_dir,
                                                    resolution_list,
                                                    min_cells_per_group,
                                                    base_suffix,
                                                    n_value,
                                                    plots_parent_dir,
                                                    plot_subdir_prefix) {
  suffixes <- discover_within_celltype_file_suffixes(
    results_dir, resolution_list, base_suffix
  )
  for (i in seq_along(suffixes)) {
    file_suffix <- suffixes[[i]]
    markers_path <- within_markers_path_for_suffix(
      results_dir, resolution_list, file_suffix
    )
    all.markers <- read_dego_markers_filtered(markers_path, min_cells_per_group)
    if (!dir.exists(plots_parent_dir)) {
      dir.create(plots_parent_dir, recursive = TRUE)
    }
    plots_dir <- file.path(plots_parent_dir, paste0(plot_subdir_prefix, i))
    if (!dir.exists(plots_dir)) {
      dir.create(plots_dir, recursive = TRUE)
    }
    create_volcano_plot(
      all.markers = all.markers,
      n_value = n_value,
      plots_dir = plots_dir
    )
  }
  invisible(NULL)
}

#' Run GO enrichment for each within-cell-type output under one condition_value slot
dego_render_within_go_sections <- function(results_dir,
                                           resolution_list,
                                           min_cells_per_group,
                                           base_suffix,
                                           condition_label,
                                           OrgDb_value,
                                           go_plots_parent_dir,
                                           plot_subdir_prefix,
                                           universe_value,
                                           show_number_pathways,
                                           run_clusterwise_GO_enrichment_markers) {
  suffixes <- discover_within_celltype_file_suffixes(
    results_dir, resolution_list, base_suffix
  )
  for (i in seq_along(suffixes)) {
    file_suffix <- suffixes[[i]]
    pair_label <- dego_within_pair_heading(base_suffix, file_suffix)
    dego_cat_within_section_heading(condition_label, pair_label)

    markers_path <- within_markers_path_for_suffix(
      results_dir, resolution_list, file_suffix
    )
    all.markers <- read_dego_markers_filtered(markers_path, min_cells_per_group)
    contrast <- read_within_celltype_contrast(
      results_dir, resolution_list, file_suffix, all.markers
    )
    cat_within_celltype_contrast_report(contrast, all.markers, condition_label)

    if (!dir.exists(go_plots_parent_dir)) {
      dir.create(go_plots_parent_dir, recursive = TRUE)
    }
    go_plots_dir <- file.path(go_plots_parent_dir, paste0(plot_subdir_prefix, i))
    if (!dir.exists(go_plots_dir)) {
      dir.create(go_plots_dir, recursive = TRUE)
    }
    top_n <- all.markers %>%
      dplyr::group_by(.data$cluster) %>%
      dplyr::filter(.data$p_val < 1e-05) %>%
      dplyr::filter(abs(.data$avg_log2FC) > 1)
    if (universe_value == "NO") {
      run_clusterwise_GO_enrichment_markers(
        closest_genes_all = top_n,
        OrgDb_value = OrgDb_value,
        plots_dir = go_plots_dir,
        universe_value = NULL,
        show_number_pathways = show_number_pathways
      )
    } else {
      geneList <- as.character(all.markers$gene)
      geneList <- geneList[!is.na(geneList) & geneList != ""]
      run_clusterwise_GO_enrichment_markers(
        closest_genes_all = top_n,
        OrgDb_value = OrgDb_value,
        plots_dir = go_plots_dir,
        universe_value = geneList,
        show_number_pathways = show_number_pathways
      )
    }
  }
  invisible(NULL)
}

summarize_dego_min_cells_exclusions <- function(results_dir, resolution_list) {
  low_cell_pat <- paste0("^Res_", resolution_list, "_Low_cell_.*\\.tsv$")
  skipped_pat <- paste0("^Res_", resolution_list, "_Skipped_celltypes_.*\\.tsv$")
  low_files <- list.files(results_dir, pattern = low_cell_pat, full.names = FALSE)
  skipped_files <- list.files(results_dir, pattern = skipped_pat, full.names = FALSE)
  rows <- list()
  for (f in low_files) {
    label <- sub(paste0("^Res_", resolution_list, "_Low_cell_(.*)\\.tsv$"), "\\1", f)
    tbl <- read.delim(file.path(results_dir, f), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(
      analysis = label,
      exclusion_type = "low_cell_count",
      n_excluded = nrow(tbl),
      stringsAsFactors = FALSE
    )
  }
  for (f in skipped_files) {
    label <- sub(paste0("^Res_", resolution_list, "_Skipped_(.*)\\.tsv$"), "\\1", f)
    tbl <- read.delim(file.path(results_dir, f), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(
      analysis = label,
      exclusion_type = "within_celltype_skipped",
      n_excluded = nrow(tbl),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) {
    return(data.frame(
      analysis = character(0),
      exclusion_type = character(0),
      n_excluded = integer(0)
    ))
  }
  do.call(rbind, rows)
}

############################################################################################################
