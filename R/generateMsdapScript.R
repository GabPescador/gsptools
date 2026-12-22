#' Generates msdap R script
#'
#' Generates an R script that imports a DIA-NN report into MSDAP and runs
#' `analysis_quickstart()` normalization + DEA, or no normalization + dea for AP-MS.
#' It is a helper function for the processDiannMSdap.R function.
#'
#' Settings for MSdap are the defaults for DIA data.
#' If saintq = TRUE, defaults to AP-MS settings.
#'
#' NOTE: sample_metadata.xlsx can be generated manually or with the function
#' write_template_for_sample_metadata() from library(msdap).
#'
#' @param inputPath Path where input files report.tsv (diann), sample_metadata.xlsx, FASTA used in the search and contrasts.csv are located.
#' @param outputPath Path where msdap results will be saved.
#' @param saintq Logical. If TRUE, run MSDAP with AP-MS settings. Defaults to FALSE.
#' @return Creates an R script to run msdap.
#' @keywords internal
#' @noRd

generateMsdapScript <- function(
    inputPath,
    outputPath,
    saintq = FALSE
    ) {

  # --- Input file paths ---
  metadata   <- here::here(inputPath, "sample_metadata.xlsx")
  report     <- here::here(inputPath, "report.tsv")
  fasta      <- Sys.glob(here::here(inputPath, "*.fasta"))
  if (length(fasta) == 0) fasta <- Sys.glob(here::here(inputPath, "*.fas"))
  fasta_str  <- paste(fasta, collapse = '", "')
  msdap_path <- file.path(outputPath, "msdap_results")

  # --- Build contrast_pairs list string from contrasts.csv ---
  contrast_df     <- data.table::fread(here::here(inputPath, "contrasts.csv"))
  contrast_pairs <- Map(c, contrast_df$contrast1, contrast_df$contrast2, USE.NAMES = FALSE)
  contrast_pairs_str <- paste(deparse(contrast_pairs), collapse = " ")

  # --- Count replicates per group (only groups used in contrasts) ---
  meta_df <- readxl::read_excel(metadata)
  # MSDAP ignores samples flagged exclude = TRUE, so don't count them either
  if ("exclude" %in% names(meta_df)) meta_df <- meta_df[!(meta_df$exclude %in% TRUE), ]

  contrast_groups <- unique(c(contrast_df$contrast1, contrast_df$contrast2))
  missing_groups  <- setdiff(contrast_groups, meta_df$group)
  if (length(missing_groups) > 0) {
    stop("Contrast group(s) not found in sample_metadata.xlsx: ",
         paste(missing_groups, collapse = ", "))
  }

  n_per_group <- table(meta_df$group)[contrast_groups]
  min_reps    <- min(n_per_group)
  if (min_reps < 2) {
    stop("Group(s) with <2 replicates in contrasts: ",
         paste(names(n_per_group)[n_per_group < 2], collapse = ", "))
  }

  # Default of 3, lowered if the smallest contrast group has fewer replicates
  min_filter <- min(3, min_reps)
  message("Smallest contrast group has ", min_reps, " replicates -> MSDAP filter_min_detect/quant = ", min_filter)

  # AP-MS defaults to 2 and does not normalize between samples
  if (saintq) min_filter <- 2
  if (saintq) norm_algorithm <- "" else norm_algorithm <- c("vsn", "modebetween_protein")

  # --- analysis_quickstart() parameters ---
  run_info_dir <- file.path(outputPath, "run_info")
  qs_params <- list(
    filter_min_detect = min_filter,
    filter_min_quant = min_filter,
    filter_fraction_detect = 0.75,
    filter_fraction_quant = 0.75,
    filter_min_peptide_per_prot = 1,
    filter_by_contrast = TRUE,
    norm_algorithm = norm_algorithm,
    dea_algorithm = c("deqms", "msempire", "msqrob"),
    dea_qvalue_threshold = 0.01,
    dea_log2foldchange_threshold = NA,
    output_qc_report = TRUE,
    output_abundance_tables = TRUE,
    output_dir = msdap_path,
    output_within_timestamped_subdirectory = FALSE,
    dump_all_data = TRUE
  )

  # "name = value" text for each parameter, as valid R source (deparse handles quoting)
  qs_args <- paste(
    names(qs_params),
    vapply(qs_params, function(x) paste(deparse(x), collapse = " "), character(1)),
    sep = " = ", collapse = ",\n  "
  )

  # --- Emit the MSDAP analysis script ---
  glue::glue('
library(msdap)

dataset = import_dataset_diann(filename = "{report}")
dataset = import_fasta(dataset, files = c("{fasta_str}"))
dataset = import_sample_metadata(dataset, filename = "{metadata}")
dataset = setup_contrasts(dataset, contrast_list = {contrast_pairs_str})

dataset = analysis_quickstart(
  dataset,
  {qs_args}
)

# --- Save parameters + versions for the "Run Info" tab of the Shiny app ---
pkg_ver = function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
grp_tab = table(readxl::read_excel("{metadata}")$group)
dir.create("{run_info_dir}", recursive = TRUE, showWarnings = FALSE)

jsonlite::write_json(
  list(
    run_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    r_version = R.version.string,
    msdap_version = pkg_ver("msdap"),
    analysis_quickstart = list(
      {qs_args}
    ),
    contrasts = {contrast_pairs_str},
    samples_per_group = setNames(as.list(as.integer(grp_tab)), names(grp_tab)),
    input = list(
      report = "{report}",
      report_size_bytes = file.size("{report}"),
      report_modified = format(file.mtime("{report}"), "%Y-%m-%d %H:%M:%S"),
      fasta = c("{fasta_str}")
    )
  ),
  "{run_info_dir}/msdap_run_info.json",
  auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null"
)
  ')
}
