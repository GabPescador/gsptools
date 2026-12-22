#' Generates the post-processing R script
#'
#' Generates an R script that prepares DIA-NN, MSDAP and SAINTq (optional) outputs into the
#' exact files used by app.R's Shiny dashboard:
#'   {jobname}_BasicStats.csv, {jobname}_NormalizedAbundances.csv,
#'   {jobname}_DEA_long.csv, {jobname}_SAINT_long.csv,, {jobname}_UniqueProteins.csv,
#'   {jobname}_chromatograms_page1-n.png, {jobname}_results.xlsx/.zip
#'
#' It is a helper function for the processDiannMSdap.R function and MUST run
#' AFTER generateMsdapScript.R.
#'
#' @param inputPath Path with report.tsv (diann), sample_metadata.xlsx, FASTA, contrasts.csv.
#' @param outputPath Path where msdap_results/ lives and where plots/tables are written.
#' @param jobname Job identifier, e.g. "PROT-1256". Used for output filenames.
#' @param saintq Logical. If TRUE, performs saintq post processing. Default is FALSE.
#' @param fragpipeDir Directory where fragpipe .workflow file is. Default is inputPath.
#' @return Creates an R script to run post-processing analysis.
#' @keywords internal
#' @noRd

generatePostprocessingScript <- function(
    inputPath,
    outputPath,
    jobname,
    saintq = FALSE,
    fragpipeDir = inputPath
    ) {

  # Paths
  msdap_path  <- file.path(outputPath, "msdap_results")
  saintq_path  <- file.path(outputPath, "saintq_results")
  plots_path  <- file.path(outputPath, "plots")
  tables_path  <- file.path(outputPath, "tables")
  report_path <- here::here(inputPath, "report.tsv")
  metadata_path <- here::here(inputPath, "sample_metadata.xlsx")

  glue::glue(r'(
# ================================================================
# Post-processing: DIA-NN + MSDAP output + SAINTq output (optional) -> Shiny inputs
# ================================================================
library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)
library(readxl)
library(ggplot2)

jobname     <- "<<jobname>>"
msdap_path  <- "<<msdap_path>>"
saintq_mode <- <<saintq>>
saintq_path <- "<<saintq_path>>"
plots_path  <- "<<plots_path>>"
tables_path <- "<<tables_path>>"
metadata_path  <- "<<metadata_path>>"
report_path <- "<<report_path>>"
inputPath <- "<<inputPath>>"
outputPath <- "<<outputPath>>"
fragpipe_dir <- "<<fragpipeDir>>"
dir.create(plots_path, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_path, recursive = TRUE, showWarnings = FALSE)

# Helper function----
find_one <- function(pattern, optional = FALSE) {
  hits <- list.files(msdap_path, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (length(hits) == 0) {
    if (optional) return(NULL)
    stop("No file matching '", pattern, "' in ", msdap_path)
  }
  if (length(hits) > 1) {
    warning("Multiple files match '", pattern, "', using: ", hits[1])
  }
  hits[1]
}

# ----------------------------------------------------------------
# 1) BasicStats.csv  (PSMs / protein groups per raw file)
#    Source: DIA-NN main report.tsv
# ----------------------------------------------------------------
report <- fread(report_path)

basic_stats <- report %>%
  mutate(spectrum_file = basename(tools::file_path_sans_ext(Run))) %>%
  group_by(spectrum_file) %>%
  summarise(
    psms           = dplyr::n(),                      # precursor-level identifications
    protein_groups = dplyr::n_distinct(Protein.Group),
    .groups = "drop"
  )

fwrite(basic_stats, file.path(tables_path, paste0(jobname, "_BasicStats.csv")))

# ----------------------------------------------------------------
# 2) NormalizedAbundances.csv
#    Source: MSDAP protein_abundance__global data filter.tsv
# ----------------------------------------------------------------
metadata <- readxl::read_excel(metadata_path)
lookup <- setNames(metadata$shortname, metadata$sample_id)

abundance_file <- find_one("protein_abundance__global data filter.tsv")

abundance <- fread(abundance_file) %>%
  select(-fasta_headers) %>%
  rename("protein_name" = gene_symbols_or_id) %>%
  filter(!str_detect(protein_name, "^contam") | is.na(protein_name))
setnames(abundance, old = names(lookup), new = lookup, skip_absent = TRUE)

name_col <- intersect(c("gene_symbol", "protein_name", "symbol", "Genes"), names(abundance))[1]
sample_cols <- setdiff(names(abundance), c("protein_id", "protein_name", name_col))

norm_out <- abundance %>%
  select(protein_id, protein_name, all_of(sample_cols))

fwrite(norm_out, file.path(tables_path, paste0(jobname, "_NormalizedAbundances.csv")))

# ----------------------------------------------------------------
# 3) DEA_long.csv
#    Source: MSDAP long-format DEA tables (de and dd)
# ----------------------------------------------------------------

# Load protein names to put back in DEA
protein_file <- find_one("^proteins.tsv.gz")

proteins <- fread(protein_file) %>%
  select(protein_id, gene_symbols) %>%
  mutate(gene_symbols = case_when(
    gene_symbols == "-" ~ protein_id,
    TRUE ~ gene_symbols
  )) %>%
  rename("protein_name" = gene_symbols)

# Loading dea file first to get minimum p-values
dea_file <- find_one("^de_proteins.*\\.tsv")

dea <- fread(dea_file)

# For differential detection (dd)
dd_file <- find_one("^dd_proteins.*\\.tsv", optional = TRUE)

if (is.null(dd_file)) {

  # No differential detection output: empty table with the same columns
  dd <- tibble::tibble(contrast = character(), protein_id = character(),
                       protein_name = character(), logFC = numeric(),
                       adj.P.Val = numeric(), dea_algorithm = character())
  } else {

  dd <- fread(dd_file) %>%
  filter(pass_filters == TRUE & abs(log2fc) >= 1) %>%
  mutate(contrast = str_remove(contrast, "^contrast:\\s*"),
         contrast = str_remove(contrast, "\\s*#.*$"),
         dea_algorithm = "differential_detection",
         adj.P.Val = min(dea$pvalue[dea$pvalue > 0], na.rm = TRUE) / 10) %>% # p-values will always be 10 times lower than the lowest pvalue of the dea table
  rename(
    logFC     = log2fc
  ) %>%
  mutate(logFC = -logFC) %>% # necessary since MSDap does B/A from the contrast name
  left_join(proteins %>% select(protein_id, protein_name), by = "protein_id") %>%
  select(contrast, protein_id, protein_name, logFC, adj.P.Val, dea_algorithm )
}

dea_long <- dea %>%
  rename(
    logFC     = foldchange.log2,
    adj.P.Val = pvalue
  ) %>%
  mutate(logFC = -logFC) %>% # necessary since MSDap does B/A from the contrast name
  left_join(proteins %>% select(protein_id, protein_name), by = "protein_id") %>%
  mutate(protein_name = coalesce(protein_name, protein_id)) %>%
  select(contrast, protein_id, protein_name, logFC, adj.P.Val, dea_algorithm) %>%
  mutate(contrast = str_remove(contrast, "^contrast:\\s*"),
         contrast = str_remove(contrast, "\\s*#.*$")) %>%
  bind_rows(., dd)

fwrite(dea_long, file.path(tables_path, paste0(jobname, "_DEA_long.csv")))

# individual tables for each contrast
wide <- dea_long %>%
  pivot_wider(
    id_cols = c(contrast, protein_id, protein_name),
    names_from = dea_algorithm,
    values_from = c(logFC, adj.P.Val)
  )

# Taking significance between all 3 algorithms
has_diffdetect <- "logFC_differential_detection" %in% colnames(wide)

sig_in_all <- wide %>%
  group_by(protein_id, protein_name) %>%
  mutate(
    sig_by_dea = (abs(logFC_deqms) >= 1 &
                  abs(logFC_msempire) >= 1 &
                  abs(logFC_msqrob) >= 1 &
                  adj.P.Val_deqms <= 0.05 &
                  adj.P.Val_msempire <= 0.05 &
                  adj.P.Val_msqrob <= 0.05),
    sig_by_diffdetect = if (has_diffdetect) abs(logFC_differential_detection) >= 1 else FALSE,
    sig_in_all = case_when(
      # coalesce to FALSE so a stray NA in any comparison doesn't silently
      # drop the row from the OR entirely
      coalesce(sig_by_dea, FALSE) | coalesce(sig_by_diffdetect, FALSE) ~ "Significant",
      TRUE ~ "Non-Significant"
    )
  ) %>%
  filter(sig_in_all == "Significant") %>%
  select(-sig_by_dea, -sig_by_diffdetect) %>%
  ungroup()

split_tables <- sig_in_all %>%
  group_split(contrast) %>%
  setNames(sort(unique(sig_in_all$contrast))) %>%
  setNames(snakecase::to_snake_case(names(.)))

# ----------------------------------------------------------------
# 3b) SAINT_long.csv (AP-MS only)
#     Source: SAINTq output written by generateSaintqScript() to saintq_results/
# ----------------------------------------------------------------

saint_long <- NULL
if (saintq_mode) {
  saint_file <- list.files(saintq_path, pattern = "^scores_list_", full.names = TRUE, recursive = TRUE)
  if (length(saint_file) != 1) stop("Expected 1 scores_list_* file in ", saintq_path, ", found ", length(saint_file))

  saint <- fread(saint_file)

  # Merges protein_abundance__input data as-is.tsv with SAINTq results to calculate
  # log2FC (T - C, log2_abund), relative abundance (%) where 100% is highest abundance
  # for that protein in either Bait.

  prot_abund_file <- find_one("^protein_abundance__input data as-is.tsv")
  saint_long <- fread(prot_abund_file) %>%
    filter(!str_detect(gene_symbols_or_id, "^contam_sp")) %>%
    reshape2::melt() %>%
    rename(sample_id = variable, Prey = gene_symbols_or_id) %>%
    left_join(metadata, by="sample_id") %>%
    filter(type %in% c("T", "C")) %>%
    rename(Bait = group) %>%
    group_by(protein_id, Prey, Bait) %>%
    summarize(log2_abund = mean(value, na.rm = TRUE)) %>%
    ungroup() %>%
    group_by(protein_id, Prey) %>%
    mutate(log2FC = log2_abund - dplyr::first(log2_abund[Bait == "alfaGFP"])) %>%
    ungroup() %>%
    filter(!Bait == "alfaGFP") %>%
    left_join(saint, by=c("Prey", "Bait")) %>%
    filter(!is.nan(log2_abund)) %>%
    group_by(Prey) %>%
    mutate(rel_abund = 100 * log2_abund / max(log2_abund, na.rm = TRUE)) %>%
    ungroup()

  fwrite(saint_long, file.path(tables_path, paste0(jobname, "_SAINT_long.csv")))
}

# ----------------------------------------------------------------
# 4) UniqueProteins.csv
#    Proteins DIA-NN detected in the raw search but MSDAP dropped during filtering
#    A protein needs to be present in at least 2 replicates to be considered expressed
# ----------------------------------------------------------------
raw_ids  <- unique(report$Protein.Group)
kept_ids <- unique(norm_out$protein_id)
dropped_ids <- setdiff(raw_ids, kept_ids)

unique_proteins <- report %>%
  filter(Protein.Group %in% dropped_ids, !is.na(PG.MaxLFQ), PG.MaxLFQ > 0) %>%
  mutate(sample_id = basename(tools::file_path_sans_ext(Run))) %>%
  left_join(metadata %>% select(sample_id, group), by = "sample_id") %>%
  group_by(Protein.Group) %>%
  summarise(
    protein_name    = dplyr::first(Genes),
    n_groups_detected = dplyr::n_distinct(group),
    detected_in      = paste(unique(group), collapse = "; "),
    .groups = "drop"
  ) %>%
  rename(protein_id = Protein.Group) %>%
  filter(n_groups_detected <= 1)

fwrite(unique_proteins, file.path(tables_path, paste0(jobname, "_UniqueProteins.csv")))

# ----------------------------------------------------------------
# 5) Chromatogram PNGs
# ----------------------------------------------------------------

mzML_files <- list.files(inputPath, pattern = "\\.mzML$", full.names = TRUE)
chromatogram_list <- vector("list", length(mzML_files))

    for(i in 1:length(mzML_files)){

      msdata <- RaMS::grabMSdata(mzML_files[i], grab_what = "TIC")

      p <- ggplot(msdata$TIC, aes(x = rt, y = int)) +
        geom_line(color = "black", linewidth = 0.4) +        # thin line like instrument software
        geom_area(fill = "black") +         # filled area under the curve
        scale_y_continuous(
          expand = expansion(mult = c(0, 0.05)),             # start y-axis at 0
          labels = scales::scientific                         # scientific notation on y-axis
        ) +
        scale_x_continuous(
          expand = expansion(mult = c(0.01, 0.01))           # minimal padding on x-axis
        ) +
        labs(
          x = "Retention Time (min)",
          y = "Intensity",
          title = paste0(sub("_uncalibrated.\\mzML$", "\\1", basename(mzML_files[i])), " TIC")
        ) +
        theme_classic() +                                    # clean white background, no gridlines
        theme(
          axis.line = element_line(color = "black", linewidth = 0.5),
          axis.ticks = element_line(color = "black"),
          axis.text = element_text(color = "black", size = 10),
          axis.title = element_text(color = "black", size = 11),
          plot.title = element_text(hjust = 0.5, size = 12)  # centered title
        )

      chromatogram_list[[i]] <- p

      rm(msdata, p)
      gc()
      }

# --- Classify each mzML file by name so chromatograms can be paged into
#     separate QC / Blank / Samples PDFs-as-PNGs instead of one mixed set.
#     "hela" wins over "blank" if a filename somehow matched both. ---
file_group <- dplyr::case_when(
  str_detect(basename(mzML_files), regex("hela", ignore_case = TRUE)) ~ "QC",
  str_detect(basename(mzML_files), regex("blank|wash", ignore_case = TRUE)) ~ "Blank",
  TRUE ~ "Samples"
)

# Split the plot list into the three groups, keeping
# plots in the same order they were generated.
grouped_plots <- split(chromatogram_list, file_group)

# Split into chunks of 4 and write pages, per group.
#  Groups with 0 files just produce no pages
for (grp_name in names(grouped_plots)) {

  grp_list <- grouped_plots[[grp_name]]
  chunks <- split(grp_list, ceiling(seq_along(grp_list) / 4))

  for (i in seq_along(chunks)) {
    png(here::here(plots_path, paste0(jobname, "_chromatograms_", grp_name, "_page", i, ".png")),
        units = "in", res = 300, width = 8, height = 11)

    p <- cowplot::plot_grid(plotlist = chunks[[i]], ncol = 1)
    print(p)

    dev.off()
  }
}

# ----------------------------------------------------------------
# 6) Run info JSON (feeds the "Run Info" tab in the Shiny app)
#    Merges the parameters MSDAP recorded with this step's environment.
# ----------------------------------------------------------------
pkg_ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
pkgs_used <- c("gsptools", "data.table", "dplyr", "tidyr", "stringr", "ggplot2",
               "readxl", "writexl", "RaMS", "cowplot", "snakecase", "zip", "jsonlite")

# Written by msdap_analysis.R; missing if that step was run with an older version
msdap_info_file <- file.path(outputPath, "run_info", "msdap_run_info.json")
msdap_info <- if (file.exists(msdap_info_file)) {
  jsonlite::read_json(msdap_info_file, simplifyVector = TRUE)
} else {
  warning("No msdap_run_info.json found - Run Info tab will lack MSDAP parameters")
  NULL
}

# ----------------------------------------------------------------
# Upstream software provenance from FragPipe: tool versions (incl. DIA-NN)
# from the log's "Version info:" block, plus the workflow settings.
# Everything is optional - missing files give NULL, never an error.
# ----------------------------------------------------------------
# Newest file matching a pattern anywhere under fragpipe_dir (NULL if none)
find_newest <- function(pattern) {
  hits <- list.files(fragpipe_dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (length(hits) == 0) return(NULL)
  hits[which.max(file.mtime(hits))]
}

# --- Tool versions: parse the "Version info:" block of the newest log_*.txt ---
# Lines look like "MSFragger version 4.4" / "DIA-NN version 2.2.0 Academia"
fp_log <- find_newest("^log_.*\\.txt$")
fp_versions <- NULL
if (!is.null(fp_log)) {
  lines <- readLines(fp_log, warn = FALSE)
  start <- grep("^Version info:", lines)[1]
  if (!is.na(start) && start < length(lines)) {
    block <- lines[(start + 1):min(start + 40, length(lines))]
    # keep only the consecutive "<tool> version <x>" lines right after the header
    ok    <- grepl(" version ", block, fixed = TRUE)
    block <- block[seq_len(if (all(ok)) length(ok) else which(!ok)[1] - 1)]
    tool  <- trimws(sub(" version .*$", "", block))
    ver   <- trimws(sub("^.*? version ", "", block))
    keep  <- !ver %in% c("N/A", "")                 # drop tools that were not used
    if (any(keep)) fp_versions <- setNames(as.list(ver[keep]), tool[keep])
  }
}

# --- Workflow settings: key=value lines of fragpipe.workflow (comments/blanks dropped) ---
fp_workflow_file <- find_newest("\\.workflow$")
fp_workflow <- NULL
if (!is.null(fp_workflow_file)) {
  wf  <- readLines(fp_workflow_file, warn = FALSE)
  wf  <- wf[!grepl("^#|^\\s*$", wf) & grepl("=", wf, fixed = TRUE)]
  fp_workflow <- setNames(as.list(sub("^[^=]*=", "", wf)), sub("=.*$", "", wf))
}

upstream <- list(
  fragpipe_dir      = fragpipe_dir,
  fragpipe_log_file = fp_log,
  fragpipe_versions = fp_versions,
  fragpipe_workflow = fp_workflow
)
if (is.null(fp_versions) && is.null(fp_workflow))
  warning("No FragPipe log/workflow found under ", fragpipe_dir,
          " - pass fragpipeDir to processDiannMSdap() to record them")

run_info <- list(
  jobname = jobname,
  upstream = upstream,
  msdap = msdap_info,
  postprocessing = list(
    run_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    r_version = R.version.string,
    packages = setNames(lapply(pkgs_used, pkg_ver), pkgs_used),
    # Keep in sync with the sig_in_all rule in section 3
    significance_rule = list(abs_logFC = 1, adj_p_value = 0.01,
                             rule = "deqms + msempire + msqrob all significant, or differential detection"),
    session_info = utils::capture.output(utils::sessionInfo())
  )
)

jsonlite::write_json(run_info,
                     file.path(tables_path, paste0(jobname, "_run_info.json")),
                     auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")

# ----------------------------------------------------------------
# 7) Combined results.xlsx + results.zip for the "Download results" tab
# ----------------------------------------------------------------
desc_df <- data.frame(
  Sheet = c("BasicStats", "NormalizedAbundances", "UniqueProteins", "DEA_long", "Sig_in_all_algorithms", "Human readable contrasts"),
  Description = c("PSMs / protein groups per raw file",
                  "Normalized log2 protein abundances per sample",
                  "Unique proteins per group",
                  "Differential expression results, long format",
                  "Proteins considered significant in all algorithms, a.k.a. the most confident hits",
                  "Individual tables for each contrast with logFC and p-values from all algorithms, only includes proteins that are significant in all groups")
)
if (saintq_mode) {
  desc_df <- rbind(desc_df, data.frame(Sheet = "SAINT_long",
                                       Description = "SAINTq bait vs control scores (SaintScore, BFDR, log2FC), long format"))
}

write_xlsx(
  c(
    list(
      Description           = desc_df,
      BasicStats            = basic_stats,
      NormalizedAbundances  = norm_out,
      UniqueProteins        = unique_proteins,
      DEA_long              = dea_long,
      Sig_in_all_algorithms = sig_in_all
    ),
    if (saintq_mode) list(SAINT_long = saint_long),
    split_tables
  ),
  path = file.path(tables_path, paste0(jobname, "_results.xlsx"))
)

zip::zip(
  zipfile = file.path(tables_path, paste0(jobname, "_results.zip")),
  files   = list.files(tables_path, full.names = TRUE),
  mode    = "cherry-pick"
)

message("=== Post-processing complete: files written to ", plots_path, " ===")
  )', .open = "<<", .close = ">>")
}
