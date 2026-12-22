#' Build the full DIA-NN -> MSDAP -> SAINTq (optional) -> Shiny pipeline
#'
#' Generates every script needed to take a DIA-NN search + raw files through
#' MSDAP and into a ready-to-serve Shiny app, and chains them together with
#' slurm dependencies so a single `sbatch run_pipeline.sh` runs the whole
#' thing in the correct order:
#'   1. msconvert   - raw files -> .mzML
#'   2. msdap       - import_dataset_diann() + analysis_quickstart()
#'   2b. saintq (optional) - performs saintq analysis for AP-MS data
#'   3. postprocess - MSDAP + SAINTq (optional) output -> app.R's CSVs/PNGs/xlsx/zip
#'   4. assemble    - lays those files out at finalPath/{data,www}/ and
#'                    writes a job-specific app.R
#'
#' NOTE: Optimized for Stowers Institute HPC cluster utilizing SLURM. Paths might need changing
#' if applying in different systems.
#'
#' @param inputPath Path where report.tsv (diann), sample_metadata.xlsx, contrasts.csv and the FASTA live.
#' @param outputPath Path where msdap_results/, plots/ and scripts/ are written.
#' @param rawFiles Path where the raw files are located.
#' @param jobname Job identifier, e.g. "PROT-1256". Used for output filenames and the final deploy path.
#' @param species Species used for all analyzes and gene lists in the Shinyapp. Options are "Hs" (human) and "Dr" (zebrafish). Defaults to "Hs".
#' @param controlGroup Group name used as the reference for the 40S/60S ribosome ratio plots. Should match with the group column in sample_metadata.xlsx. Defaults to "control"
#' @param fragpipeDir Directory where fragpipe .workflow file is. Default is inputPath.
#' @param saintq Logical. If TRUE, run MSDAP with AP-MS settings and add a SAINTq step plus the AP-MS tabs in the Shiny app. Defaults to FALSE.
#' @param templateAppPath Path to the master app.R template that gets customized per job. Defaults to template in gsptools package.
#' @param finalPath Where the finished Shiny app is deployed. Defaults to /home/usr/ShinyApps<jobname>.
#' @return Creates all scripts to import DIA-NN into msdap, post-process, and deploy the Shiny app.
#' @export

processDiannMSdap <- function(
    inputPath,
    outputPath,
    rawFiles,
    jobname,
    species = "Hs",
    controlGroup = "control",
    fragpipeDir = inputPath,
    saintq = FALSE,
    templateAppPath = system.file("templates", "app.R", package = "gsptools"),
    finalPath = file.path("/home", Sys.info()[["user"]], "ShinyApps", jobname)
    ) {

  # --- Validate inputs ---
  required <- c("sample_metadata.xlsx", "report.tsv", "contrasts.csv")
  missing  <- required[!file.exists(here::here(inputPath, required))]
  if (length(missing) > 0) {
    stop("Missing input files in ", inputPath, ": ", paste(missing, collapse = ", "), call. = FALSE)
  }

  # FASTA can be .fas or .fasta, so it can't go in the fixed-name vector
  if (length(c(Sys.glob(here::here(inputPath, "*.fas")),
               Sys.glob(here::here(inputPath, "*.fasta")))) == 0) {
    stop("Missing FASTA (.fas/.fasta) in ", inputPath, call. = FALSE)
  }

  if (saintq) {
    meta_cols <- names(readxl::read_excel(here::here(inputPath, "sample_metadata.xlsx"), n_max = 0))
    if (!all(c("type") %in% meta_cols)) {
      stop("sample_metadata.xlsx needs 'type' (T/C) columns when saintq = TRUE", call. = FALSE)
    }
  }

  if (!nzchar(templateAppPath) || !file.exists(templateAppPath)) {
    stop("Shiny template not found: '", templateAppPath, "'. ",
         "Is gsptools installed with inst/templates/app.R?", call. = FALSE)
  }

  stopifnot(grepl("^[A-Za-z0-9_.-]+$", jobname), species %in% c("Hs", "Dr"), is.logical(saintq))

  # --- Create directory structure ---
  scripts_dir <- file.path(outputPath, "scripts")
  dir.create(scripts_dir,                             recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(outputPath, "msdap_results"),  recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(outputPath, "plots"),          recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dirname(inputPath), "logs"),   recursive = TRUE, showWarnings = FALSE)
  if (saintq) dir.create(file.path(outputPath, "saintq_results"), recursive = TRUE, showWarnings = FALSE)

  # === Step 1: mzML conversion ===
  mzML_slurm_path <- file.path(scripts_dir, "msconvert.sh")
  writeLines(generateMsconvertScript(rawFiles = rawFiles,
                                    inputPath = inputPath,
                                    jobName = "msconvert",
                                    cpus = 15,
                                    mem = "100G"),
             mzML_slurm_path)

  # === Step 2: MSdap ===
  msdap_r_path     <- file.path(scripts_dir, "msdap_analysis.R")
  msdap_slurm_path <- file.path(scripts_dir, "msdap_analysis.sh")
  writeLines(generateMsdapScript(inputPath, outputPath, saintq = saintq), msdap_r_path)
  writeLines(generateSlurmScript(msdap_r_path, inputPath,
                                 jobName = "msdap",
                                 cpus = 15,
                                 mem = "100G"),
             msdap_slurm_path)

  # === Step 2b: SAINTq scoring of bait vs control ===
  saintq_slurm_path <- NULL
  if (saintq) {
    saintq_r_path     <- file.path(scripts_dir, "saintq.R")
    saintq_slurm_path <- file.path(scripts_dir, "saintq.sh")
    generateSaintqScript(saintq_r_path, saintq_slurm_path,
                         inputPath, outputPath,
                         jobname = jobname,
                         jobName = "saintq",
                         cpus = 4,
                         mem = "15G",
                         time = "01-00:00:00")
  }

  # === Step 3: Post-processing ===
  post_r_path     <- file.path(scripts_dir, "postprocessing.R")
  post_slurm_path <- file.path(scripts_dir, "postprocessing.sh")
  writeLines(generatePostprocessingScript(inputPath, outputPath, jobname, saintq = saintq, fragpipeDir), post_r_path)
  writeLines(generateSlurmScript(post_r_path, inputPath,
                                 jobName = "postprocess",
                                 cpus = 4,
                                 mem = "32G"),
             post_slurm_path)

  # === Step 4: Assemble the deploy-able Shiny app at finalPath ===
  assemble_r_path     <- file.path(scripts_dir, "assemble_shinyapp.R")
  assemble_slurm_path <- file.path(scripts_dir, "assemble_shinyapp.sh")
  writeLines(glue::glue('
library(gsptools)

generateShinyAppScript(
  outputPath      = "{file.path(outputPath)}",
  templateAppPath = "{templateAppPath}",
  jobname         = "{jobname}",
  species         = "{species}",
  controlGroup    = "{controlGroup}",
  saintq          = {saintq},
  finalPath       = "{finalPath}"
)
  '), assemble_r_path)
  writeLines(generateSlurmScript(assemble_r_path, inputPath,
                                 jobName = "assemble",
                                 cpus = 2,
                                 mem = "8G"),
             assemble_slurm_path)

  # === Master submission script, steps chained in execution order ===
  steps <- c(
    list(msconvert = mzML_slurm_path,
         msdap = msdap_slurm_path),
    if (saintq) list(saintq = saintq_slurm_path),
    list(postprocess = post_slurm_path,
         assemble = assemble_slurm_path)
  )

  pipeline_sh_path <- file.path(scripts_dir, "run_pipeline.sh")
  writeLines(
    generatePipelineSh(
      steps,
      inputPath = inputPath),
      pipeline_sh_path
  )

  # Making sure it can be executed
  system2("chmod", c("+x", pipeline_sh_path))

  message("=== All scripts generated ===")
  message("Output directory structure:")
  message("  ", scripts_dir, "/")
  message("    msconvert.sh")
  message("    msdap_analysis.R / msdap_analysis.sh", if (saintq) " (AP-MS settings)" else "")
  if (saintq) message("    saintq_analysis.R / saintq_analysis.sh")
  message("    postprocessing.R / postprocessing.sh")
  message("    assemble_shinyapp.R / assemble_shinyapp.sh")
  message("")
  message("Deployed app (after the pipeline finishes) will be at: ", finalPath)
  message("  ", finalPath, "/data  - CSVs, results.xlsx, results.zip")
  message("  ", finalPath, "/www   - chromatogram PNGs")
  message("  ", finalPath, "/app.R - customized for jobname = ", jobname)
  message("")
  message("To submit, run in terminal:")
  message("  sbatch ", pipeline_sh_path)
}
