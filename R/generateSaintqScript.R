#' Generates SAINTq scripts
#'
#' Generates R and bash scripts that creates the input table for SAINTq,
#' converts files dos2unix, runs SAINTq and saves its output in `outputPath`.
#'
#' @param saintq_r_path Path where saintq R script should be saved.
#' @param saintq_slurm_path Path where saintq slurm script should be saved.
#' @param inputPath Path where input files report.tsv (diann) and sample_metadata.xlsx are located.
#' @param outputPath Path where SAINTq results will be saved.
#' @param saintq_soft Path where saintq is called from.
#' @param jobname Name of job (e.g., PROT-1256).
#' @param jobName Name for SLURM job.
#' @param cpus Integer for how many cpus should be used for the submission. Defaults to 15.
#' @param mem How much memory should be allocated for the submission. This should be an integer followed by G, like 50G. Defaults to 100G.
#' @param time How much time should be requested for the submission. This should be integers with the following pattern: Days-Hours:Minutes:Seconds. Defaults to 1 day (01-00:00:00).
#' @return Creates scripts to run SAINTq in HPC
#' @keywords internal
#' @noRd

generateSaintqScript <- function(
    saintq_r_path,
    saintq_slurm_path,
    inputPath,
    outputPath,
    saintq_soft = "/home/gd2417/Software/saintq/saintq/bin/saintq",
    jobname,
    jobName = "saintq",
    cpus = 4,
    mem = "15G",
    time = "01-00:00:00"
    ) {

  log_dir <- file.path(dirname(inputPath), "logs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

  saintq_path  <- file.path(outputPath, "saintq_results")
  tables_path  <- file.path(outputPath, "tables")
  report_path <- here::here(inputPath, "report.tsv")
  metadata_path <- here::here(inputPath, "sample_metadata.xlsx")

  saintq_file <- file.path(outputPath, "saintq_results", paste0(jobname, "_SAINTq_frag_level.tsv"))
  saintq_name <- basename(saintq_file)

  #R script to generate input table
  saintq_R <- glue::glue(r'(
# ================================================================
# SAINTq processing
# ================================================================
library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)
library(readxl)
library(ggplot2)
library(gsptools)

jobname     <- "<<jobname>>"
saintq_path <- "<<saintq_path>>"
tables_path <- "<<tables_path>>"
metadata_path  <- "<<metadata_path>>"
report_path <- "<<report_path>>"
inputPath <- "<<inputPath>>"
outputPath <- "<<outputPath>>"

diannFragmentToSaintq(inputPath = inputPath, outputPath = outputPath, jobname = jobname)

  )', .open = "<<", .close = ">>")

  writeLines(saintq_R, saintq_r_path)

  # Generate param file for SAINTq
  # all settings are default for fragment type intensity
  param <- glue::glue(r'(
### SAINTq parameter file
## use # to mark a line as comment

## normalize control intensities
normalize_control=false

## name of file with intensities
input_filename=<<saintq_name>>

## type of intensity
## valid: protein, peptide, fragment
input_level=fragment

## column names
protein_colname=Protein
pep_colname=Peptide
frag_colname=Fragment

## control bait selection rules
compress_n_ctrl=100

## test bait replicate selection rules
compress_n_rep=100

## peptide selection rules
min_n_pep=3
best_prop_pep=0.5

## fragment selection rules
min_n_frag=3
best_prop_frag=0.5

  )', .open = "<<", .close = ">>")

param_file <- here::here(outputPath, "saintq_results", paste0(jobname, "_SAINTq_frag_param.txt"))
writeLines(param, param_file)

  # Bash script
  script <- glue::glue(r'(
#!/bin/bash
#SBATCH --job-name=<<jobName>>
#SBATCH --cpus-per-task=<<cpus>>
#SBATCH --mem=<<mem>>
#SBATCH --time=<<time>>
#SBATCH --output="<<log_dir>>/%j_%A_%a.out"
#SBATCH --error="<<log_dir>>/%j_%A_%a.err"
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=gd2417@stowers.org

cd <<saintq_path>>
mkdir -p <<log_dir>>

ml R/4.4.1
ml dos2unix/7.4.2

# create input table in R
Rscript <<saintq_r_path>>
RSCRIPT_EXIT=$?

# make sure both files are in unix format
# This is necessary since saintq dislikes any file that is formated a bit different
dos2unix <<param_file>>
dos2unix <<saintq_file>>

# Perform saintq
<<saintq_soft>> <<param_file>>
SAINTQ_EXIT=$?

echo "========================================="
echo "Done!"
echo "End time: $(date)"
echo "========================================="
echo "Resource usage:"
sacct -j $SLURM_JOB_ID \
--format=JobID,Elapsed,CPUTime,MaxRSS,State \
--units=G

command -v job_stats && job_stats $SLURM_JOB_ID | sed "s/\x1B\[[0-9;]*m//g"
echo "========================================="

if [ "$RSCRIPT_EXIT" -ne 0 ]; then
  echo "ERROR: Rscript /home/gd2417/tests/apms_test/real_test//scripts/saintq.R exited with status $RSCRIPT_EXIT" >&2
fi
if [ "$SAINTQ_EXIT" -ne 0 ]; then
  echo "ERROR: saintq exited with status $SAINTQ_EXIT" >&2
fi

# Exit with the first failure: R step first, then saintq
FINAL_EXIT=$RSCRIPT_EXIT
[ "$FINAL_EXIT" -eq 0 ] && FINAL_EXIT=$SAINTQ_EXIT
exit $FINAL_EXIT
  )', .open = "<<", .close = ">>")

  writeLines(script, saintq_slurm_path)

}
