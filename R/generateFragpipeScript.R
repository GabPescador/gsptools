#' Generates slurm script for submitting Fragpipe to HPC
#'
#' This function generates a slurm script to run Fragpipe on HPC.
#'
#' @param fragpipePath Path where your fragpipe files will be saved and where .workflow and .manifest files are located.
#' @param inputPath Path of 4_input folder where .workflow and .manifest will be copied to.
#' @param jobName Name for the slurm job submission. Defaults to "fragpipe".
#' @param cpus Integer for how many cpus should be used for the submission. Defaults to 20.
#' @param mem How much memory should be allocated for the submission. This should be an integer followed by G, like 50G. Defaults to 100G.
#' @param time How much time should be requested for the submission. This should be integers with the following pattern: Days-Hours:Minutes:Seconds. Defaults to 1 day (01-00:00:00).
#' @return Creates slurm script to run Fragpipe in HPC.
#' @keywords internal
#' @export

generateFragpipeScript <- function(
    fragpipePath,
    inputPath,
    jobName = "fragpipe",
    cpus = 30,
    mem = "200G",
    time = "01-00:00:00"
    ) {

  latest_manifest <- function(path) {
    files <- list.files(path, pattern = "\\.fp-manifest$", full.names = TRUE)
    if (length(files) == 0) return(NA_character_)
    files[which.max(file.mtime(files))]
  }

  latest_workflow <- function(path) {
    files <- list.files(path, pattern = "\\.workflow$", full.names = TRUE)
    if (length(files) == 0) return(NA_character_)
    files[which.max(file.mtime(files))]
  }

  log_dir <- file.path(dirname(inputPath), "logs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

  date <- paste0(format(Sys.Date(), "%Y%m%d"), "_results")
  workflow <- latest_workflow(fragpipePath)
  manifest <- latest_manifest(fragpipePath)

  if (is.na(manifest) || is.na(workflow)) {
    stop(
      "Missing required FragPipe file(s) in ", fragpipePath, ":\n",
      if (is.na(manifest)) "  - .fp-manifest\n",
      if (is.na(workflow)) "  - .workflow\n"
    )
  }

script  <- glue::glue(r'---(
#!/bin/bash
#SBATCH --job-name=<<jobName>>
#SBATCH --cpus-per-task=<<cpus>>
#SBATCH --mem=<<mem>>
#SBATCH --time=<<time>>
#SBATCH --output="<<log_dir>>/%j.out"
#SBATCH --error="<<log_dir>>/%j.err"
#SBATCH --mail-type=ALL


################################################################################
# USER-EDITABLE PARAMETERS
################################################################################

## Parent directory
DIR="<<fragpipePath>>"
## Output directory where files will be saved
OUTPUT="/"$DIR"/<<date>>"
## Path to workflow and manifest that were manually set with Fragpipe GUI
WORKFLOW="<<workflow>>"
MANIFEST="<<manifest>>"

## Software paths
TOOLS="/home/gd2417/Software/FragPipe/fragpipe-24.0/tools"
DIANN="/opt/apps/dev/containers/FragPipe/23.1/tools/diann-2.2.0/diann-linux"
FRAGPIPE="/home/gd2417/Software/FragPipe/fragpipe-24.0/bin/fragpipe"
PYTHON="/home/gd2417/miniconda3/envs/FragPipe2/bin/python3.10" #path to python environment

################################################################################
# END USER-EDITABLE PARAMETERS
################################################################################

# Activate FragPipe2 environment
source /home/gd2417/miniconda3/etc/profile.d/conda.sh
conda activate FragPipe2

mkdir -p $DIR"/logs/"
mkdir -p "$OUTPUT"
cd "$DIR"

# Set temporary directory for fragpipe
# This was necessary to prevent errors when running headless fragpipe
XDG_CONFIG_HOME="/scratch/gd2417/temp"
export XDG_CONFIG_HOME

# Print job information
echo "========================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $SLURM_NODELIST"
echo "Start time: $(date)"
echo "========================================="
echo "Allocated resources:"
echo "  CPUs: $SLURM_CPUS_PER_TASK"
echo "  Memory: ${SLURM_MEM_PER_NODE}M"
echo "  Time limit: 24 hours"
echo "========================================="

# Check if required files exist
if [[ ! -f "$WORKFLOW" ]]; then
  echo "ERROR: Workflow file not found: $WORKFLOW"
  exit 1
fi

if [[ ! -f "$MANIFEST" ]]; then
  echo "ERROR: Manifest file not found: $MANIFEST"
  exit 1
fi

echo "Starting FragPipe..."
echo "Output directory: $OUTPUT"
echo "========================================="

bash "$FRAGPIPE" --headless --workflow "$WORKFLOW" \
         --manifest "$MANIFEST" \
         --workdir "$OUTPUT" \
         --ram <<mem>> \
         --threads <<cpus>> \
         --config-diann "$DIANN" \
         --config-tools-folder "$TOOLS" \
         --config-python "$PYTHON" \
  && cp "$OUTPUT"/log_*.txt <<inputPath>>

echo "========================================="
echo "Done! Your results are in: $OUTPUT"
echo "End time: $(date)"
echo "To see resource usage, run job_stats $SLURM_JOB_ID"
echo "========================================="
echo " "
echo "========================================="
echo "Resource usage:"
sacct -j $SLURM_JOB_ID \
    --format=JobID,Elapsed,CPUTime,MaxRSS,State \
    --units=G

# also run job_stats if available
command -v job_stats && job_stats $SLURM_JOB_ID | sed 's/\x1B\[[0-9;]*m//g'
echo "========================================="
  )---', .open = "<<", .close = ">>", .trim = FALSE)

script_path <- paste0(fragpipePath, "/", format(Sys.Date(), "%Y%m%d"), "_fragpipe_script.sh")

writeLines(script, script_path)

invisible(
  file.copy(
    from = c(manifest, workflow),
    to = inputPath,
    overwrite = TRUE
  )
)
}
