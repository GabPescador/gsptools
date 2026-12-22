#' Generates slurm script for submitting msconvert to HPC
#'
#' This function generates a slurm script to convert raw vendor files (.raw,
#' .wiff/.wiff2, .d) to .mzML via msconvert (Singularity + Wine), then copies
#' the resulting .mzML files into the input directory.
#' It is a helper function for the processDiannMSdap.R function and MUST run
#' BEFORE generateMsdapScript.R, since MSDAP's QC report expects the .mzML
#' files to sit alongside report.tsv in `inputPath`.
#'
#' @param rawFiles Path where your raw files are located.
#' @param inputPath Path where input files are stored for processDiannMSdap.R function.
#' @param jobName Name for the slurm job submission. Defaults to "msconvert".
#' @param cpus Integer for how many cpus should be used for the submission. Defaults to 15.
#' @param mem How much memory should be allocated for the submission. This should be an integer followed by G, like 50G. Defaults to 100G.
#' @param time How much time should be requested for the submission. This should be integers with the following pattern: Days-Hours:Minutes:Seconds. Defaults to 1 day (01-00:00:00).
#' @return Creates slurm script to convert raw files and stage .mzML for MSdap.
#' @keywords internal
#' @noRd

generateMsconvertScript <- function(rawFiles,
                                    inputPath,
                                    jobName = "msconvert",
                                    cpus = 15,
                                    mem = "100G",
                                    time = "01-00:00:00") {

  log_dir <- file.path(dirname(inputPath), "logs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

  glue::glue(r'---(
#!/bin/bash
#SBATCH --job-name=<<jobName>>
#SBATCH --cpus-per-task=<<cpus>>
#SBATCH --mem=<<mem>>
#SBATCH --time=<<time>>
#SBATCH --output="<<log_dir>>/%j.out"
#SBATCH --error="<<log_dir>>/%j.err"
#SBATCH --mail-type=ALL

cd <<dirname(inputPath)>>
mkdir -p <<log_dir>>

# --- Config ---
MSCONVERT="/opt/apps/dev/containers/msconvert/1.0/pwiz-skyline-i-agree-to-the-vendor-licenses_latest.sif"
DIR_RAW="${1:-"<<rawFiles>>"}"
DIR_MZML="<<inputPath>>"
DIR_RAW="${DIR_RAW%/}"      # strip trailing slashes so relative paths are clean
DIR_MZML="${DIR_MZML%/}"

# A finished mzML is non-empty and ends with the index closing tag
# (assumes msconvert's default indexed output, i.e. no --noindex).
# This also catches truncated files left behind by older runs.
is_done() { [ -s "$1" ] && tail -c 200 "$1" | grep -q "</indexedmzML>"; }

# --- Remove temp folders left behind by a previously killed job ---
find "$DIR_MZML" -type d -name '.partial.*' -exec rm -rf {} + 2>/dev/null

# --- 1) List every supported raw input (null-delimited: safe for spaces) ---
RAW_FILES=()
while IFS= read -r -d '' f; do
  RAW_FILES+=("$f")
done < <(find "$DIR_RAW" \( -name '*.raw' -o -name '*.RAW' -o -name '*.wiff' -o -name '*.wiff2' -o -type d -name '*.d' \) -print0)

if [ "${#RAW_FILES[@]}" -eq 0 ]; then
  echo "ERROR: no raw files found under $DIR_RAW" >&2
  exit 1
fi

# --- 2) Map each raw file to the mzML it should produce. The subpath under
#        DIR_RAW is mirrored into DIR_MZML so same-named files from different
#        subfolders don't collide. EXPECTED[i] belongs to RAW_FILES[i]. ---
EXPECTED=()
for f in "${RAW_FILES[@]}"; do
  relpath="${f#"$DIR_RAW"/}"
  EXPECTED+=("$DIR_MZML/${relpath%.*}.mzML")
done

# --- 3) Check the output folder first: which files still need converting? ---
TODO=()
for i in "${!RAW_FILES[@]}"; do
  is_done "${EXPECTED[$i]}" || TODO+=("$i")
done
echo "${#RAW_FILES[@]} raw inputs; ${#TODO[@]} need conversion"
if [ "${#TODO[@]}" -eq 0 ]; then
  echo "All mzML files already present - skipping conversion."
fi

# --- 4) Convert missing files: temp folder first, move into place on success ---
FAILS=0
for i in "${TODO[@]}"; do
  f="${RAW_FILES[$i]}"
  f2="${EXPECTED[$i]}"
  outdir=$(dirname "$f2")
  mkdir -p "$outdir"
  tmpdir=$(mktemp -d "$outdir/.partial.XXXXXX")

  # Bruker .d needs ion mobility spectra combined
  EXTRA=()
  [[ "$f" == *.d ]] && EXTRA=(--combineIonMobilitySpectra)

  ok=0
  echo "Converting $f"
  if singularity exec -B /home/gd2417/mywineprefix:/mywineprefix "$MSCONVERT" \
       mywine msconvert --64 --zlib "${EXTRA[@]}" --filter "msLevel 1-1" \
       --outdir "$tmpdir" "$f"; then
    # Wine can exit 0 without writing anything, so also require exactly one output
    produced=()
    while IFS= read -r p; do produced+=("$p"); done < <(find "$tmpdir" -maxdepth 1 -name '*.mzML')
    if [ "${#produced[@]}" -eq 1 ] && [ -s "${produced[0]}" ]; then
      mv "${produced[0]}" "$f2" && ok=1    # rename to the expected name (atomic: same folder)
    fi
  fi
  rm -rf "$tmpdir"

  if [ "$ok" -eq 1 ]; then
    echo "Converted $f -> $f2"
  else
    echo "FAILED: $f" >&2
    FAILS=$((FAILS + 1))
  fi
done

# --- 5) Stage mzML files in inputPath. Only files mapped from this run's raw
#        inputs are touched, never unrelated mzML such as *_diatracer.mzML. ---
for f2 in "${EXPECTED[@]}"; do
  dest_file="$DIR_MZML/$(basename "$f2")"
  [ "$f2" -ef "$dest_file" ] && continue
  if is_done "$f2"; then
    if [ -e "$dest_file" ]; then
      echo "WARNING: $dest_file already exists, not overwriting with $f2" >&2
    else
      cp "$f2" "$dest_file"
    fi
  fi
done

# --- 6) Final verification: every expected mzML must exist and be complete ---
MISSING=0
for f2 in "${EXPECTED[@]}"; do
  is_done "$f2" || { echo "MISSING/INCOMPLETE: $f2" >&2; MISSING=$((MISSING + 1)); }
done

echo "========================================="
echo "Raw inputs: ${#RAW_FILES[@]} | converted this run: $(( ${#TODO[@]} - FAILS )) | failed: $FAILS | missing at end: $MISSING"
echo "End time: $(date)"
echo "========================================="
echo "Resource usage:"
sacct -j $SLURM_JOB_ID \
--format=JobID,Elapsed,CPUTime,MaxRSS,State \
--units=G

command -v job_stats && job_stats $SLURM_JOB_ID | sed "s/\x1B\[[0-9;]*m//g"
echo "========================================="

# Non-zero exit makes the afterok dependency block msdap
if [ "$FAILS" -ne 0 ] || [ "$MISSING" -ne 0 ]; then
  echo "ERROR: msconvert step incomplete" >&2
  exit 1
fi
exit 0
  )---', .open = "<<", .close = ">>")
}
