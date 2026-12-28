#!/bin/bash
# Runs the myRna-seq workflow as one Slurm job: one Snakemake process for every sample
# of the sample sheet, inside the container image, on one node.
#
#   cd /path/to/myRna-seq
#   mkdir -p logs/slurm
#   CONFIGFILE=config_myrun.yaml sbatch submit_snakemake_slurm.sh
#
# CLUSTER_SLURM_INSTRUCTIONS.md describes the setup and the choice between this script
# and submit_snakemake_slurm_array.sh (one sample per array task).
#
# Adapt the #SBATCH lines to your cluster. Slurm stops reading them at the first command,
# so keep them together here. A comment must be on its own line, as below.
#
#SBATCH --job-name=myrnaseq
# The account that Slurm charges. "sacctmgr show association where user=$USER" lists yours.
#SBATCH --account=<account>
# The partition (queue). "sinfo -s" lists the partitions.
#SBATCH --partition=<partition>
# The quality of service. Delete this line to get the default of your cluster.
#SBATCH --qos=<qos>
# CPUs, memory and time limit for the whole run. Snakemake uses all CPUs of the job.
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=1-00:00:00
# Make this folder before sbatch. The sbatch manual does not promise that Slurm creates it.
#SBATCH --output=logs/slurm/%x_%j.out
# Slurm sends SIGTERM to this script 120 seconds before the time limit, so that it can
# stop the workflow and remove its scratch folder.
#SBATCH --signal=B:TERM@120

set -euo pipefail

# ---- Settings. Change them here, or set them in the environment before sbatch. --------
# The container image with snakemake and every tool of the workflow on its PATH.
IMAGE=${IMAGE:-/path/to/rna_seq.sif}
# Folder for intermediate files (FASTQ copies, BAM files, the index). Node-local scratch
# is the usual choice. The job makes its own subfolder there and removes it at the end.
SCRATCH=${SCRATCH:-${TMPDIR:-/tmp}}
# The configuration file of the run, relative to the workflow folder or absolute.
CONFIGFILE=${CONFIGFILE:-config.yaml}
# Cores for Snakemake. The default is what --cpus-per-task gave the job.
CORES=${CORES:-${SLURM_CPUS_PER_TASK:-8}}
# Optional: process only these samples of the sheet, names separated by commas.
SELECTED_SAMPLES=${SELECTED_SAMPLES:-}
# Where a failed run leaves the logs of its workflow steps, in a subfolder <job id>. The
# job removes its scratch folder, and these logs would go with it.
STEP_LOG_DIR=${STEP_LOG_DIR:-logs/steps}
# 1: remove the lock of an earlier job before the run. A job that was killed leaves its
# lock in the workflow folder, and the next job then stops with "LockException". Use it
# only when no other job runs in this workflow folder.
UNLOCK=${UNLOCK:-0}
# Optional: folders outside the workflow folder that the run reads or writes (FASTQ
# files, reference, results), separated by commas. The container sees only the workflow
# folder, the scratch folder and these.
BIND=${BIND:-}
# ----------------------------------------------------------------------------------------

fail() { echo "ERROR: $*" >&2; exit 1; }

[[ -n "${SLURM_JOB_ID:-}" ]] || fail "submit this script with sbatch"
cd "${SLURM_SUBMIT_DIR:?}"
[[ -s Snakefile ]] || fail "no Snakefile in $PWD: submit from the workflow folder"
[[ -s "$CONFIGFILE" ]] || fail "the configuration file $CONFIGFILE does not exist"
[[ -s "$IMAGE" ]] || fail "the image $IMAGE does not exist: set IMAGE"
[[ -d "$SCRATCH" && -w "$SCRATCH" ]] || fail "the scratch folder $SCRATCH is not a writable folder on $(hostname)"
CONTAINER_TOOL=$(command -v apptainer || command -v singularity) || fail "no apptainer or singularity on $(hostname)"

# A job started from a login shell inherits its conda variables.
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_EXE CONDA_PYTHON_EXE CONDA_SHLVL CONDA_PROMPT_MODIFIER PYTHONPATH || true

WORKFLOW_DIR=$(realpath .)
case "$STEP_LOG_DIR" in /*) ;; *) STEP_LOG_DIR=$WORKFLOW_DIR/$STEP_LOG_DIR ;; esac
JOBDIR=$(realpath "$SCRATCH")/myrnaseq_${SLURM_JOB_ID}
[[ ! -e "$JOBDIR" ]] || fail "$JOBDIR exists already"

echo "job=$SLURM_JOB_ID node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} cores=$CORES start=$(date -Is)"
echo "workflow=$WORKFLOW_DIR commit=$(git -C "$WORKFLOW_DIR" rev-parse HEAD 2>/dev/null || cat "$WORKFLOW_DIR/COMMIT.txt" 2>/dev/null || echo unknown)"
echo "config=$CONFIGFILE image=$IMAGE container tool=$CONTAINER_TOOL"
echo "scratch folder=$JOBDIR free_gb=$(( $(df -Pk "$SCRATCH" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

STATE=FAILED
WORKFLOW_PID=""
# Copies the logs that the rules wrote into the scratch folder. With cleanup_processing
# the workflow has removed the folders of the finished samples, so what is left belongs
# to the samples that failed or did not finish.
save_step_logs() {
    local target=$STEP_LOG_DIR/$SLURM_JOB_ID folder
    for folder in "$JOBDIR"/processing/*/logs "$JOBDIR"/processing/merged/*/logs; do
        [[ -d "$folder" ]] || continue
        mkdir -p "$target/${folder#"$JOBDIR"/}"
        cp -r "$folder/." "$target/${folder#"$JOBDIR"/}/"
    done
    for folder in "$JOBDIR"/processing/*/cram; do
        [[ -s "$folder/cram_check.failed.tsv" ]] || continue
        mkdir -p "$target/${folder#"$JOBDIR"/}"
        cp "$folder/cram_check.failed.tsv" "$target/${folder#"$JOBDIR"/}/"
        echo "The details of the failed CRAM check are in $target/${folder#"$JOBDIR"/}/cram_check.failed.tsv"
        echo "A new job starts again from the FASTQ files, so there is no folder to remove before you submit it."
    done
    [[ -d "$target" ]] && echo "The logs of the workflow steps are in $target"
}
finish() {
    local code=$?
    trap - EXIT TERM INT
    # Slurm allows only a short time after a cancel or a time limit: report first.
    echo "state=$STATE exit=$code seconds=$SECONDS end=$(date -Is)"
    if [[ -n "$WORKFLOW_PID" ]] && kill -0 "$WORKFLOW_PID" 2>/dev/null; then
        # On SIGINT Snakemake stops its running steps. On SIGTERM it would wait for them.
        kill -INT "$WORKFLOW_PID" 2>/dev/null || true
        for _second in 1 2 3 4 5; do kill -0 "$WORKFLOW_PID" 2>/dev/null || break; sleep 1; done
        kill -KILL "$WORKFLOW_PID" 2>/dev/null || true
    fi
    [[ "$STATE" != COMPLETED && -d "$JOBDIR" ]] && { save_step_logs 2>/dev/null || true; }
    # Remove the scratch folder only when the path is the one this job made.
    if [[ "$JOBDIR" == */myrnaseq_"${SLURM_JOB_ID}" && -d "$JOBDIR" && ! -L "$JOBDIR" ]]; then
        rm -rf -- "$JOBDIR"
    fi
    exit "$code"
}
trap finish EXIT
# Slurm sends SIGTERM for scancel and near the time limit. The seconds left tell which.
# After the signal Slurm allows only a short time, so the handler asks Slurm nothing.
trap 'echo "The job received a signal, $(( ${SLURM_JOB_END_TIME:-0} - $(date +%s) )) s before its time limit."; exit 143' TERM INT

mkdir -p "$JOBDIR/home" "$JOBDIR/tmp"

bind_options=(--bind "$WORKFLOW_DIR" --bind "$JOBDIR")
IFS=, read -r -a extra_binds <<<"$BIND"
for folder in ${extra_binds[@]+"${extra_binds[@]}"}; do
    [[ -n "$folder" ]] && bind_options+=(--bind "$folder")
done

# The command that runs a program inside the image, in the workflow folder. It is a list
# and not a function, so that "$!" below is the container process itself.
in_container=("$CONTAINER_TOOL" exec --cleanenv
    --home "$JOBDIR/home"
    "${bind_options[@]}"
    --pwd "$WORKFLOW_DIR"
    --env "TMPDIR=$JOBDIR/tmp"
    --env "XDG_CACHE_HOME=$JOBDIR/home/.cache"
    --env "MPLCONFIGDIR=$JOBDIR/home/.matplotlib"
    --env "PYTHONDONTWRITEBYTECODE=1"
    --env "LC_ALL=C.UTF-8"
    "$IMAGE")

# Check, inside the container, that the workflow will find its inputs. The workflow
# itself ends without an error and without results when it cannot read the sample sheet.
# The check also writes the results folder and the name of every result folder to expect.
"${in_container[@]}" python3 - "$CONFIGFILE" "$SELECTED_SAMPLES" "$JOBDIR/expected.txt" <<'PREFLIGHT' \
    || fail "the container cannot see every input. Write paths outside the workflow folder as absolute paths, and give their folders in BIND with the same spelling"
import csv, os, sys, yaml

config_path, selected, out_path = sys.argv[1:4]
with open(config_path) as handle:
    config = yaml.safe_load(handle)
missing = []

def need(path, what):
    if not path or not os.path.exists(os.path.expanduser(str(path))):
        missing.append(f"{what}: {path}")

need(config.get("reference_fasta"), "reference_fasta of the configuration file")
need(config.get("gtf_file"), "gtf_file of the configuration file")
sheet = config.get("samples_csv")
need(sheet, "samples_csv of the configuration file")
names = []
if not missing:
    wanted = [name for name in selected.split(",") if name] or list(config.get("selected_samples") or [])
    with open(sheet, newline="") as handle:
        for row in csv.DictReader(handle):
            sample = (row.get("sample_name") or "").strip()
            if not sample or (wanted and sample not in wanted):
                continue
            name = (row.get("run_tag") or "").strip() or sample
            if name not in names:
                names.append(name)
            if (row.get("source_type") or "").strip() == "local":
                for column in ("file_path_1", "file_path_2"):
                    if (row.get(column) or "").strip():
                        need(row[column].strip(), f"{column} of sample {sample}")
    if not names:
        missing.append(f"no sample of {sheet} is selected")
for line in missing:
    print(f"ERROR: not found inside the container: {line}", file=sys.stderr)
if missing:
    sys.exit(1)
with open(out_path, "w") as handle:
    handle.write(os.path.abspath(str(config.get("results_dir") or "results")) + "\n")
    handle.write("\n".join(names) + "\n")
print(f"inputs found inside the container: {len(names)} result folders to make")
PREFLIGHT

config_values=("processing_dir=$JOBDIR/processing" "cleanup_processing=True")
[[ -n "$SELECTED_SAMPLES" ]] && config_values+=("selected_samples=$SELECTED_SAMPLES")

if [[ "$UNLOCK" == 1 ]]; then
    "${in_container[@]}" snakemake --unlock --configfile "$CONFIGFILE" --config "${config_values[@]}"
fi

# Snakemake runs inside the image without --use-conda, so every rule uses the tools of the
# image. processing_dir goes to scratch, and the workflow copies the results of each sample
# to results_dir of the configuration file. --keep-going lets the other samples finish
# when one sample fails. --rerun-incomplete repeats a step that an earlier job left half
# done.
"${in_container[@]}" snakemake \
    --cores "$CORES" \
    --configfile "$CONFIGFILE" \
    --config "${config_values[@]}" \
    --keep-going \
    --rerun-incomplete \
    --latency-wait 60 &
WORKFLOW_PID=$!
# The workflow runs in the background and the script waits for it. A shell handles a
# signal only between two commands, and "wait" ends as soon as a signal arrives.
workflow_exit=0
wait "$WORKFLOW_PID" || workflow_exit=$?
WORKFLOW_PID=""

# A sample is finished when the workflow has written copy_complete.txt into its result
# folder. List the samples that are not.
results_dir=$(sed -n 1p "$JOBDIR/expected.txt")
expected=0 unfinished=()
while IFS= read -r name; do
    [[ -n "$name" ]] || continue
    expected=$(( expected + 1 ))
    [[ -s "$results_dir/$name/copy_complete.txt" ]] || unfinished+=("$name")
done < <(tail -n +2 "$JOBDIR/expected.txt")
echo "result folders: $(( expected - ${#unfinished[@]} )) of $expected are complete in $results_dir"
if (( ${#unfinished[@]} > 0 )); then
    echo "without a complete result folder: ${unfinished[*]}"
fi
(( workflow_exit == 0 )) || fail "the workflow ended with exit code $workflow_exit"
(( ${#unfinished[@]} == 0 )) || fail "the workflow ended without an error, but ${#unfinished[@]} result folders are not complete"
STATE=COMPLETED
