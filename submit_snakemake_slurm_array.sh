#!/bin/bash
# Runs the myRna-seq workflow for one sample as one task of a Slurm job array, inside the
# container image.
#
#   cd /path/to/myRna-seq
#   mkdir -p logs/slurm
#   bash submit_snakemake_slurm_array.sh --tasks        # lists the tasks, on the login node
#   sbatch --array=1-N%K submit_snakemake_slurm_array.sh
#   bash submit_snakemake_slurm_array.sh --status <array job id> [<array job id> ...]
#
# N is the number of tasks and K the number of tasks that run at the same time. A task is
# one line of the sample sheet, or all lines that share a run_tag: the workflow merges
# those, so they stay together. Task i is the i-th such unit in the order of the sheet.
#
# A task works in a folder of its own, <WORK_ROOT>/myrnaseq_<name>_<array job id>_<task>.
# It copies the
# workflow code there, runs Snakemake for its sample, checks the result, copies the result
# folder to RESULTS_DIR/<name> and removes its folder. RESULTS_DIR/<name> appears only
# when it is complete. When it exists already, the task asks the workflow whether the
# results fit the sample sheet and the configuration file. The task then ends at once: as
# completed when nothing is missing, otherwise as failed with the reason. It never changes
# a result folder that exists, so a whole array can be submitted again without harm.
#
# CLUSTER_SLURM_INSTRUCTIONS.md describes the setup, the choice between this script and
# submit_snakemake_slurm.sh, and how to find and repeat a failed task.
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
# CPUs, memory and time limit of one task. The instructions give the values that were used
# for small, medium and large samples.
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=1-00:00:00
# Make this folder before sbatch. The sbatch manual does not promise that Slurm creates it.
#SBATCH --output=logs/slurm/%x_%A_%a.out
# Slurm sends SIGTERM to this script 120 seconds before the time limit, so that it can
# stop the workflow and remove its folder.
#SBATCH --signal=B:TERM@120

set -euo pipefail

# ---- Settings. Change them here, or set them in the environment before sbatch. --------
# The folder that sbatch was called from. Relative paths below start here.
BASE=${SLURM_SUBMIT_DIR:-$PWD}
# The workflow folder: Snakefile, rules/ and envs/.
WORKFLOW_DIR=${WORKFLOW_DIR:-$BASE}
# The container image with snakemake and every tool of the workflow on its PATH.
IMAGE=${IMAGE:-/path/to/rna_seq.sif}
# Where a task makes its folder: node-local scratch, or a folder on the shared file
# system. A task needs about seven times the size of its compressed FASTQ files. For a
# sample that the workflow downloads from the Sequence Read Archive, see SRA_SPACE_CHECK.
WORK_ROOT=${WORK_ROOT:-${TMPDIR:-/tmp}}
# The configuration file. The script overrides the paths, the sample selection and the
# thread counts, and takes every other setting from this file.
CONFIGFILE=${CONFIGFILE:-config.yaml}
# The sample sheet with every sample of the array.
SAMPLES_CSV=${SAMPLES_CSV:-samples.csv}
# Reference FASTA (name ending in .fa) and annotation (GTF or GFF). The task uses the
# bowtie2 index next to the FASTA when the file REFERENCE.md5 in the same folder lists the
# md5 of the FASTA and of the six index files, and all of them match. Otherwise the
# workflow builds the index in every task.
REFERENCE_FASTA=${REFERENCE_FASTA:-/path/to/genome.fa}
GTF_FILE=${GTF_FILE:-/path/to/annotation.gtf}
# Where the finished result folders go, one per task.
RESULTS_DIR=${RESULTS_DIR:-results}
# Threads for the steps of the workflow that use several. The default is what
# --cpus-per-task gave the task.
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
# 1: download every FASTQ file whose path in the sheet starts with https:// or http://
# before the workflow starts, check it against the md5 of the sheet, and give it to the
# workflow as a local file. 0: leave the sheet as it is.
DOWNLOAD=${DOWNLOAD:-0}
# The download gate (see slurm_download_lib.sh): a folder on the shared file system, and
# the number of tasks that download at the same time.
export GATE_DIR=${GATE_DIR:-download_slots}
export GATE_SLOTS=${GATE_SLOTS:-8}
# Optional: the number of feature rows that each count table must have.
EXPECTED_FEATURES=${EXPECTED_FEATURES:-}
# Where a failed task leaves the logs of its workflow steps, in a subfolder
# <name>_<array job id>_<task>. The task removes its own folder, and these logs would go
# with it.
STEP_LOG_DIR=${STEP_LOG_DIR:-logs/steps}
# 1: keep the folder of a failed task for inspection. Use it with WORK_ROOT on the shared
# file system, and remove the folder by hand.
KEEP_FAILED=${KEEP_FAILED:-0}
# A sample with the source sra_paired has no FASTQ file when the task starts: the workflow
# downloads its run from the Sequence Read Archive (SRA). 1: before the workflow starts, ask
# the SRA for the numbers of spots and bases of the run, estimate the space from them, and
# stop the task when the SRA gives no usable answer. 0: do not ask. The check of the free
# space then leaves these samples out, and the log says so.
SRA_SPACE_CHECK=${SRA_SPACE_CHECK:-1}
# The seconds that one question to the SRA may take, and the number of attempts.
SRA_QUERY_SECONDS=${SRA_QUERY_SECONDS:-60}
SRA_QUERY_TRIES=${SRA_QUERY_TRIES:-3}
# ----------------------------------------------------------------------------------------

fail() { echo "ERROR: $*" >&2; exit 1; }
absolute() { case "$1" in /*) echo "$1" ;; *) echo "$BASE/$1" ;; esac; }

SAMPLES_CSV=$(absolute "$SAMPLES_CSV")
RESULTS_DIR=$(absolute "$RESULTS_DIR")
GATE_DIR=$(absolute "$GATE_DIR")
STEP_LOG_DIR=$(absolute "$STEP_LOG_DIR")

# Prints one line per task: task number, name of the result folder, names of its samples.
# The sheet is read as plain comma-separated text: a field must not contain a comma.
task_table() {
    awk -F, '
        { sub(/\r$/, "") }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        /^[[:space:]]*$/ { next }
        {
            name = $(col["sample_name"])
            unit = name
            if (("run_tag" in col) && $(col["run_tag"]) != "") unit = $(col["run_tag"])
            if (!(unit in number)) { number[unit] = ++n; order[n] = unit }
            members[unit] = (members[unit] == "" ? name : members[unit] "," name)
        }
        END { for (i = 1; i <= n; i++) printf "%d\t%s\t%s\n", i, order[i], members[order[i]] }
    ' "$SAMPLES_CSV"
}

[[ -s "$SAMPLES_CSV" ]] || fail "the sample sheet $SAMPLES_CSV does not exist"
header=$(head -n 1 "$SAMPLES_CSV")
header=${header%$'\r'}
IFS=, read -r -a columns <<<"$header"
# Prints the position of a column of the sheet, counted from 0, or -1.
column_of() { local i; for i in "${!columns[@]}"; do [[ "${columns[$i]}" == "$1" ]] && { echo "$i"; return; }; done; echo -1; }
for needed in sample_name source_type file_path_1; do
    (( $(column_of "$needed") >= 0 )) || fail "$SAMPLES_CSV has no column $needed"
done

if [[ "${1:-}" == --tasks ]]; then
    printf 'task\tname\tsamples\n'
    task_table
    exit 0
fi

if [[ "${1:-}" == --status ]]; then
    # One line per task: completed when the result folder is there, otherwise the state
    # that Slurm reports for the newest job of the task in the given arrays. A failed job
    # that is newer than the results shows too, because they may not fit its settings.
    shift
    (( $# >= 1 )) || fail "give the job id of every array that was submitted for this sheet"
    records=$(sacct -j "$(IFS=,; echo "$*")" -P -n --format=JobID,State,Elapsed,MaxRSS,Submit)
    printf 'task\tname\tstate\tjob\telapsed\tmax_rss\n'
    while IFS=$'\t' read -r task name _samples; do
        finished=0 made_by=""
        if [[ -s "$RESULTS_DIR/$name/copy_complete.txt" ]]; then
            finished=1
            # The task that made the results wrote its id next to them.
            [[ -s "$RESULTS_DIR/$name/slurm_job.txt" ]] && read -r made_by < "$RESULTS_DIR/$name/slurm_job.txt"
        fi
        printf '%s\t%s\t' "$task" "$name"
        awk -F'|' -v task="$task" -v finished="$finished" -v made_by="$made_by" '
            # The newest job is the one with the latest time of submission. sacct does not
            # promise an order of its rows.
            function note(job, word, time, submitted) {
                state[job] = word; elapsed[job] = time
                if (newest == "" || submitted >= newest_time) { newest = job; newest_time = submitted }
            }
            { split($1, id, "."); n = split(id[1], part, "_") }
            n == 2 && part[2] == task && id[2] == "" { split($2, words, " "); note(id[1], words[1], $3, $5) }
            n == 2 && part[2] == task && id[2] == "batch" { rss[id[1]] = $4 }
            # Tasks that still wait share one line, for example 123_[4,6-9%2].
            n == 2 && part[2] ~ /^\[/ {
                spec = part[2]; gsub(/[][]/, "", spec); sub(/%.*/, "", spec)
                pieces = split(spec, piece, ",")
                for (k = 1; k <= pieces; k++) {
                    step = 1
                    if (split(piece[k], with_step, ":") == 2) { step = with_step[2]; piece[k] = with_step[1] }
                    ends = split(piece[k], range, "-")
                    if (ends == 1) range[2] = range[1]
                    if (task + 0 >= range[1] + 0 && task + 0 <= range[2] + 0 && (task - range[1]) % step == 0)
                        note(part[1] "_" task, "PENDING", "", $5)
                }
            }
            END {
                word = state[newest]; job = newest
                if (word == "") label = "waiting or not submitted"
                else if (word == "RUNNING" || word == "COMPLETING") label = "running"
                else if (word == "PENDING" || word == "REQUEUED") label = "waiting"
                # A node can see a folder that another node made some seconds late.
                else if (word == "COMPLETED") label = "ended, result folder not seen"
                else label = "failed: " word
                if (finished && label ~ /^failed/) label = label ", older results exist"
                else if (finished) { label = "completed"; if (made_by != "") job = made_by }
                printf "%s\t%s\t%s\t%s\n", label, job, elapsed[job], rss[job]
            }' <<<"$records"
    done < <(task_table)
    exit 0
fi

[[ -n "${SLURM_ARRAY_TASK_ID:-}" && -n "${SLURM_JOB_ID:-}" ]] || fail "submit this script with sbatch --array, or call it with --tasks or --status"

IFS=$'\t' read -r _task NAME MEMBERS < <(task_table | awk -F'\t' -v task="$SLURM_ARRAY_TASK_ID" '$1 == task') || true
[[ -n "${NAME:-}" ]] || fail "the sample sheet has no task $SLURM_ARRAY_TASK_ID: it has $(task_table | wc -l) tasks"
[[ "$NAME" =~ ^[A-Za-z0-9._-]+$ ]] || fail "the name '$NAME' has characters other than letters, digits, dot, underscore and minus"

echo "task=$SLURM_ARRAY_TASK_ID name=$NAME samples=$MEMBERS job=$SLURM_JOB_ID array=${SLURM_ARRAY_JOB_ID:-none}_${SLURM_ARRAY_TASK_ID}"
echo "node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} threads=$THREADS mem_mb=${SLURM_MEM_PER_NODE:-?} start=$(date -Is)"

# The lines of the sheet that belong to this task. The last line of a sheet can lack its
# line end: "read" then fails, but it has filled the variable.
c_name=$(column_of sample_name)
rows=() found=""
while IFS= read -r row || [[ -n "$row" ]]; do
    row=${row%$'\r'}
    IFS=, read -r -a field <<<"$row"
    [[ -n "${field[$c_name]:-}" && ",$MEMBERS," == *",${field[$c_name]},"* ]] || continue
    rows+=("$row")
    found+=${found:+,}${field[$c_name]}
done < <(tail -n +2 "$SAMPLES_CSV")
[[ "$found" == "$MEMBERS" ]] || fail "the task list gives $NAME the samples $MEMBERS, but the lines read from $SAMPLES_CSV are for: ${found:-no sample}. Check these lines of the sheet, and do not change the sheet while tasks run"

WORKFLOW_DIR=$(realpath "$(absolute "$WORKFLOW_DIR")")
CONFIGFILE=$(absolute "$CONFIGFILE")
REFERENCE_FASTA=$(realpath "$(absolute "$REFERENCE_FASTA")")
GTF_FILE=$(realpath "$(absolute "$GTF_FILE")")
[[ -s "$WORKFLOW_DIR/Snakefile" && -d "$WORKFLOW_DIR/rules" ]] || fail "no workflow code in $WORKFLOW_DIR: set WORKFLOW_DIR"
[[ -s "$CONFIGFILE" ]] || fail "the configuration file $CONFIGFILE does not exist"
[[ -s "$IMAGE" ]] || fail "the image $IMAGE does not exist: set IMAGE"
[[ -s "$REFERENCE_FASTA" && "$REFERENCE_FASTA" == *.fa ]] || fail "REFERENCE_FASTA must be an existing file with a name ending in .fa: $REFERENCE_FASTA"
[[ -s "$GTF_FILE" ]] || fail "the annotation $GTF_FILE does not exist: set GTF_FILE"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be a number above 0, not '$THREADS'"
[[ "$SRA_SPACE_CHECK" == 0 || "$SRA_SPACE_CHECK" == 1 ]] || fail "SRA_SPACE_CHECK must be 0 or 1, not '$SRA_SPACE_CHECK'"
[[ "$SRA_QUERY_SECONDS" =~ ^[1-9][0-9]*$ ]] || fail "SRA_QUERY_SECONDS must be a number above 0, not '$SRA_QUERY_SECONDS'"
[[ "$SRA_QUERY_TRIES" =~ ^[1-9][0-9]*$ ]] || fail "SRA_QUERY_TRIES must be a number above 0, not '$SRA_QUERY_TRIES'"
[[ -d "$WORK_ROOT" && -w "$WORK_ROOT" ]] || fail "the work root $WORK_ROOT is not a writable folder on $(hostname)"
CONTAINER_TOOL=$(command -v apptainer || command -v singularity) || fail "no apptainer or singularity on $(hostname)"

# A job started from a login shell inherits its conda variables.
unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_EXE CONDA_PYTHON_EXE CONDA_SHLVL CONDA_PROMPT_MODIFIER PYTHONPATH || true

mkdir -p "$RESULTS_DIR"
RESULTS_DIR=$(realpath "$RESULTS_DIR")
WORK_ROOT=$(realpath "$WORK_ROOT")
# The id of this task as the name of its log file has it: <array job id>_<task>.
RUN_ID=${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
JOBDIR=$WORK_ROOT/myrnaseq_${NAME}_${RUN_ID}
INCOMING=$RESULTS_DIR/.incoming_${NAME}_${RUN_ID}
[[ ! -e "$JOBDIR" ]] || fail "$JOBDIR exists already"

echo "workflow=$WORKFLOW_DIR commit=$(git -C "$WORKFLOW_DIR" rev-parse HEAD 2>/dev/null || cat "$WORKFLOW_DIR/COMMIT.txt" 2>/dev/null || echo unknown)"
echo "config=$CONFIGFILE image=$IMAGE container tool=$CONTAINER_TOOL"
echo "job folder=$JOBDIR free_gb=$(( $(df -Pk "$WORK_ROOT" | awk 'NR==2 {print $4}') / 1024 / 1024 ))"

STATE=FAILED
WORKFLOW_PID=""
QUERY_PID=""
# Copies the logs that Snakemake and its rules wrote into the job folder.
save_step_logs() {
    local target=$STEP_LOG_DIR/${NAME}_${RUN_ID} folder
    for folder in "$JOBDIR"/processing/*/logs "$JOBDIR"/processing/merged/*/logs "$JOBDIR"/.snakemake/log; do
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
    # A question to the SRA that still runs. Its time limit forwards the signal.
    if [[ -n "$QUERY_PID" ]]; then kill "$QUERY_PID" 2>/dev/null || true; fi
    [[ "$DOWNLOAD" == 1 ]] && { gate_release || true; }
    [[ "$STATE" != COMPLETED && -d "$JOBDIR" ]] && { save_step_logs 2>/dev/null || true; }
    # Remove the job folder only when the path is the one this task made.
    if [[ "$STATE" != COMPLETED && "$KEEP_FAILED" == 1 ]]; then
        echo "The job folder $JOBDIR is kept because the task failed."
    elif [[ "$JOBDIR" == */myrnaseq_"${NAME}"_"${RUN_ID}" && -d "$JOBDIR" && ! -L "$JOBDIR" ]]; then
        rm -rf -- "$JOBDIR"
    fi
    if [[ -d "$INCOMING" ]]; then
        rm -rf -- "$INCOMING"
    fi
    rm -f -- "$INCOMING.gtf"
    exit "$code"
}
trap finish EXIT
# Slurm sends SIGTERM for scancel and near the time limit. The seconds left tell which.
# After the signal Slurm allows only a short time, so the handler asks Slurm nothing.
trap 'echo "The job received a signal, $(( ${SLURM_JOB_END_TIME:-0} - $(date +%s) )) s before its time limit."; exit 143' TERM INT

if [[ "$DOWNLOAD" == 1 ]]; then
    [[ -s "$WORKFLOW_DIR/slurm_download_lib.sh" ]] || fail "DOWNLOAD=1 needs slurm_download_lib.sh in $WORKFLOW_DIR"
    source "$WORKFLOW_DIR/slurm_download_lib.sh"
fi

mkdir -p "$JOBDIR/home" "$JOBDIR/tmp" "$JOBDIR/fastq" "$JOBDIR/processing/reference"
cp -r "$WORKFLOW_DIR/Snakefile" "$WORKFLOW_DIR/rules" "$JOBDIR/"
[[ -d "$WORKFLOW_DIR/envs" ]] && cp -r "$WORKFLOW_DIR/envs" "$JOBDIR/"
cp "$CONFIGFILE" "$JOBDIR/config.yaml"
cd "$JOBDIR"

# Runs Snakemake inside the image, in the job folder:
#   start_workflow <results folder> <processing folder> <sample sheet> [option of snakemake ...]
# The function starts it in the background and sets WORKFLOW_PID. It gives the container
# the job folder, and the folders in bind_folders read-only. A folder is bound after the
# folders that contain it. Snakemake runs without --use-conda, so every rule uses the tools
# of the image. The task has one sample, so every step may use all threads of the task.
start_workflow() {
    local results=$1 processing=$2 sheet=$3 folder bind_options=()
    shift 3
    while IFS= read -r folder; do
        if [[ "$folder" == "$JOBDIR" ]]; then
            bind_options+=(--bind "$folder")
        else
            bind_options+=(--bind "$folder:$folder:ro")
        fi
    done < <(printf '%s\n' "$JOBDIR" "${bind_folders[@]}" | LC_ALL=C sort -u)
    "$CONTAINER_TOOL" exec --cleanenv \
        --home "$JOBDIR/home" \
        "${bind_options[@]}" \
        --pwd "$JOBDIR" \
        --env "TMPDIR=$JOBDIR/tmp" \
        --env "XDG_CACHE_HOME=$JOBDIR/home/.cache" \
        --env "MPLCONFIGDIR=$JOBDIR/home/.matplotlib" \
        --env "PYTHONDONTWRITEBYTECODE=1" \
        --env "LC_ALL=C.UTF-8" \
        "$IMAGE" \
        snakemake "$@" \
        --cores "$THREADS" \
        --configfile config.yaml \
        --config "samples_csv=$sheet" "selected_samples=$MEMBERS" \
            "processing_dir=$processing" "results_dir=$results" "benchmark_dir=benchmarks" \
            "reference_fasta=$REFERENCE_FASTA" "gtf_file=$GTF_FILE" \
            "cores_align=$THREADS" "cores_nanopore_align=$THREADS" "cores_index=$THREADS" \
            "cores_fastp=$THREADS" "cores_coverage=$THREADS" "cores_flagstat=$THREADS" \
            "cores_featurecounts=$THREADS" "cleanup_processing=False" \
        >&"$WORKFLOW_OUT" 2>&"$WORKFLOW_ERR" &
    WORKFLOW_PID=$!
}
# Waits for the workflow and sets workflow_exit. A shell handles a signal only between two
# commands, and "wait" ends as soon as a signal arrives.
wait_for_workflow() {
    workflow_exit=0
    wait "$WORKFLOW_PID" || workflow_exit=$?
    WORKFLOW_PID=""
}
WORKFLOW_OUT=1 WORKFLOW_ERR=2
bind_folders=("$(dirname "$REFERENCE_FASTA")" "$(dirname "$GTF_FILE")")

# The result folder exists already. A dry run of the workflow tells whether the results
# are finished for this sheet and this configuration file. The workflow sees them through a
# link in the job folder, and their folder is bound read-only.
if [[ -e "$RESULTS_DIR/$NAME" ]]; then
    echo "The result folder $RESULTS_DIR/$NAME exists already. Checking whether it is finished for these settings."
    mkdir -p check/results
    ln -s "$RESULTS_DIR/$NAME" "check/results/$NAME"
    { echo "$header"; printf '%s\n' "${rows[@]}"; } > check/samples.csv
    exec 3> check/output.txt 4> check/errors.txt
    WORKFLOW_OUT=3 WORKFLOW_ERR=4
    bind_folders+=("$RESULTS_DIR/$NAME")
    start_workflow check/results check/processing check/samples.csv --dry-run
    wait_for_workflow
    exec 3>&- 4>&-
    # Prints a file with the real path of the results in place of the link.
    with_real_path() { local text; text=$(<"$1"); text=${text//"$JOBDIR/check/results"/check/results}; echo "${text//check\/results/$RESULTS_DIR}"; }
    remedy="The task changed nothing. This script never replaces a result folder. To make the results again, move $RESULTS_DIR/$NAME aside, for example to $RESULTS_DIR/$NAME.previous, or set a new RESULTS_DIR. Then submit the task again"
    if ! grep -q '^Effective samples to process: ' check/output.txt; then
        with_real_path check/output.txt
        with_real_path check/errors.txt
        fail "the workflow did not accept the existing results or the settings. The messages above say why. $remedy"
    fi
    if ! grep -qx 'Effective samples to process: 0' check/output.txt; then
        fail "the results in $RESULTS_DIR/$NAME are not finished for these settings: a file is missing that the configuration file asks for. $remedy"
    fi
    if (( workflow_exit != 0 )); then
        with_real_path check/output.txt
        with_real_path check/errors.txt
        fail "the check of the existing results ended with exit code $workflow_exit. The messages above say why. $remedy"
    fi
    if grep -q '^Note: The finished results of ' check/output.txt; then
        with_real_path check/output.txt | grep '^Note: The finished results of '
        fail "the results in $RESULTS_DIR/$NAME are not those of the sample sheet. $remedy"
    fi
    echo "The results are finished for these settings. Nothing to do."
    STATE=COMPLETED
    exit 0
fi

# The workflow copies FASTA and annotation into processing/reference when they are not
# there, and builds the bowtie2 index when it is missing. An index next to the FASTA is
# used only when REFERENCE.md5 proves that it belongs to this FASTA. File times prove
# nothing here. The check reads the copies in the job folder, which are the files that the
# workflow uses. The index is copied after the FASTA, so it is newer and Snakemake keeps it.
INDEX_NAME=$(basename "${REFERENCE_FASTA%.fa}")
INDEX_FILES=("$INDEX_NAME".{1,2,3,4,rev.1,rev.2}.bt2)
# Copies the index and checks it. Sets index_problem when the index cannot be used.
stage_index() {
    local source=$(dirname "$REFERENCE_FASTA") file listed
    for file in "${INDEX_FILES[@]}"; do
        [[ -s "$source/$file" ]] || { index_problem="$source has no file $file"; return; }
    done
    [[ -s "$source/REFERENCE.md5" ]] || { index_problem="$source has no file REFERENCE.md5"; return; }
    cp -p "$REFERENCE_FASTA" "$GTF_FILE" processing/reference/
    for file in "${INDEX_FILES[@]}"; do cp "$source/$file" processing/reference/; done
    for file in "$INDEX_NAME.fa" "${INDEX_FILES[@]}"; do
        # A line of md5sum holds the md5, a space, a space or a star, and the name.
        listed=$(awk -v name="$file" '{ found = substr($0, length($1) + 3); sub(/^\.\//, "", found) } found == name { print $1 }' "$source/REFERENCE.md5")
        [[ -n "$listed" ]] || { index_problem="$source/REFERENCE.md5 does not list $file"; return; }
        [[ "$listed" == "$(md5sum < "processing/reference/$file" | cut -d ' ' -f 1)" ]] || { index_problem="$file does not have the md5 that $source/REFERENCE.md5 lists"; return; }
    done
}
index_problem=""
stage_index
if [[ -z "$index_problem" ]]; then
    echo "bowtie2 index: copied from $(dirname "$REFERENCE_FASTA"), md5 checked"
else
    for file in "${INDEX_FILES[@]}"; do rm -f -- "processing/reference/$file"; done
    echo "bowtie2 index: the workflow builds it in this task, because $index_problem"
fi

# Asks the SRA for the numbers of spots and bases of one run:
#   sra_counts <accession>
# A spot is one sequenced fragment with all its reads, for paired reads one pair. vdb-dump
# of the image reads both numbers from the run in one call, so they belong together. The
# function sets sra_spots and sra_bases, or it sets sra_problem to the reason why there is
# no usable answer. An exit code of 0 proves nothing: the answer must be one line with two
# numbers. The call runs in the background, so that a signal ends the wait at once.
sra_counts() {
    local accession=$1 status=0 lines=() message=""
    sra_spots="" sra_bases="" sra_problem=""
    timeout -k 10 "$SRA_QUERY_SECONDS" "$CONTAINER_TOOL" exec --cleanenv \
        --home "$JOBDIR/home" --bind "$JOBDIR" --pwd "$JOBDIR" \
        --env "TMPDIR=$JOBDIR/tmp" --env "LC_ALL=C.UTF-8" \
        "$IMAGE" \
        vdb-dump "$accession" -R 1 -C SPOT_COUNT,BASE_COUNT -f csv \
        > sra_answer.txt 2> sra_errors.txt < /dev/null &
    QUERY_PID=$!
    wait "$QUERY_PID" || status=$?
    QUERY_PID=""
    # Read at most 1000 bytes: a wrong answer can be long. A null byte becomes a question
    # mark, so that it cannot hide what follows it.
    mapfile -t lines < <(head -c 1000 sra_answer.txt 2>/dev/null | tr '\0' '?')
    message=$(head -c 300 sra_errors.txt 2>/dev/null | tr '\n\0' ' ?') || true
    if (( status == 124 )); then
        sra_problem="the SRA did not answer within $SRA_QUERY_SECONDS seconds"
    elif (( status != 0 )); then
        sra_problem="vdb-dump ended with exit code $status and this message: $message"
    elif (( ${#lines[@]} == 0 )); then
        sra_problem="vdb-dump printed no numbers, and this message: $message"
    elif (( ${#lines[@]} != 1 )) || [[ ! "${lines[0]}" =~ ^(0|[1-9][0-9]{0,14}),(0|[1-9][0-9]{0,14})$ ]]; then
        sra_problem="vdb-dump did not print one line with the two numbers. Its answer starts with: ${lines[0]:0:100}"
    elif (( BASH_REMATCH[1] == 0 || BASH_REMATCH[2] == 0 )); then
        sra_problem="the SRA reports ${BASH_REMATCH[1]} spots and ${BASH_REMATCH[2]} bases for this run"
    else
        sra_spots=${BASH_REMATCH[1]} sra_bases=${BASH_REMATCH[2]}
    fi
}

# Adds the space that one sample from the SRA needs to SRA_KB:
#   add_sra_sample <sample> <accession>
# The workflow unpacks the run into two FASTQ files, writes them once more with short read
# names, and compresses the second pair. Only then do the FASTQ files exist that the factor
# of seven below is made for, so the largest need of such a sample comes first. The
# unpacked files hold two bytes per base, the base and its quality, and four lines per read
# with two name lines. SRA_BYTES_PER_SPOT is the allowance for these lines of both reads
# of a spot: a measured run that kept its original read names had 294 bytes, and runs
# without them had 151. SRA_SPACE_FACTOR is the need as a multiple of the unpacked size.
# The two unpacked pairs together had 1.87 to 1.93 times that size in three small runs. The
# rest up to three is the margin for runs that were not measured.
# CLUSTER_SLURM_INSTRUCTIONS.md, section 9, gives the measurements.
SRA_BYTES_PER_SPOT=300
SRA_SPACE_FACTOR=3
SRA_KB=0 SRA_SAMPLES=0 SRA_LEFT_OUT=0
add_sra_sample() {
    local sample=$1 accession=$2 try unpacked_kb
    SRA_SAMPLES=$(( SRA_SAMPLES + 1 ))
    # Only a run accession may reach vdb-dump here and the commands of the download rule
    # later. Anything else in the sheet could act there as an option or as a command.
    [[ "$accession" =~ ^[SED]RR[0-9]{1,15}$ ]] || fail "$sample: the source sra_paired needs a run accession of the SRA in file_path_1: SRR, ERR or DRR, then digits. The sheet has '$accession'"
    if [[ "$SRA_SPACE_CHECK" == 0 ]]; then
        SRA_LEFT_OUT=$(( SRA_LEFT_OUT + 1 ))
        echo "WARNING: $sample: SRA_SPACE_CHECK=0, so the check of the free space leaves out the run $accession."
        return 0
    fi
    for (( try = 1; try <= SRA_QUERY_TRIES; try++ )); do
        sra_counts "$accession"
        if [[ -z "$sra_problem" ]]; then break; fi
        echo "$sample: attempt $try of $SRA_QUERY_TRIES to ask the SRA about the run $accession gave no usable answer: $sra_problem"
        if (( try < SRA_QUERY_TRIES )); then sleep 5; fi
    done
    [[ -z "$sra_problem" ]] || fail "$sample: cannot estimate the space for the run $accession, because $sra_problem. Check the accession, and that $(hostname) reaches the SRA, then submit the task again. To run the task without this estimate, set SRA_SPACE_CHECK=0"
    unpacked_kb=$(( (2 * sra_bases + SRA_BYTES_PER_SPOT * sra_spots) / 1024 ))
    SRA_KB=$(( SRA_KB + unpacked_kb * SRA_SPACE_FACTOR ))
    echo "$sample: the SRA reports $sra_spots spots and $sra_bases bases for the run $accession. Estimated from these numbers, not measured: unpacked FASTQ files of $(( unpacked_kb / 1024 )) MB, and $(( unpacked_kb * SRA_SPACE_FACTOR / 1024 )) MB of space for this sample."
}

# The sample sheet of this task: the lines of its samples, with every local path made
# absolute and, with DOWNLOAD=1, every link replaced by the downloaded file.
FASTQ_KB=0
c_source=$(column_of source_type)
c_path1=$(column_of file_path_1) c_path2=$(column_of file_path_2)
c_md5_1=$(column_of checksum_1) c_md5_2=$(column_of checksum_2)
echo "$header" > samples.csv
for row in "${rows[@]}"; do
    IFS=, read -r -a field <<<"$row"
    sample=${field[$c_name]}
    if [[ "${field[$c_source]:-}" == sra_paired ]]; then add_sra_sample "$sample" "${field[$c_path1]:-}"; fi
    downloaded=0
    for which in 1 2; do
        c_path=$c_path1 c_md5=$c_md5_1
        [[ "$which" == 2 ]] && { c_path=$c_path2 c_md5=$c_md5_2; }
        (( c_path >= 0 )) || continue
        path=${field[$c_path]:-}
        [[ -n "$path" ]] || continue
        if [[ "$DOWNLOAD" == 1 && "$path" =~ ^https?:// ]]; then
            md5=""; (( c_md5 >= 0 )) && md5=${field[$c_md5]:-}
            [[ "$md5" =~ ^[0-9a-f]{32}$ ]] || fail "$sample: the sheet has no md5 for $path. A download without an md5 cannot be checked"
            target=$JOBDIR/fastq/${sample}_${which}_$(basename "$path")
            waited=$SECONDS
            gate_acquire
            echo "fetch $sample: got $(basename "$GATE_MY_SLOT") of the download gate after $(( SECONDS - waited )) s"
            fetch_status=0
            fetch_file "$path" "$md5" "$target" || fetch_status=1
            gate_release
            if (( fetch_status != 0 )); then
                STATE=DOWNLOAD_FAILED
                fail "$sample: the download of $path failed"
            fi
            field[$c_path]=$target
            downloaded=1
        elif [[ "${field[$c_source]:-}" == local ]]; then
            [[ "$path" == /* ]] || path=$BASE/$path
            [[ -s "$path" ]] || fail "$sample: the FASTQ file $path does not exist or is empty"
            path=$(realpath "$path")
            field[$c_path]=$path
            bind_folders+=("$(dirname "$path")")
        fi
        [[ -f "${field[$c_path]}" ]] && FASTQ_KB=$(( FASTQ_KB + $(du -k "${field[$c_path]}" | cut -f1) ))
    done
    (( downloaded == 1 )) && field[$c_source]=local
    line=""
    for i in "${!columns[@]}"; do line+="${field[$i]:-},"; done
    echo "${line%,}" >> samples.csv
done

# The job folder holds the workflow's copy of the FASTQ files, the trimmed FASTQ files,
# three BAM files and the sort buffers. Seven times the FASTQ size plus a margin covered
# that in the runs this script comes from. A sample from the SRA has no FASTQ file yet. Its
# share is the estimate in SRA_KB.
NEED_KB=$(( FASTQ_KB * 7 + SRA_KB + 5 * 1024 * 1024 ))
avail_kb=$(df -Pk "$WORK_ROOT" | awk 'NR==2 {print $4}')
if (( SRA_SAMPLES == 0 )); then
    echo "fastq_gb=$(( FASTQ_KB / 1024 / 1024 )) needed_gb=$(( NEED_KB / 1024 / 1024 )) free_gb=$(( avail_kb / 1024 / 1024 ))"
    (( avail_kb > NEED_KB )) || fail "not enough free space in $WORK_ROOT on $(hostname)"
else
    # fastq_gb counts the files that exist. sra_estimate_gb is the estimate for the runs
    # that the workflow downloads, and needed_gb holds both.
    sra_estimate=$(( SRA_KB / 1024 / 1024 ))
    if (( SRA_LEFT_OUT > 0 )); then sra_estimate=not_checked; fi
    echo "fastq_gb=$(( FASTQ_KB / 1024 / 1024 )) sra_estimate_gb=$sra_estimate needed_gb=$(( NEED_KB / 1024 / 1024 )) free_gb=$(( avail_kb / 1024 / 1024 ))"
    (( avail_kb > NEED_KB )) || fail "not enough free space in $WORK_ROOT on $(hostname). The task needs about $(( NEED_KB / 1024 / 1024 )) GB. Of these, $(( SRA_KB / 1024 / 1024 )) GB are the estimate for its runs from the SRA"
fi

start_workflow results processing samples.csv --latency-wait 60
wait_for_workflow
(( workflow_exit == 0 )) || fail "the workflow ended with exit code $workflow_exit"

# Checks on the result folder before anything leaves the job folder.
OUT=$JOBDIR/results/$NAME
[[ -s "$OUT/copy_complete.txt" ]] || fail "the workflow ended without $OUT/copy_complete.txt"
tables=0
for counts in "$OUT/${NAME}"_counts_*_all.txt "$OUT/${NAME}"_counts_*_unique.txt; do
    [[ -s "$counts" ]] || fail "missing count table $counts"
    rows=$(grep -v '^#' "$counts" | tail -n +2 | wc -l)
    (( rows > 0 )) || fail "$counts has no feature rows"
    if [[ -n "$EXPECTED_FEATURES" ]]; then
        (( rows == EXPECTED_FEATURES )) || fail "$counts has $rows feature rows, expected $EXPECTED_FEATURES"
    fi
    tables=$(( tables + 1 ))
done
(( tables == 2 )) || fail "expected 2 count tables in $OUT, found $tables"
echo "count tables: $tables, feature rows: $rows"

# The workflow puts the annotation that it counted with into the root of its results. The
# tasks share one copy in RESULTS_DIR. When the copy there has other lines than the
# annotation of this task, this task keeps its own in its result folder. Comments may
# differ: gffread writes its command there.
for annotation in "$JOBDIR"/results/*.gtf; do
    [[ -f "$annotation" ]] || continue
    shared=$RESULTS_DIR/$(basename "$annotation")
    if [[ ! -e "$shared" ]]; then
        cp "$annotation" "$INCOMING.gtf"
        cmp -s "$annotation" "$INCOMING.gtf" || fail "the copy of $annotation in $RESULTS_DIR differs from the job folder"
        # -n: another task may have made the file just now.
        mv -n "$INCOMING.gtf" "$shared" || true
    fi
    if ! cmp -s <(grep -v '^#' "$annotation") <(grep -v '^#' "$shared"); then
        cp "$annotation" "$OUT/"
        echo "The annotation $shared differs from the one of this task. The one of this task is in the result folder."
    fi
done

# --status reads which task made the results.
echo "$RUN_ID" > "$OUT/slurm_job.txt"

# Publish under a temporary name first, so that RESULTS_DIR/<name> is always complete. The
# comparison reads every byte of both folders.
mkdir "$INCOMING"
cp -a "$OUT/." "$INCOMING/"
diff -rq "$OUT" "$INCOMING" || fail "the copy to $INCOMING differs from the job folder"
[[ ! -e "$RESULTS_DIR/$NAME" ]] || fail "$RESULTS_DIR/$NAME appeared while this task ran"
# -T: rename to exactly this name. It fails when another task made the folder just now,
# where a plain mv would move the result into that folder.
mv -T "$INCOMING" "$RESULTS_DIR/$NAME" || fail "$RESULTS_DIR/$NAME appeared while this task ran"
STATE=COMPLETED
echo "published $RESULTS_DIR/$NAME"
