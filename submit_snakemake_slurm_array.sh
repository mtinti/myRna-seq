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
# when it is complete. A task whose result folder exists ends at once, so a whole array
# can be submitted again without harm.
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
# system. A task needs about seven times the size of its compressed FASTQ files.
WORK_ROOT=${WORK_ROOT:-${TMPDIR:-/tmp}}
# The configuration file. The script overrides the paths, the sample selection and the
# thread counts, and takes every other setting from this file.
CONFIGFILE=${CONFIGFILE:-config.yaml}
# The sample sheet with every sample of the array.
SAMPLES_CSV=${SAMPLES_CSV:-samples.csv}
# Reference FASTA (name ending in .fa) and annotation (GTF or GFF). When a bowtie2 index
# with the same prefix lies next to the FASTA, the task uses it. Otherwise the workflow
# builds the index in every task.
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
    # that Slurm reports for the task in the given arrays. A later array replaces an
    # earlier one, so list the job ids in the order of submission.
    shift
    (( $# >= 1 )) || fail "give the job id of every array that was submitted for this sheet"
    records=$(sacct -j "$(IFS=,; echo "$*")" -P -n --format=JobID,State,Elapsed,MaxRSS)
    printf 'task\tname\tstate\tjob\telapsed\tmax_rss\n'
    while IFS=$'\t' read -r task name _samples; do
        line=$(awk -F'|' -v task="$task" '
            { split($1, id, "."); n = split(id[1], part, "_") }
            n == 2 && part[2] == task && id[2] == "" { job = id[1]; split($2, word, " "); state = word[1]; elapsed = $3; rss = "" }
            n == 2 && part[2] == task && id[2] == "batch" { rss = $4 }
            # Tasks that still wait share one line, for example 123_[4,6-9%2].
            n == 2 && part[2] ~ /^\[/ {
                spec = part[2]; gsub(/[][]/, "", spec); sub(/%.*/, "", spec)
                pieces = split(spec, piece, ",")
                for (k = 1; k <= pieces; k++) {
                    step = 1
                    if (split(piece[k], with_step, ":") == 2) { step = with_step[2]; piece[k] = with_step[1] }
                    ends = split(piece[k], range, "-")
                    if (ends == 1) range[2] = range[1]
                    if (task + 0 >= range[1] + 0 && task + 0 <= range[2] + 0 && (task - range[1]) % step == 0) {
                        job = part[1] "_" task; state = "PENDING"; elapsed = ""; rss = ""
                    }
                }
            }
            END { if (job != "") printf "%s\t%s\t%s\t%s", state, job, elapsed, rss }' <<<"$records")
        if [[ -s "$RESULTS_DIR/$name/copy_complete.txt" ]]; then
            state=completed
        elif [[ -z "$line" ]]; then
            state="waiting or not submitted"
        else
            case "${line%%$'\t'*}" in
                RUNNING|COMPLETING) state=running ;;
                PENDING|REQUEUED) state=waiting ;;
                # A node can see a folder that another node made some seconds late.
                COMPLETED) state="ended, result folder not seen" ;;
                *) state="failed: ${line%%$'\t'*}" ;;
            esac
        fi
        printf '%s\t%s\t%s\t%s\n' "$task" "$name" "$state" "$(cut -f2- <<<"${line:-$'\t\t\t'}")"
    done < <(task_table)
    exit 0
fi

[[ -n "${SLURM_ARRAY_TASK_ID:-}" && -n "${SLURM_JOB_ID:-}" ]] || fail "submit this script with sbatch --array, or call it with --tasks or --status"

IFS=$'\t' read -r _task NAME MEMBERS < <(task_table | awk -F'\t' -v task="$SLURM_ARRAY_TASK_ID" '$1 == task') || true
[[ -n "${NAME:-}" ]] || fail "the sample sheet has no task $SLURM_ARRAY_TASK_ID: it has $(task_table | wc -l) tasks"
[[ "$NAME" =~ ^[A-Za-z0-9._-]+$ ]] || fail "the name '$NAME' has characters other than letters, digits, dot, underscore and minus"

echo "task=$SLURM_ARRAY_TASK_ID name=$NAME samples=$MEMBERS job=$SLURM_JOB_ID array=${SLURM_ARRAY_JOB_ID:-none}_${SLURM_ARRAY_TASK_ID}"
echo "node=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} threads=$THREADS mem_mb=${SLURM_MEM_PER_NODE:-?} start=$(date -Is)"

if [[ -s "$RESULTS_DIR/$NAME/copy_complete.txt" ]]; then
    echo "The result folder $RESULTS_DIR/$NAME exists already. Nothing to do."
    exit 0
fi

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
# Copies the logs that Snakemake and its rules wrote into the job folder.
save_step_logs() {
    local target=$STEP_LOG_DIR/${NAME}_${RUN_ID} folder
    for folder in "$JOBDIR"/processing/*/logs "$JOBDIR"/processing/merged/*/logs "$JOBDIR"/.snakemake/log; do
        [[ -d "$folder" ]] || continue
        mkdir -p "$target/${folder#"$JOBDIR"/}"
        cp -r "$folder/." "$target/${folder#"$JOBDIR"/}/"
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

# The workflow copies FASTA and annotation into processing/reference when they are not
# there, and builds the bowtie2 index when it is missing. An index that lies next to the
# FASTA is copied here after the FASTA, so that it is newer and Snakemake keeps it.
INDEX_PREFIX=${REFERENCE_FASTA%.fa}
if compgen -G "$INDEX_PREFIX.*.bt2" >/dev/null; then
    cp -p "$REFERENCE_FASTA" "$GTF_FILE" processing/reference/
    cp "$INDEX_PREFIX".*.bt2 processing/reference/
    echo "bowtie2 index: copied from $(dirname "$REFERENCE_FASTA")"
else
    echo "bowtie2 index: none next to the FASTA, the workflow builds it in this task"
fi

# The sample sheet of this task: the lines of its samples, with every local path made
# absolute and, with DOWNLOAD=1, every link replaced by the downloaded file.
bind_folders=("$(dirname "$REFERENCE_FASTA")" "$(dirname "$GTF_FILE")")
FASTQ_KB=0
c_name=$(column_of sample_name) c_source=$(column_of source_type)
c_path1=$(column_of file_path_1) c_path2=$(column_of file_path_2)
c_md5_1=$(column_of checksum_1) c_md5_2=$(column_of checksum_2)
echo "$header" > samples.csv
while IFS= read -r row; do
    row=${row%$'\r'}
    IFS=, read -r -a field <<<"$row"
    [[ ",$MEMBERS," == *",${field[$c_name]:-},"* && -n "${field[$c_name]:-}" ]] || continue
    sample=${field[$c_name]}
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
done < <(tail -n +2 "$SAMPLES_CSV")
(( $(wc -l < samples.csv) > 1 )) || fail "no line of $SAMPLES_CSV belongs to $NAME"

# The job folder holds the workflow's copy of the FASTQ files, the trimmed FASTQ files,
# three BAM files and the sort buffers. Seven times the FASTQ size plus a margin covered
# that in the runs this script comes from.
NEED_KB=$(( FASTQ_KB * 7 + 5 * 1024 * 1024 ))
avail_kb=$(df -Pk "$WORK_ROOT" | awk 'NR==2 {print $4}')
echo "fastq_gb=$(( FASTQ_KB / 1024 / 1024 )) needed_gb=$(( NEED_KB / 1024 / 1024 )) free_gb=$(( avail_kb / 1024 / 1024 ))"
(( avail_kb > NEED_KB )) || fail "not enough free space in $WORK_ROOT on $(hostname)"

# The container sees the job folder, and the folders of the reference and of the local
# FASTQ files read-only. A folder is bound after the folders that contain it.
bind_options=()
while IFS= read -r folder; do
    if [[ "$folder" == "$JOBDIR" ]]; then
        bind_options+=(--bind "$folder")
    else
        bind_options+=(--bind "$folder:$folder:ro")
    fi
done < <(printf '%s\n' "$JOBDIR" "${bind_folders[@]}" | LC_ALL=C sort -u)

# Snakemake runs inside the image without --use-conda, so every rule uses the tools of the
# image. The task has one sample, so every step may use all threads of the task.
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
    snakemake \
    --cores "$THREADS" \
    --configfile config.yaml \
    --config "samples_csv=samples.csv" "selected_samples=$MEMBERS" \
        "processing_dir=processing" "results_dir=results" "benchmark_dir=benchmarks" \
        "reference_fasta=$REFERENCE_FASTA" "gtf_file=$GTF_FILE" \
        "cores_align=$THREADS" "cores_nanopore_align=$THREADS" "cores_index=$THREADS" \
        "cores_fastp=$THREADS" "cores_coverage=$THREADS" "cores_flagstat=$THREADS" \
        "cores_featurecounts=$THREADS" "cleanup_processing=False" \
    --latency-wait 60 &
WORKFLOW_PID=$!
# The workflow runs in the background and the script waits for it. A shell handles a
# signal only between two commands, and "wait" ends as soon as a signal arrives.
workflow_exit=0
wait "$WORKFLOW_PID" || workflow_exit=$?
WORKFLOW_PID=""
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

# Publish under a temporary name first, so that RESULTS_DIR/<name> is always complete.
mkdir "$INCOMING"
cp -a "$OUT/." "$INCOMING/"
listing() { (cd "$1" && find . -type f -printf '%P\t%s\n' | LC_ALL=C sort); }
if ! diff <(listing "$OUT") <(listing "$INCOMING") >/dev/null; then
    fail "the copy to $INCOMING differs from the job folder"
fi
[[ ! -e "$RESULTS_DIR/$NAME" ]] || fail "$RESULTS_DIR/$NAME appeared while this task ran"
# -T: rename to exactly this name. It fails when another task made the folder just now,
# where a plain mv would move the result into that folder.
mv -T "$INCOMING" "$RESULTS_DIR/$NAME" || fail "$RESULTS_DIR/$NAME appeared while this task ran"
STATE=COMPLETED
echo "published $RESULTS_DIR/$NAME"
