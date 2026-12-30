# Running myRna-seq on a Slurm cluster

These instructions run **myRna-seq** on a cluster that uses the Slurm scheduler (`sbatch`).
Snakemake runs inside the container image, so the cluster needs Apptainer or Singularity and
no conda. There are two job scripts:

- `submit_snakemake_slurm.sh` runs one Snakemake job for every sample of a sample sheet.
- `submit_snakemake_slurm_array.sh` runs a job array with one sample per task. It can
  download the FASTQ files before the workflow starts (`slurm_download_lib.sh`).

The instructions do not cover the Slurm executor of Snakemake (`--executor slurm`). It was
not tried with this workflow. For a cluster with `qsub`, see
`CLUSTER_SUBMISSION_INSTRUCTIONS.md`.

Text in angle brackets, such as `<account>`, and paths that start with `/path/to/` stand for
your own values. Section 12 says which commands of this file were run in a test and which
were not.

## 1) Words used here

| Word | Meaning |
|---|---|
| login node | The machine you reach with `ssh`. You submit jobs there. |
| compute node | A machine that runs jobs. |
| shared file system | Storage that every node sees, for example your home or project folder. |
| node-local scratch | A disk of one compute node, often `/tmp` or `$TMPDIR`. Other nodes do not see it. |
| image | The container file `rna_seq.sif` with Snakemake and every tool of the workflow. |
| sample | One line of the sample sheet. |
| job array | Many copies of one job script, submitted with one `sbatch --array` command. |
| task | One copy of the script in a job array. A task processes one sample, or all samples that share a `run_tag`. |
| job folder | The folder that one job or task works in. The script makes it and removes it. |
| work root | The folder in which a task makes its job folder: node-local scratch or a folder on the shared file system. |
| result folder | `<results>/<name>`: the results of one sample or of one `run_tag`. |
| download gate | A limit on the number of tasks that download at the same time. |

## 2) One job or a job array

| | One job (`submit_snakemake_slurm.sh`) | Job array (`submit_snakemake_slurm_array.sh`) |
|---|---|---|
| Good for | A few samples with FASTQ files on the cluster | Many samples, large samples, samples to download |
| Cores | One node. Snakemake shares the cores of the job between the samples | Each task has its own cores, on any free node |
| Resources | One request for the whole run | A request per task, so large samples can get more |
| Index | Built once in the job | Built once before the array and listed in `REFERENCE.md5`, or built in every task |
| A sample fails | The other samples finish. The job ends as failed | Only that task fails |
| Time limit or cancel | Finished samples are kept. Unfinished samples start again from their FASTQ files | Only the tasks that were running are lost |
| Run it again | Submit the same command. The workflow skips finished samples | Submit the failed task numbers, or the whole array. A finished task ends after a short check |
| Downloads | By the workflow rules, which need FTP access on the compute node | Over HTTPS before the workflow, with md5 check, retries and the download gate |

Both scripts keep the intermediate files (FASTQ copies, BAM files) in the job folder and
remove it at the end. Only the result folders stay.

## 3) Set up once

### a) Get the workflow

```bash
# On the login node, in a folder on the shared file system
git clone https://github.com/mtinti/myRna-seq.git
cd myRna-seq
mkdir -p logs/slurm
```

`git clone` was not run in the test. The test copied the folder to the cluster with `rsync`.
A copy without `.git` should hold a file `COMMIT.txt` with the commit, written before the
copy with `git rev-parse HEAD > COMMIT.txt`. Both job scripts print the commit into the
log of the job.

The job scripts write their logs to `logs/slurm`. Make the folder before the first job. The
test cluster created a missing log folder by itself, and the `sbatch` manual does not
promise that. Where Slurm does not create it, a job is said to fail at once and to leave no
log. That case was not seen in the test.

### b) Get the image

```bash
apptainer pull /path/to/rna_seq.sif docker://mtinti/rna_seq:2026-12-27
```

Not run in the test. The test used two images that were pulled earlier with the tag `latest`.
Use `singularity` in place of `apptainer` where the cluster has that name.

The tag `2026-12-27` names one image, with samtools 1.25 and Snakemake 9.27.2. The tag `latest`
gives the tool versions of the day of the pull. Two images pulled with it seven
months apart held different versions of fastp, samtools and Snakemake, and only the later one
held `gffread`, which the workflow needs for a GFF annotation. So keep one image file for a
project, and record what it holds:

```bash
md5sum /path/to/rna_seq.sif > image_record.txt
apptainer exec --cleanenv /path/to/rna_seq.sif bash -c '
    echo "snakemake $(snakemake --version)"
    bowtie2 --version | sed -n 1p
    samtools --version | sed -n 1p
    fastp --version 2>&1 | sed -n 1p
    featureCounts -v 2>&1 | sed -n 2p
    echo "picard $(picard MarkDuplicates --version 2>&1 | tail -n 1)"
    deeptools --version
    echo "minimap2 $(minimap2 --version)"
    echo "gffread $(gffread --version 2>&1)"
' >> image_record.txt
cat image_record.txt
```

The scripts start Snakemake inside the image with `apptainer exec`. They do not use
`--use-conda` or `--use-singularity`: every rule finds its tools on the PATH of the image.

### c) Tell Slurm and the scripts about your cluster

Find your account, partitions and QoS (quality of service):

```bash
sacctmgr show association where user=$USER format=Account,Partition,QOS%60
sinfo -s
```

There are two ways to give these values. Use one of them.

1. Edit the `#SBATCH` lines and the settings at the top of your copy of the two scripts.
2. Leave the scripts as they are and put the values in a file outside the workflow folder,
   for example `~/myrnaseq_site.env`:

   ```bash
   export SBATCH_ACCOUNT=<account>
   export SBATCH_PARTITION=<partition>
   export SBATCH_QOS=<qos>
   export IMAGE=/path/to/rna_seq.sif
   ```

   Read it in every new login shell before you submit: `source ~/myrnaseq_site.env`.

`sbatch` reads `SBATCH_ACCOUNT`, `SBATCH_PARTITION` and `SBATCH_QOS`. They replace the
`#SBATCH` lines of a script, and an option on the `sbatch` command line replaces both. An
option without such a variable, for example `--exclude=<nodes>`, goes on the command line.
If your cluster has one QoS only, delete the `--qos` line of the scripts and leave
`SBATCH_QOS` out.

`sbatch` passes the variables of your shell to the job, unless your site changed the default
of `--export`. That is how `IMAGE` and the other settings of the scripts reach it. A setting
must be exported, or stand on the same line before `sbatch`.

Now look at a compute node:

```bash
sbatch --job-name=probe --time=00:02:00 --output=logs/slurm/%x_%j.out --wrap 'hostname
echo "TMPDIR=${TMPDIR:-not set}"
df -h "${TMPDIR:-/tmp}"
command -v apptainer singularity
scontrol show node "$(hostname -s)" | grep -o "ThreadsPerCore=[0-9]*"
echo "proxy variables: $(env | grep -i -c "_proxy=")"'
cat logs/slurm/probe_<job id>.out
```

- The `df` line shows the size of node-local scratch. The scripts use `$TMPDIR`, or `/tmp`
  when it is not set. Set `SCRATCH` (one job) or `WORK_ROOT` (array) to use another folder.
- `ThreadsPerCore=2` means that Slurm counts two CPUs per core. Section 8 says what follows.
- A count of proxy variables above 0 means that the compute nodes reach the internet through
  a proxy. Plan to download with `DOWNLOAD=1` (section 6c).

### d) Reference and index

Put the FASTA (name ending in `.fa`) and the annotation (GTF or GFF) in a folder on the
shared file system. The one job script needs nothing more: the workflow builds the bowtie2
index in the job.

In an array every task would build the index again. For a genome of a few megabases that
takes seconds. For a larger genome, build it once next to the FASTA, with the FASTA name
without `.fa` as the prefix. The same job writes the index of samtools and the list
`REFERENCE.md5`:

```bash
REF=/path/to/reference
sbatch --job-name=myrnaseq_index --cpus-per-task=8 --mem=16G --time=04:00:00 \
  --output=logs/slurm/%x_%j.out \
  --wrap "cd $REF && rm -f REFERENCE.md5 genome.fa.fai && \
    apptainer exec --cleanenv --bind $REF --pwd $REF $IMAGE bowtie2-build --threads 8 genome.fa genome && \
    apptainer exec --cleanenv --bind $REF --pwd $REF $IMAGE samtools faidx genome.fa && \
    md5sum genome.fa annotation.gtf genome.*.bt2 > REFERENCE.md5"
```

- A task of the array uses the index next to the FASTA only when `REFERENCE.md5` lists the
  FASTA and the six index files, and the md5 of each file is the one in the list. Otherwise
  the workflow builds the index in the task. The line of the task log that starts with
  `bowtie2 index:` says which case holds, and why.
- **After you replace the FASTA, run this job again.** Do not write a new `REFERENCE.md5`
  without a new index: the list would then say that the old index belongs to the new FASTA.
- With `write_cram: True` samtools needs the file `genome.fa.fai` next to the FASTA. A task of
  the array sees the reference folder read-only and cannot write it, so make it before the
  array, with the job above. Without the file every task stops at its start and names the
  command.

## 4) Test the installation

The repository ships test reads for three samples (paired, single and nanopore). This job
runs them and needs about one minute:

```bash
cd /path/to/myRna-seq
cp test_config.yaml config_slurm_test.yaml
sed -i 's/^samples_csv:.*/samples_csv: "test_samples_local.csv"/' config_slurm_test.yaml
CONFIGFILE=config_slurm_test.yaml sbatch --cpus-per-task=4 --mem=12G --time=00:20:00 submit_snakemake_slurm.sh
```

`sbatch` prints the job id. Watch the job and read its log:

```bash
squeue -u $USER
tail -n 5 logs/slurm/myrnaseq_<job id>.out
```

The log of a good run ends with these two lines:

```
result folders: 3 of 3 are complete in /path/to/myRna-seq/tests/test_counts/test_out/results
state=COMPLETED exit=0 seconds=21 end=...
```

Check the counts. Each of the three tables must give 10, 8 and 2:

```bash
for table in tests/test_counts/test_out/results/SAMPLE_0*/SAMPLE_0*_counts_*_all.txt; do
    echo "$table"; grep -v '^#' "$table" | cut -f1,7
done
```

```
Geneid  /tmp/myrnaseq_<job id>/processing/SAMPLE_01/SAMPLE_01.picard.bam
gene1   10
gene2   8
gene3   2
```

## 5) Run your samples as one job

1. Write the sample sheet and the configuration file as the README describes, for example
   `samples_myrun.csv` and `config_myrun.yaml` (a copy of `config.yaml`). Set `samples_csv`,
   `reference_fasta`, `gtf_file` and `results_dir`. You need not set `processing_dir`: the
   script puts it on scratch.
2. Paths inside the workflow folder may be relative. Write every other path (FASTQ files,
   reference, results) as an absolute path, and name its folder in `BIND`. The container sees
   only the workflow folder, the scratch folder and the folders of `BIND`. Use in `BIND` the
   spelling of the sheet and of the configuration file: on some clusters one folder has two
   names, and the container knows only the name it was given.
3. Set `--cpus-per-task`, `--mem` and `--time` for the whole run (section 8), in the script or
   on the command line.
4. Process one sample first. Name all samples of a group together when they share a `run_tag`,
   separated by commas. The workflow merges them, and it refuses a part of a group:

   ```bash
   CONFIGFILE=config_myrun.yaml SELECTED_SAMPLES=<sample name> BIND=/path/to/fastq,/path/to/reference \
     sbatch submit_snakemake_slurm.sh
   ```

5. Then all samples, with the same configuration file. The workflow skips the sample that is
   finished. When you change `bowtie2_options` or `min_mapping_quality` after the first
   sample, the workflow stops. Set a new `results_dir` then:

   ```bash
   CONFIGFILE=config_myrun.yaml BIND=/path/to/fastq,/path/to/reference sbatch submit_snakemake_slurm.sh
   ```

What the script does:

- It checks inside the container that the sample sheet, the reference and every local FASTQ
  file can be read. It stops with a list of what is missing.
- It starts Snakemake with all cores of the job. `cores_align` and the other `cores_` keys of
  the configuration file stay the cores of one step. With 32 cores and `cores_align: 8`,
  Snakemake can run four alignments at the same time.
- It sets `cleanup_processing=True`, so the workflow removes the intermediate files of a
  sample when its results are copied.
- It runs Snakemake with `--keep-going`, so the other samples finish when one sample fails.
- At the end it lists the samples without a complete result folder.

## 6) Run your samples as a job array

### a) Settings and task list

```bash
cd /path/to/myRna-seq
export CONFIGFILE=config_myrun.yaml
export SAMPLES_CSV=samples_myrun.csv
export REFERENCE_FASTA=/path/to/reference/genome.fa
export GTF_FILE=/path/to/reference/annotation.gtf
export RESULTS_DIR=results_myrun
bash submit_snakemake_slurm_array.sh --tasks
```

The last command prints the tasks, for example for `test_samples_long.csv` of the repository:

```
task    name        samples
1       SAMPLE_01   SAMPLE_01
2       merged_1    SAMPLE_01a,SAMPLE_01b
3       SAMPLE_02   SAMPLE_02
```

Task `i` is the i-th name in the order of the sheet. Samples that share a `run_tag` are one
task, because the workflow merges them. Keep the sheet unchanged while tasks wait or run: a
task reads its line when it starts, not when you submit.

The script takes one sample sheet for all tasks. Each task writes a sheet of its own with
the lines of its samples. It takes these settings from the variables and not from the
configuration file: `samples_csv`, `selected_samples`, `processing_dir`, `results_dir`,
`benchmark_dir`, `reference_fasta`, `gtf_file`, `cleanup_processing` and the `cores_` keys of
section 8. Every other setting comes from the configuration file. A local FASTQ path may be
relative to the folder you submit from. The script binds the folders of the FASTQ files and
of the reference into the container, so the array needs no `BIND`.

**Another setting for finished samples.** When you turn on `write_cram` or `strand_check`, or
change `bowtie2_options`, `min_mapping_quality` or the annotation, a task whose result folder exists stops
and says what does not fit. The array never adds to a result folder and never replaces one.
Set a new `RESULTS_DIR`, or move the old result folders aside, and submit again. Each sample
then starts from its FASTQ files.

**The annotation.** The tasks put the annotation that they counted with into `RESULTS_DIR`. For
a GFF file that is the GTF file that the workflow made from it. When `RESULTS_DIR` already
holds an annotation of the same name with other lines, the task puts its own into its result
folder and says so in its log.

Optional settings, among others: `WORK_ROOT` (section 9), `THREADS` (section 8),
`EXPECTED_FEATURES` (the number of rows that each count table must have), `KEEP_FAILED=1`
(keep the job folder of a failed task), `SRA_SPACE_CHECK=0` (start a task without the
estimate of the space for its runs from the Sequence Read Archive, section 9). The top of
the script lists all of them.

### b) Submit

Run one task first. Give it the resources of its size (section 8):

```bash
sbatch --array=1 submit_snakemake_slurm_array.sh
```

Then the others, here 49 more, at most 10 at the same time:

```bash
sbatch --array=2-50%10 submit_snakemake_slurm_array.sh
```

Note the job id that `sbatch` prints for each array. Section 7 needs it.

What limits the number of tasks at the same time:

- the space in the work root, about seven times the FASTQ size of every running task. A
  sample that the workflow downloads from the Sequence Read Archive needs more (section 9);
- the limits of your QoS on running jobs and CPUs;
- the other users. Tasks that ask for fewer CPUs fit into free cores more often.

To change the limit of an array that is already submitted:

```bash
scontrol update JobId=<array job id> ArrayTaskThrottle=<number>
```

The largest task number that a cluster accepts is `MaxArraySize` minus 1
(`scontrol show config | grep MaxArraySize`).

Samples of very different size need different resources. Sort the sheet by FASTQ size,
largest first, before the first submission. Each size class is then one range of tasks, and
each range is one `sbatch` command with its own `--cpus-per-task`, `--mem` and `--time`.

### c) Download before the workflow

With `DOWNLOAD=1` a task downloads every FASTQ file whose path in the sheet starts with
`https://` or `http://`, before the workflow starts. The sheet must give the md5 of each
such file in `checksum_1` and `checksum_2`. The task gives the files to the workflow as
local files, and the workflow checks the md5 once more.

```bash
export DOWNLOAD=1
export GATE_SLOTS=8
sbatch --array=1-50%10 submit_snakemake_slurm_array.sh
```

- `GATE_SLOTS` is the number of tasks that download at the same time, over all nodes and
  over all arrays that use the same `GATE_DIR` (default `download_slots` in the folder you
  submit from). A task that finds no free slot waits.
- A transfer that breaks is resumed. A stalled transfer is cut and resumed. A file with a
  wrong md5 is deleted and fetched again. After a round of 8 failed attempts the task waits
  1, 2, 4, 8, 15 and 30 minutes. Then it ends with `state=DOWNLOAD_FAILED`. A link that the
  server does not know (HTTP 404) ends the task at once.
- The European Nucleotide Archive serves a FASTQ file over HTTPS under the path of its FTP
  link: replace `ftp://` by `https://`.
- A line with an `ftp://` link or with the source `sra_paired` is left to the download
  rules of the workflow. An `ftp://` link needs FTP access from the compute node. These
  rules were not run on a cluster in the test of these instructions.
- A line with the source `sra_paired` names a run of the Sequence Read Archive (SRA) in
  `file_path_1`: `SRR`, `ERR` or `DRR`, then digits. The task has no FASTQ file to measure
  for it. So it asks the SRA for the size of the run before the workflow starts, and its
  check of the free space counts an estimate (section 9). The compute node must reach the
  SRA for this question, as for the download itself.

## 7) Watch, find failures, run again

### a) Watch

```bash
squeue -u $USER -o "%.14i %.20j %.2t %.10M %.5C %R"
bash submit_snakemake_slurm_array.sh --status <array job id> [<array job id> ...]
```

`--status` needs the same `SAMPLES_CSV` and `RESULTS_DIR` as the array. It prints one line
per task:

```
task    name        state            job        elapsed     max_rss
1       SAMPLE_01   completed        2001_1     00:00:11    1320148K
2       SAMPLE_02   running          2001_2     00:00:05
3       SAMPLE_03   failed: FAILED   2001_3     00:00:07    305912K
4       SAMPLE_04   waiting          2001_4
```

- `completed` means that `RESULTS_DIR/<name>/copy_complete.txt` exists. The workflow writes
  this file when it has copied the results of a sample. The array script then checks that
  both count tables exist and have feature rows, copies the folder to `RESULTS_DIR` under a
  temporary name, compares the content of every file, and renames it. So a result folder in
  `RESULTS_DIR` is complete for the settings that it was made with. The columns `job`,
  `elapsed` and `max_rss` belong to the task that made the results, when you give the id of
  its array.
- `failed: <word>, older results exist` means that a result folder exists and that the newest
  task for it failed. Most often the results do not fit the sheet or the configuration file.
  The log of the task says why.
- `failed: <word>` gives the state that Slurm reports: `FAILED`, `TIMEOUT`, `CANCELLED`,
  `OUT_OF_MEMORY`, `NODE_FAIL`.
- `ended, result folder not seen` means that Slurm reports the task as completed and the
  login node does not see its result folder. A node can see a folder that another node made
  some seconds late: in the test up to 15 seconds. Run the command again.
- `max_rss` is the memory that Slurm measured. Use it to choose `--mem` (section 8).

For one job, the last lines of its log name the samples without a complete result folder.
A sample is finished when `<results_dir>/<name>/copy_complete.txt` exists. Here too the
login node can see a new result folder some seconds late.

### b) Why a task failed

```bash
tail -n 3 logs/slurm/myrnaseq_<array job id>_<task>.out
grep -n "Error in rule\|^ERROR" logs/slurm/myrnaseq_<array job id>_<task>.out
```

The last lines give the state and the place of the step logs:

```
ERROR: the workflow ended with exit code 1
state=FAILED exit=1 seconds=4 end=...
The logs of the workflow steps are in /path/to/myRna-seq/logs/steps/SAMPLE_03_2001_3
```

`Error in rule <rule>` names the step. Its own log is in
`logs/steps/<name>_<array job id>_<task>/processing/<sample>/logs/`, and for one job in
`logs/steps/<job id>/processing/<sample>/logs/`. The scripts copy these logs there for a
failed run, because the job folder is removed.

| In the log | Meaning | What to do |
|---|---|---|
| `state=FAILED exit=1` after `Error in rule` | A step of the workflow failed | Read the log of the step, correct the cause, run the task again |
| `state=DOWNLOAD_FAILED` | No file with the md5 of the sheet after all attempts | Check link and md5, run the task again |
| `The job received a signal, <n> s before its time limit.` with `n` between 120 and 180 | The task reached its time limit. The script asks Slurm for the signal 120 seconds before the limit, and Slurm may send it up to 60 seconds earlier. Slurm shows the task as `FAILED` with exit code `143:0`, not as `TIMEOUT` | Run it again with a longer `--time`, or with more threads |
| The same line with a larger `n` | Someone cancelled the task | Run it again |
| `not enough free space in <folder>` | The work root has less free space than the task asks for: seven times the FASTQ size, the estimate for its runs from the SRA, and 5 GB. The line with `needed_gb` above the message gives the numbers | Set `WORK_ROOT` to a folder on the shared file system |
| `cannot estimate the space for the run <accession>` | The SRA gave no usable answer about the size of the run. The message gives the reason: no answer in time, an accession that the SRA does not know, or an answer that the script cannot read | Check the accession, and that the node reaches the SRA, then run the task again. `SRA_SPACE_CHECK=0` starts the task without the estimate (section 9) |
| `needs a run accession of the SRA in file_path_1` | The line has the source `sra_paired`, and `file_path_1` holds something else than `SRR`, `ERR` or `DRR` with digits | Correct the line of the sheet |
| `not found inside the container` (one job) | The container does not see an input | Add the folder to `BIND`, spelled as in the sheet |
| `LockException` (one job) | An earlier job was killed and left its lock in the workflow folder | Check that no other job runs in this folder, then submit once with `UNLOCK=1` |
| No log at all (not seen in the test) | The folder of `--output` does not exist, and your Slurm does not create it | `mkdir -p logs/slurm` |
| `the results in <folder> are not finished for these settings`, or another message about existing results | The result folder does not fit the sample sheet or the configuration file | Move the folder aside or set a new `RESULTS_DIR`, then run the task again |
| `did not pass its checks` (CRAM file) | The CRAM file does not hold what the BAM file holds | See below |
| `oom_kill event` in the last line, state `OUT_OF_MEMORY` | The task used more than `--mem` | Run it again with more memory |

**A failed CRAM check.** The message of the workflow asks you to remove the folder
`processing/<name>/cram` and to start again. That does not apply here, because the job
folder is removed. Submit the task or the job again: it starts from the FASTQ files. The
details of the failed check are in the step logs, in
`processing/<name>/cram/cram_check.failed.tsv`. When the same check fails again, a third try
does not help. The section "CRAM Files" of the README explains each check.

After `scancel` a job has only a short time to clean up: `KillWait` of the cluster, 10
seconds on the test cluster (`scontrol show config | grep KillWait`). When that is too
short, a job folder named `myrnaseq_...` stays in the work root. Remove it by hand when the
work root is on the shared file system.

### c) Run a task again

Correct the cause, then submit the failed task numbers with the same settings:

```bash
sbatch --array=3,17 submit_snakemake_slurm_array.sh
bash submit_snakemake_slurm_array.sh --status <first array job id> <new array job id>
```

Give `--status` the ids of all arrays, in any order. It shows the newest job of a task. You may
also submit the whole array again. A task whose result folder exists asks the workflow, with
a dry run, whether the results are finished for the sheet and the configuration file. That
needs the image, the configuration file, the reference and the work root, but no FASTQ files.
When nothing is missing, the task ends with `Nothing to do`. Otherwise it fails and says why.
In both cases it leaves the result folder as it is. Do not submit a task that still waits or runs. The
second copy does the same work and then fails with `appeared while this task ran`.

For one job, submit the same command again. The workflow skips the finished samples. After
a job that was cancelled or reached its time limit, add `UNLOCK=1`.

To pause and resume waiting tasks, or to drop them:

```bash
scontrol hold <array job id>
scontrol release <array job id>
scancel <array job id>_<task>
```

## 8) Cores, memory and time

**CPUs and threads.** The array script gives the number of threads (`THREADS`, default
`--cpus-per-task`) to every step of the workflow that uses several: `cores_align` (bowtie2),
`cores_nanopore_align` (minimap2), `cores_index`, `cores_fastp`, `cores_coverage`,
`cores_flagstat` and `cores_featurecounts`. Merging, duplicate marking and Qualimap RNA-seq
take `cores_default` from the configuration file, which is 1 in `config.yaml`. The script
leaves it as it is.

On the cluster of the runs below (`ThreadsPerCore=2`), `--cpus-per-task=8` gave 4 cores
with two hardware threads each. For one small sample, bowtie2 with 8 threads was about 1.6
times faster on 16 CPUs than on 8 CPUs. So on such a cluster ask for twice as many CPUs as
threads when time matters:

```bash
THREADS=8 sbatch --array=1-50%10 --cpus-per-task=16 submit_snakemake_slurm_array.sh
```

**What was used.** These values come from two runs of several hundred short-read samples
(Illumina and BGI, single and paired, 0.1 to 30 GB of compressed FASTQ per sample) on a genome
of tens of megabases, on nodes with `ThreadsPerCore=2`. Take them as a start for your data,
not as a rule.

| Compressed FASTQ of the sample | Threads | `--cpus-per-task` | `--mem` | `--time` |
|---|---|---|---|---|
| below 2 GB | 8 | 16 | 32G | 1-00:00:00 |
| 2 to 10 GB | 16 | 32 | 64G | 2-00:00:00 |
| 10 GB and more | 24 | 48 | 96G | 3-00:00:00 |

- One of the two runs gave every sample 8 threads on 8 CPUs and 24 GB, and 16 CPUs to the
  samples above 20 GB. That worked too.
- **Time.** With 8 threads on 16 CPUs the workflow took 5 to 40 minutes for samples of 0.4
  to 2 GB, 4 to 5 hours for samples of 6 GB with reads of 150 bases, and 8 to 14 hours for
  samples of about 30 GB. A download adds to that. The time limits of the table are wide on
  purpose: a task that reaches its limit loses its work.
- **File size is a poor measure of the work.** One GB of compressed FASTQ held 1.0 to 3.2
  thousand million bases, depending on how well the quality values compress. Per base, reads
  of 150 bases took two to three times longer to align than reads of 75 bases.
- **More threads.** bowtie2 on 3 million read pairs of 100 bases was 1.78 times faster with
  16 threads than with 8, and 2.48 times faster with 24. This is one sample on one node. The
  alignment was 21 to 50 % of the workflow time for reads up to 75 bases and 61 to 75 % for
  reads of 150 bases. So more threads pay for large samples and long reads, and little for
  small samples.
- **Memory.** By the benchmark files of the workflow no step used more than about 7 GB.
  Qualimap starts Java with `qualimap_memory` (10G in `config.yaml`), and two Qualimap steps
  can run at the same time. `samtools sort` takes memory per thread, so the need grows with
  the threads. Slurm reported more: 25 GB for one task with 24 GB, and three of eight tasks
  with 8 threads reached their 32 GB. None of them was killed. The figure of Slurm seems to
  include the file cache.
- **The counts do not depend on the threads.** bowtie2 placed test reads the same way with
  every thread count. The header of a count table records the featureCounts command with its
  thread number, so two tables can differ in the header and agree in every count.

**Priority.** Leave the QoS at its default. On the cluster of these runs a waiting job that
was raised to a higher QoS started at once although its CPUs were not free. Slurm then
suspended it and the running jobs on the same cores in turns of 30 seconds, jobs of other
users among them. The QoS of a running job could not be lowered again, so the job had to be
cancelled and submitted again. A higher QoS is safe only for a job that fits into the free
CPUs. To get a waiting job to start earlier, ask for fewer CPUs, or put your other waiting
jobs behind it with `scontrol update JobId=<job id> Nice=20`.

## 9) Where the work happens

- **Space.** The job folder of a task peaked at 5.0 to 6.4 times the compressed FASTQ size
  of its sample. That includes the FASTQ files twice, as downloaded and as the workflow
  copies them. The array script asks for seven times the FASTQ size plus 5 GB of free space
  and stops a task that finds less.
- **Space for a run from the Sequence Read Archive (SRA).** A sample with the source
  `sra_paired` has no FASTQ file when its task starts. The workflow unpacks the run into two
  FASTQ files with `fasterq-dump`, writes both once more with short read names, and
  compresses the second pair. The job folder is largest while both unpacked pairs exist. So
  the array script estimates the unpacked size before the workflow starts. It asks the SRA
  for the numbers of spots and bases of the run, with `vdb-dump` of the image. A spot is one
  sequenced fragment with all its reads, for paired reads one pair. The estimate is two
  bytes per base, for the base and its quality, and 300 bytes per spot, for the name lines
  of both reads. The script asks for three times this estimate, on top of seven times the
  size of the FASTQ files that exist and of the 5 GB. The log gives the numbers:

  ```
  SAMPLE_09: the SRA reports 1107090 spots and 332127000 bases for the run SRR2589044. Estimated from these numbers, not measured: unpacked FASTQ files of 950 MB, and 2850 MB of space for this sample.
  fastq_gb=0 sra_estimate_gb=2 needed_gb=7 free_gb=394
  ```

  `fastq_gb` counts the FASTQ files that exist when the task starts. `sra_estimate_gb` is
  the estimate for the runs that the workflow downloads. `needed_gb` holds both and the 5 GB.

  The two numbers of the estimate come from three public runs. They went through the
  download, the new read names and the compression in the image, on a workstation, while a
  program recorded the size of the work folder five times per second:

  | Run | Bases per spot | Read names in the SRA | Unpacked FASTQ | Bytes per spot besides the bases | Largest temporary files of `fasterq-dump` | Both unpacked pairs together | Zipped FASTQ |
  |---|---|---|---|---|---|---|---|
  | SRR2589044 | 2 x 150 | kept, about 41 characters | 944 MB | 294 | 0.99 x unpacked | 1.88 x unpacked | 0.28 x unpacked |
  | SRR1972739 | 2 x 101 | removed | 401 MB | 151 | 1.00 x unpacked | 1.93 x unpacked | 0.28 x unpacked |
  | SRR390728 | 2 x 36 | removed | 2018 MB | 151 | 1.17 x unpacked | 1.87 x unpacked | 0.18 x unpacked |

  In all three runs the work folder was largest while the workflow wrote the read names
  anew, when both unpacked pairs existed. The recorded sizes at that step were 1.88, 1.82
  and 1.87 times the unpacked size. In the second run the step took one second, and the
  recording missed its end. The first run also went through the rest of the workflow. After
  the compression its work folder held at most 3.8 times the zipped FASTQ size, which is
  1.05 times the unpacked size. Three times the estimate was 1.6, 2.0 and 2.4 times the size
  of both unpacked pairs of the three runs.

  What the estimate depends on:

  - The read length changes nothing in the two bytes per base. It changes the share of the
    name lines: the shorter the reads, the more of the unpacked size are name lines.
  - The bytes per spot depend on the read names. The script assumes 300, the value of a run
    that kept names of 41 characters. For a run without the original names the estimate is
    too large: 1.3 times the unpacked size for 2 x 101 bases, and 1.5 times for 2 x 36 bases.
    A run with longer names has more than 300 bytes per spot. The factor of three then
    still leaves a margin, a smaller one.
  - The size of the archive file is no basis. The unpacked files were 4.6, 4.7 and 10.8
    times as large as the archive file of the three runs.

  These are three small runs. No run of the size of a usual experiment was measured, and no
  task with a sample from the SRA ran on a cluster with this check.

  **When the SRA gives no usable answer,** the task stops before the workflow starts, and
  its log gives the reason. The script asks three times and waits at most 60 seconds for
  each answer (`SRA_QUERY_TRIES`, `SRA_QUERY_SECONDS`). A node that does not reach the SRA
  for this question does not reach it for the download either. `SRA_SPACE_CHECK=0` turns the
  question off: the task starts, its check of the free space leaves the run out, and its log
  holds a warning and `sra_estimate_gb=not_checked`. Use it only when you know that the work
  root has the space.
- **Node-local scratch** is the default work root. It keeps the load off the shared file
  system. It is also shared with every other job on the node, and it can be small. In one
  run four tasks stopped because the disk of their node was nearly full. Tasks of the run
  shared the node, and something else used that disk as well. What it was, was not found.
  The later tasks of that run and the whole second run worked on the shared file system.
  A task on the shared file system gave the same counts as on scratch.
- **Shared file system.** Set `WORK_ROOT=/path/to/work`. Count the space of all tasks that
  run at the same time. A file system that reports the free space of the whole storage does
  not show your quota, so the check of the script cannot protect you there.
- **Removal.** A task removes its job folder when it ends: after success, after a failure
  and after a signal. FASTQ and BAM files therefore exist only while the task runs. Set
  `copy_bam: True` in the configuration file to keep the BAM in the result folder.
- **One job.** The scratch folder holds the intermediate files of the samples that are being
  processed, and the index. With many cores, several samples are there at the same time.

## 10) Collect and check the results

On the cluster, write the md5 of every result file:

```bash
cd /path/to/myRna-seq/results_myrun
find . -type f ! -name MD5SUMS -print0 | LC_ALL=C sort -z | xargs -0 md5sum > MD5SUMS
```

On your own machine, copy and compare:

```bash
rsync -av --partial <login node>:/path/to/myRna-seq/results_myrun/ results_myrun/
cd results_myrun && md5sum -c --quiet MD5SUMS && echo "all files match"
```

Delete results on the cluster only after this check. A comparison of file sizes alone does
not notice a file that was damaged with its size unchanged.

To check that a count table is complete, compare its rows with the genes of the annotation,
here for `feature_type: CDS` and `attribute_type: gene_id`:

```bash
awk -F'\t' '$3 == "CDS"' /path/to/reference/annotation.gtf | grep -o 'gene_id "[^"]*"' | sort -u | wc -l
grep -v '^#' results_myrun/<name>/<name>_counts_paired_all.txt | tail -n +2 | wc -l
```

Give the first number to the array as `EXPECTED_FEATURES`, and every task checks it.

## 11) What we learned

The points come from the two runs of section 8, on one cluster. A number may differ on
yours.

- **A long command needs `sbatch`.** A plain `ssh <login node> '<long command>'` dies with
  the connection. Submit long work as a job. For short work on the login node use a detached
  session (`screen`, `tmux`) or `setsid nohup <command> > out.log 2>&1 < /dev/null &`.
- **Run a pilot.** Submit the smallest samples of each layout first. A problem with the data
  or the setup then shows within the hour, before the long tasks start.
- **Compute nodes may have HTTPS only.** On that cluster FTP worked from the login nodes
  only, and the compute nodes reached the internet through an HTTPS proxy. The download
  rule of the workflow, given an HTTPS link, failed in the first test on a refused
  connection. All FASTQ files were then downloaded over HTTPS by the job script, before the
  workflow.
- **Downloads fail often and for no visible reason.** The archive refused a share of new
  connections from every client that was tried, with a single connection and no load.
  Between 2 and 10 of 12 requests succeeded. An accepted connection transferred normally.
  Retrying was the answer, and the md5 the only proof of a complete file.
- **Limit the downloads.** All nodes left the site through one address, so the archive saw
  one client. Eight connections at the same time gave 25 to 42 MB per second together, one
  connection 0.8 to 6 MB per second.
- **Do not chain a download array and a workflow array.** The first design had a download
  task and a workflow task per sample, linked with `--dependency=aftercorr`. Workflow tasks
  stayed waiting with the reason `Dependency` although their download had succeeded: Slurm
  had already forgotten the finished download task (`MinJobAge`, 300 seconds there).
  `scontrol update JobId=<job id> Dependency=` freed them. In the later design each task
  downloads for itself through the download gate, as `DOWNLOAD=1` does.
- **Some paired runs need the Sequence Read Archive.** For one study the European archive
  held one FASTQ file per paired run, with reads not marked as first and second. A job of
  its own downloaded the archive file over HTTPS, checked it with `vdb-validate`, converted
  it with `fasterq-dump --split-files`, compared reads and bases with the run record, and
  gave the two files to the workflow as local files. The share of concordant pairs in the
  bowtie2 report then showed that the two files held true pairs. This job is not part of the
  scripts here.
- **Repeat a known sample.** Three samples that had been processed a year earlier were
  processed again on the cluster, from the files of the archive, with the same image, the
  same reference and the same settings. Both count tables of each sample were identical byte
  for byte. The test covered two paired samples and one single-end sample, with 2 to 21
  million reads or read pairs. Repeats on the shared file system and with 16 CPUs gave the
  same tables. The bigWig files of two of the three samples were not identical: one
  differed in 40 of 27.5 million bases. The likely cause is that
  `bamCoverage --ignoreDuplicates` depends on the order of reads in the BAM, which bowtie2
  with several threads does not fix. That was not proven.
- **A cancelled array is not a failed array.** The status table shows a cancelled task as
  `failed: CANCELLED`. Keep a note of what you cancelled on purpose.

## 12) How these instructions were tested

Most commands were run on a cluster with an earlier version of the job scripts. The newer parts
were then run on the same cluster with the test reads: the index job of section 3d, an index
that does not belong to the FASTA, a group on the last lines of a sheet without a final line
end, the whole array submitted again, finished results with another `bowtie2_options` and
`min_mapping_quality`, `write_cram` with and without the `.fai` file, the published
annotation, a cancelled task, and `--status` for tasks that were submitted twice.

Two newer parts were tested with a stand-in for Apptainer only: the kept report of a failed CRAM
check, and a copy that differs from the job folder. `tests/test_slurm/test_slurm_scripts.py`
holds checks of all these parts.

The commands were run on one cluster with Slurm 25.11 and Apptainer 1.5, with the test reads
of the repository, with both job scripts and with two images pulled from the address of
section 3b at different dates.

Run, with the result that this file describes:

- section 3: the image record, the listing of account and partitions, the probe job, the
  index job and the md5 list of the reference;
- section 4: the test with the expected counts;
- section 5: one job with a selected sample and then with all samples, with FASTQ files and
  reference outside the workflow folder. One sample had a wrong md5. The other samples
  finished, the log named the sample, and the same command processed only that sample after
  the md5 was corrected;
- section 6: the task list, one task, four tasks with a limit of one and then two at a time,
  a task for two samples with one `run_tag`, single-end, paired and nanopore samples;
- section 7: the status table, a task with a wrong md5 found and run again alone, the whole
  array submitted again, a cancelled task, a task at its time limit, a task with too little
  memory, a task that finds too little free space (with a stand-in for `df`), `UNLOCK=1` after a cancelled job, `scontrol hold` and `release`,
  `scontrol update ... ArrayTaskThrottle`;
- section 10: the md5 list, the copy to another machine and the comparison there.

Every count table of these runs gave the expected counts.

Run in another form: `DOWNLOAD=1` was tested with a web server inside the job, with good
files, a wrong md5, a missing file, a line without md5, and one slot in the download gate.
The download function is reduced from the one of the two runs of section 8, where it
fetched files over HTTPS from the archive. The script here did not download from an archive.
`scontrol update ... Nice=20` was accepted for a waiting job. Its effect on the start order
was not tested. The estimate for a run from the Sequence Read Archive was tested in the
image on a workstation, with a stand-in for `apptainer`: the array script asked the archive
about two public runs and about an accession that does not exist. Section 9 gives the
measurements behind the estimate.

Not run: `git clone`, `apptainer pull`, the `ftp://` and `sra_paired` sources inside a job,
`scontrol update ... Dependency=`, and the commands of the Sequence Read Archive route. No
real sample went through these two scripts: the numbers of sections 8, 9 and 11 come from
the job scripts that these two were reduced from.

Not covered: a task that Slurm starts again after a node failure, a work root that fills
while tasks run, and a sample sheet with commas inside a field.
