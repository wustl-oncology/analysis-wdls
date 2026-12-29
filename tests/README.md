# WDL Tests

Each of the WDL 1.0 tools in `definitions/tools/` has at least one pytest test in `tests/tools/`. A test runs one task on the tiny chr17 bundle in `test_inputs/` and checks the outputs. Tasks run through miniwdl by default, or through Cromwell, either locally or on Google Cloud Batch (see "Running on Cromwell"). Each test asserts that every output exists, is
non-empty and is well-formed (valid VCF/BAM/TSV/gzip). It also checks one cheap real property, such as the TP53 hotspot (chr17:7675088 C>T) being called, records surviving a filter, or a sample being renamed.  

**These tests can be and should be made more comprehensive, but this is a starting point!**

## Contents

- [Setup (once per machine)](#setup-once-per-machine)
  - [Python environment](#1-python-environment)
  - [Test data](#2-test-data)
    - [Rebuilding test data](#rebuilding-test-data)
  - [Container runtime](#3-container-runtime)
  - [Resources](#4-resources)
- [Running](#running)
- [Running on Cromwell](#running-on-cromwell)
- [CI](#ci)
- [Layout](#layout)
- [Skips and expected failures](#skips-and-expected-failures)
- [To fix in the next pass](#to-fix-in-the-next-pass)
- [Environment limits](#environment-limits)

## Setup (once per machine)

### 1. Python environment

`tests/requirements.txt` has the Python packages, at the versions that CI uses. You also need samtools
for the output checks; without it, the tests that read BAMs skip.

```bash
conda create -y -p tmp/conda_miniwdl -c conda-forge -c bioconda python=3.12 samtools bcftools htslib
export PATH=$PWD/tmp/conda_miniwdl/bin:$PATH
pip install -r tests/requirements.txt
```

The tests look for miniwdl at `$MINIWDL`, then in `tmp/conda_miniwdl/bin`, then on `PATH`. They look
for samtools in `tmp/conda_miniwdl/bin`, then on `PATH`.

### 2. Test data

The test data is large enough (~400 MB) that we don't want to keep it in git, so we download it to the `test_inputs/` folder, then verify it:

```bash
python3 tests/data/bundle.py fetch        # downloads data and checks its sha256
python3 tests/data/check_inputs.py        # must print "OK"
```
#### Rebuilding test data

You only need to rebuild the test data to change what's in it. `tests/data/build_inputs.py` subsets data from real pipeline inputs and results to get tiny test files (we use the HCC1395 cell line), then makes the additional inputs from those. It skips the files that exist, so delete anything that you want to rebuild.

Set these paths:

| Variable | Path to |
|---|---|
| `REF` | a [reference bundle](https://github.com/genome/analysis-workflows/wiki/Gathering-input-files) |
| `RES` | completed somatic pipeline results |
| `RNA` | an aligned RNA-seq BAM, with its index |

Example:

```bash
REF="/storage1/fs1/timley/Active/aml_ppg/analysis/tmp/reference_bundles/human_GRCh38_ens105" \
RES="/storage1/fs1/timley/Active/aml_ppg/gms_data/model_data/0f64bc9e533e4126ab37eb8856c33ea6/buildb0e2a988c6a442b8be0136db8f543733/results" \
RNA="tmp/RNAseq_Tumor/aligned/RNAseq_Tumor.bam" \
python3 tests/data/build_inputs.py
```

- It checks all the inputs before it builds anything, and lists all the problems. A path is only required if a missing file needs it.

- `--dry-run` shows what would be built. `--out DIR` builds in a different folder.
- It uses `samtools` (1.17 or later), `bcftools`, `tabix` and `bgzip` from `PATH`. Set `SAMTOOLS`,
  `BCFTOOLS`, `TABIX` or `BGZIP` to use a copy not in your PATH. It also needs Docker, for the
  aligner indexes and to run OptiType and PHLAT. PHLAT takes about 4.4 GB of memory. Docker Desktop
  with 4 GB can still run it, by using swap.

- A full build takes about 5 minutes if the inputs are on a local disk and the Docker images are already
  downloaded. Four of those are for OptiType and PHLAT. The PHLAT image is 9 GB.

### 3. Container runtime

miniwdl runs each task in a container. By default that is Docker, and the suite skips every
test if `docker info` fails. On a cluster without a Docker daemon, use Singularity/Apptainer
or Podman instead:

```bash
export MINIWDL__SCHEDULER__CONTAINER_BACKEND=singularity   # or podman
export SINGULARITY_CACHEDIR=/some/scratch/singularity_cache  # image cache; needs several GB
```

With a non-Docker backend, the conftest checks for `singularity`/`apptainer`/`podman` on `PATH`
instead of Docker.

### 4. Resources

The tool WDLs take optional `cores`, `memory_gb` and `preemptible_tries` inputs, whose defaults are
the production values. The runner sets `cores` to 2 and `memory_gb` to 4 on every task that has
them, and the commands derive their thread counts and Java heaps from those. So most tests fit in
4 GB. Two need 6 GB: `test_manta_somatic`, because Manta reserves 4 GB for one of its steps, and
`test_phlat`, because its index takes over 4 GB.

Give Docker at least 8 GB of memory (Docker Desktop: Settings > Resources). With 4 GB, set
`WDL_TEST_MEMORY_GB=3` and expect `test_manta_somatic` to fail, and `test_phlat` too on Cromwell.

On a Mac, this wrapper raises Docker Desktop to 8 GB for one command (or keeps its limit, if that's
already higher), then sets it to 4 GB:

```bash
tests/scripts/with_docker_memory.sh python -m pytest -m tier1 tests
```

Set `DOCKER_TEST_GB` and `DOCKER_IDLE_GB` for other sizes. Each change restarts Docker Desktop, so
the script won't make one while other containers or image builds are running.

Give Docker plenty of disk too: the images for tier 1 take about 80 GB unpacked, on top of
whatever else you keep there. When Docker's disk is full, miniwdl reports "docker image not found"
instead of the real cause. If you see that for an image that exists, run
`docker pull --platform linux/amd64 <image>` by hand, which prints the actual error.

On a cluster, use a compute node, not a login node. For example, with LSF:

```bash
bsub -Is -n 4 -M 16G -R 'rusage[mem=16G]' -q <interactive-queue> bash
cd analysis-wdls
export PATH=$PWD/tmp/conda_miniwdl/bin:$PATH
export MINIWDL__SCHEDULER__CONTAINER_BACKEND=singularity
pytest -m tier1 -rsx --junitxml=tmp/tier1.xml 2>&1 | tee tmp/tier1.log
```

If your cluster can only run containers by submitting jobs (for example, LSF's `-a 'docker(image)'`
and no Singularity on the nodes), miniwdl can't launch them from inside one job. In that case,
run the suite on a workstation that has Docker.

## Running

```bash
# Everything that can run on a laptop (needs Docker; images are pulled on first use)
tmp/conda_miniwdl/bin/pytest -m tier1

# One family, or one test
tmp/conda_miniwdl/bin/pytest tests/tools/test_vcf_filtering.py
tmp/conda_miniwdl/bin/pytest tests/tools/test_rna.py::test_kallisto

# Skip the multi-minute callers
tmp/conda_miniwdl/bin/pytest -m "tier1 and not slow"

# Two tests at a time (each needs its own 4 GB)
tmp/conda_miniwdl/bin/pytest -m tier1 -n 2 --dist loadgroup
```

Always use `--dist loadgroup` with `-n`. It keeps the tests that share an upstream run on one worker.
With another mode, each worker repeats that run.

`--tier 1`, `--tier 2` and `--tier all` select tests like `-m tier1` and `-m tier2` do.

miniwdl caches each successful task in `tmp/wdl_runs/.call_cache`. A rerun only executes tasks
whose WDL or inputs changed, so fixing an assertion or one tool doesn't repeat the rest. Set
`WDL_CALL_CACHE=0` to run everything again.

Markers are defined in `pytest.ini`:

| Marker | Meaning |
|---|---|
| `tier1` | Runs on the bundled `test_inputs/` |
| `tier2` | Needs data the bundle lacks; skips with a reason |
| `slow` | Takes several minutes (manta, smoove, VEP, and similar) |

Settings come from environment variables:

| Variable | Default | Meaning |
|---|---|---|
| `WDL_RUNNER` | `miniwdl` | `miniwdl` or `cromwell`; `pytest --runner=...` overrides it |
| `WDL_TEST_CORES` / `WDL_TEST_MEMORY_GB` | `2` / `4` | the `cores` and `memory_gb` inputs, never above a tool's own default |
| `WDL_RUNS_DIR` | `tmp/wdl_runs/` (gitignored) | where run directories go |
| `MINIWDL` | `tmp/conda_miniwdl/bin/miniwdl`, then `PATH` | miniwdl binary |
| `WDL_CPU_MAX` / `WDL_MEMORY_MAX` | `0` (what the host has) | miniwdl only: clamp every task's runtime request |
| `WDL_TASK_TIMEOUT` | `900` | miniwdl only: seconds before a run is killed, including the image pull |
| `WDL_CALL_CACHE` | `1` | miniwdl only: `0` turns the call cache off |

Each run gets its own directory, `tmp/wdl_runs/<tool or run name>/<timestamp>/`. When a run fails, the error
names that directory, and the task's `stderr.txt` and `command` are under it.

Nothing deletes old run directories, so `tmp/wdl_runs/` keeps growing. You can delete it whenever no
tests are running. That also empties the call cache, so the next run executes every task.

## Running on Cromwell

Cromwell is the production engine. With `--runner=cromwell`, pytest starts one Cromwell server for
the session, submits each test to it as a small generated workflow, and stops it at the end. You
need Java 17 or newer, the Python packages above (miniwdl reads the WDLs), and the Cromwell jar:

```bash
python3 tests/scripts/fetch_cromwell.py   # downloads 220 MB to tmp/cromwell/ and checks its sha256
```

**Locally**, in Docker, with no cloud access:

```bash
pytest --runner=cromwell tests/tools/test_bam_processing.py
```

Each task gets a copy of its inputs, and is held to the `cpu` and `memory` in its `runtime` block. One
that uses more memory than that is killed, as on Batch. miniwdl limits only the CPUs.

**On Google Cloud Batch**, which `WDL_GCS_ROOT` selects:

```bash
pip install google-cloud-storage
export WDL_GCP_PROJECT=<project>
export WDL_GCS_ROOT=gs://<bucket>/<prefix>          # test data and Cromwell's working files
export WDL_GCP_SERVICE_ACCOUNT=<account that runs the Batch jobs>
# This also needs application-default credentials with access to the bucket and to Batch.

python tests/cromwell_backend.py sync               # upload the test data; repeat when it changes
pytest --runner=cromwell -m tier1 tests/tools/test_bam_processing.py    # a small check first
pytest --runner=cromwell -m tier1 -n 16 --dist loadgroup                # then everything
```

The bucket's name can't contain underscores, and the runner refuses one that does. `select_variants`,
`variants_to_table` and `docm_gatk_haplotype_caller` read their inputs straight from `gs://`, and
GATK 4.1 fails there with `URISyntaxException: Illegal character in hostname`. Production runs of
these tasks have the same limit.

Nothing deletes the files in the bucket. After a run, `$WDL_GCS_ROOT/executions/` and
`$WDL_GCS_ROOT/uploads/` can go. A lifecycle rule on the bucket that deletes objects under those two
prefixes after a few days does it for you. Keep the test data that `sync` uploaded, under
`test_inputs/` and `fixtures/`. A rule that deleted it would mean another `sync` before the next run.

Outputs are downloaded to the run directory, so the assertions are the same as with miniwdl. Tests
pass `preemptible_tries=0`. `applyBqsr` in `bqsr.wdl` ignores it and asks for a preemptible VM.

| Variable | Default | Meaning |
|---|---|---|
| `CROMWELL_URL` | none | use this running server instead of starting one |
| `CROMWELL_JAR` | newest in `tmp/cromwell/` | jar to start |
| `CROMWELL_CONF` | `tests/cromwell/{gcpbatch,local}.conf` | server configuration |
| `CROMWELL_JAVA` / `CROMWELL_HEAP` | `java` / `2g` | how to start it |
| `CROMWELL_OPTIONS` | none | workflow options JSON to send with every test |
| `WDL_CROMWELL_TIMEOUT` | `3600` | seconds before a workflow is aborted |
| `WDL_CROMWELL_LOCAL_JOBS` | `2` | local only: tasks at a time |
| `WDL_GCP_REGION` | `us-central1` | Batch only |

## CI

- `.github/workflows/tool-tests.yaml` runs on pull requests that touch the tools or the tests. It
  runs tier 1 twice, with miniwdl and on a local Cromwell, each in seven shards. Tier 2 isn't in it,
  because every tier 2 test still skips for lack of data.
- `.github/workflows/verify.yaml` checks the syntax of the WDLs, and that `workflows.zip` matches
  `definitions/`. If it doesn't, run `./zip_wdls.sh` and commit the result.

The first gets `test_inputs/` from the archive that `tests/data/bundle.json` names, and keeps it in
GitHub's cache. It is downloaded again only when the data changes or the cache has expired.

The archive lives in `gs://leylab_public/analysis-wdls-test-data/`. The runners download it without
logging in, so it must be publicly readable. To publish new data:

```bash
python3 tests/data/bundle.py pack      # writes tmp/test_inputs.tar.gz and updates the sha256

# Put the start of the sha256 in the name, so older commits can still get their own data.
NAME=test_inputs-$(python3 -c 'import json; print(json.load(open("tests/data/bundle.json"))["sha256"][:8])').tar.gz
gcloud storage cp --no-clobber tmp/test_inputs.tar.gz gs://leylab_public/analysis-wdls-test-data/$NAME

# This must say 200. A 403 means that the file isn't publicly readable.
curl -sI https://storage.googleapis.com/leylab_public/analysis-wdls-test-data/$NAME | head -1
```

Then set `url` in `tests/data/bundle.json` to that `https://` address and commit it.

## Layout

| Path | Contents |
|---|---|
| `requirements.txt` | Python packages, at the versions that CI uses. |
| `run_task.py` | Adds the resource inputs, runs one task with miniwdl or Cromwell, and returns outputs as absolute paths. A failure raises `TaskFailed`, with `run_dir`. |
| `cromwell_backend.py`, `cromwell/` | The Cromwell runner: generated wrapper workflow, server, Cloud Storage upload and download; and the server configurations. |
| `data/` | Scripts that build, check, package and download `test_inputs/`. |
| `scripts/with_docker_memory.sh` | Gives Docker Desktop more memory while one command runs. |
| `scripts/extract_call_options.py` | Lists how the workflows call each tool, in `tmp/call_options.json`. Handy when writing a test. |
| `helpers.py` | `run_tool()`, which loads `tools/inputs/<tool>.json` and applies overrides (`None` drops a key). Also the VCF/BAM/TSV assertions `cached_result()` for shared upstream runs, and `known_bug`, `new_bug`, `missing_input` and `needs_samtools`. |
| `conftest.py` | Session fixtures shared across files, such as the germline HaplotypeCaller chain. |
| `tools/inputs/*.json` | Input templates. `${TEST_INPUTS}` and `${FIXTURES}` are expanded at run time. |
| `tools/fixtures/` | Small hand-made inputs that `test_inputs/` lacks, such as a pVACseq report and a bedgraph. |
| `tools/test_<family>.py` | The tests, grouped by family. |

Some tools consume another tool's output (kallisto feeds transcript_to_gene, and biscuit_align
feeds markdup, pileup and vcf2bed). The upstream run happens once per
worker, and an `xdist_group` mark keeps the tests that share it on one worker. If it fails, its
consumers skip, naming the upstream failure, rather than failing too.

## Skips and expected failures

- **Known bugs** found by reading the WDLs use `known_bug(...)`, which is `xfail(strict=True)`. The test
  asserts the correct behavior, so a fix turns it into an XPASS that fails the run. When that
  happens, remove the marker.
- **Newly found bugs** use `new_bug(...)`, which is `xfail(strict=False)`, with a `NEW BUG:` reason
  that gives file:line.
- **Missing data** uses `missing_input(...)`, a skip that says what the bundle lacks:
  - no VEP cache
  - no STAR/CTAT or AGFusion databases
  - no QCannotation
  - the HLA-HD test isn't written yet (the bundle has HLA reads for it)
  - no graft/host BAMs for xenosplit
  - two tools that no workflow references
- **Broken bisulfite tools** are skipped for now. See "To fix in the next pass".

Running with `-rsx` lists every skip and xfail reason.

## To fix in the next pass

These are bugs in `definitions/`, not in the tests. Fix them together, in a separate branch.

**Bisulfite tools.** `bisulfite.wdl` can't finish until these are fixed. Each step feeds the next (align,
markdup, pileup, vcf2bed), so the tests of all four are skipped. Nothing is known to be
wrong with `biscuit_markdup.wdl` and `bisulfite_vcf2bed.wdl` themselves.

- [ ] `biscuit_align.wdl` takes the index as one file, `reference_index`. Declare its companion files too
      (`.bis.amb`, `.bis.ann`, `.bis.pac`, `.dau.bwt`, `.dau.sa`, `.par.bwt`, `.par.sa`). Without them,
      biscuit stops with "fail to locate the index files".
- [ ] `biscuit_pileup.wdl` writes `out.vcf` but declares `output.vcf`, so the task always fails.
- [ ] `biscuit_pileup.wdl` doesn't take a BAM index, so biscuit logs "Cannot find index" and the VCF has
      no records. In `bisulfite.wdl` its BAM comes from `merge_bams.wdl`, which doesn't make an index either.
- [ ] Pass the new files through `bisulfite.wdl` and `bam_to_trimmed_fastq_and_biscuit_alignments.wdl`.
- [ ] Add the new inputs to `tools/inputs/biscuit_*.json` and `_pileup()`, then remove the
      `_skip_until_fixed` marks in `test_bisulfite.py`.

**Other broken tools.** Each has a test marked `known_bug` or `new_bug`, with the file, line and cause in
the reason. To list them: `grep -rnE -A3 '^@(known|new)_bug' tests/tools`.

- [ ] `add_string_at_line.wdl`
- [ ] `add_string_at_line_bgzipped.wdl`
- [ ] `bcftools_merge.wdl`
- [ ] `cnvkit_vcf_export.wdl`
- [ ] `duphold.wdl`
- [ ] `gatk_haplotype_caller.wdl`
- [ ] `merge_bams.wdl`
- [ ] `smoove.wdl` (two bugs)
- [ ] `varscan_process_somatic.wdl`

## Environment limits

- Most images are amd64 only. On an arm64 Mac they run under emulation, which is slow and lacks
  AVX. Tools that need it (flexbar in `trim_fastq` and `sequence_align_and_tag`) die with an
  illegal instruction, and `run_tool` turns that into a skip, but only when the tasks run on an
  arm64 host: on x86 and on Batch it's a failure.
- miniwdl bind-mounts inputs, so a task that runs `mv` on an input fails with "Device or resource
  busy". Pass `copy_input_files=True` to `run_tool` for those. Cromwell doesn't need it.
- `test_filter_vcf_coding_variant` needs internet access: `filter_vep --ontology` looks terms up
  in a web service.
