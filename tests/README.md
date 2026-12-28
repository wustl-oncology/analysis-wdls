# Tool tests

Each of the 126 WDL 1.0 tools in `definitions/tools/` has at least one pytest test in
`tests/tools/`. A test runs one task on the small chr17 bundle in `test_inputs/` and checks the
outputs. Tasks run through miniwdl by default, or through Cromwell, either locally or on Google
Cloud Batch (see "Running on Cromwell"). Each test asserts that every output exists, is
non-empty and is well-formed (valid VCF/BAM/TSV/gzip). It also checks one cheap real property,
such as the TP53 hotspot (chr17:7675088 C>T) being called, records surviving a filter, or a
sample being renamed.

## Setup (once per machine)

### 1. Python environment

You need miniwdl (1.16+), pytest, pytest-xdist (to run tests in parallel), and host samtools/bcftools/tabix/bgzip for the output
checks. The tests look for miniwdl at `$MINIWDL`, then `tmp/conda_miniwdl/bin/miniwdl`, then
`PATH`. They look for samtools and the others in `tmp/conda_hisat2/bin`, then `PATH`.

```bash
conda create -y -p tmp/conda_miniwdl -c conda-forge -c bioconda \
    python=3.12 miniwdl pytest pytest-xdist samtools bcftools htslib
export PATH=$PWD/tmp/conda_miniwdl/bin:$PATH
```

### 2. Test data (`test_inputs/`, ~460 MB, not in git)

`test_inputs/` is gitignored, so a fresh clone doesn't have it. Copy it in from a machine that
already has it, then verify it:

```bash
rsync -a <host>:/path/to/analysis-wdls/test_inputs/ test_inputs/
python3 tests/data/check_inputs.py        # must print "OK"
```

Rebuilding from scratch with `tests/data/build_stage_a.sh` and then `build_stage_b.sh` is
possible, but has prerequisites:
- Stage A reads the reference bundle and HCC1395 results under `/storage1` (paths at the top of
  the script). It also expects the HLA-region CRAMs in `tmp/hla_typing/`.
- Stage B expects the RNA BAM in `tmp/RNAseq_Tumor/` and runs Docker to build the aligner
  indexes.

Copying is much simpler.

### 3. Container runtime

miniwdl runs each task in a container. By default that is Docker, and the suite skips every
test if `docker info` fails. On a cluster without a Docker daemon, use Singularity/Apptainer
or Podman instead:

```bash
export MINIWDL__SCHEDULER__CONTAINER_BACKEND=singularity   # or podman
export SINGULARITY_CACHEDIR=/some/scratch/singularity_cache  # image cache; needs several GB
```

With a non-Docker backend, the conftest checks for `singularity`/`apptainer`/`podman` on `PATH`
instead of Docker. The bisulfite align/pileup helpers call `docker run` directly, which is a
workaround for the biscuit WDL bugs. They need Docker on this machine with either runner. Without it they fail, and their downstream tests
(markdup, vcf2bed, bedgraph_to_bigwig) skip.

### 4. Resources

The tool WDLs take optional `cores`, `memory_gb` and `preemptible_tries` inputs, whose defaults are
the production values. The runner sets `cores` to 2 and `memory_gb` to 4 on every task that has
them, and the commands derive their thread counts and Java heaps from those. So most tests fit in
4 GB. `test_manta_somatic` needs 6 GB, because Manta reserves 4 GB for one of its steps.

Give Docker at least 8 GB of memory (Docker Desktop: Settings > Resources). With 4 GB, set
`WDL_TEST_MEMORY_GB=3` and expect `test_manta_somatic` to fail.

On a Mac, this wrapper raises Docker Desktop to 8 GB for one command, then lowers it to 4 GB:

```bash
tests/scripts/with_docker_memory.sh python -m pytest -m tier1 tests
```

Set `DOCKER_TEST_GB` and `DOCKER_IDLE_GB` for other sizes. Each change restarts Docker Desktop, so
the script won't make one while other containers or image builds are running.

Give Docker plenty of disk too: the images for tier 1 take about 70 GB unpacked, on top of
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

# Two test files at a time (each needs its own 4 GB)
tmp/conda_miniwdl/bin/pytest -m tier1 -n 2 --dist loadfile
```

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

## Running on Cromwell

Cromwell is the production engine. With `--runner=cromwell`, pytest starts one Cromwell server for
the session, submits each test to it as a small generated workflow, and stops it at the end. You
need Java 17 or newer, the `requests` Python package, and a Cromwell jar from
<https://github.com/broadinstitute/cromwell/releases> (91 was tested) in `tmp/cromwell/`.

**Locally**, in Docker, with no cloud access:

```bash
pytest --runner=cromwell tests/tools/test_bam_processing.py
```

**On Google Cloud Batch**, which `WDL_GCS_ROOT` selects:

```bash
pip install google-cloud-storage
export WDL_GCP_PROJECT=<project>
export WDL_GCS_ROOT=gs://<bucket>/<prefix>          # test data and Cromwell's working files
export WDL_GCP_SERVICE_ACCOUNT=<account that runs the Batch jobs>
# This also needs application-default credentials with access to the bucket and to Batch.

python tests/cromwell_backend.py sync               # upload the test data; repeat when it changes
pytest --runner=cromwell -m tier1 tests/tools/test_bam_processing.py    # a small check first
pytest --runner=cromwell -m tier1 -n 16             # then everything
```

The bucket's name can't contain underscores, and the runner refuses one that does. `select_variants`,
`variants_to_table` and `docm_gatk_haplotype_caller` read their inputs straight from `gs://`, and
GATK 4.1 fails there with `URISyntaxException: Illegal character in hostname`. Production runs of
these tasks have the same limit.

Leave out `--dist loadfile` on Batch. It would limit the run to one test per file at a time.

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

- `.github/workflows/tool-tests.yaml` runs tier 1 on pull requests that touch the tools or the
  tests, in seven shards.
- `.github/workflows/tool-tests-nightly.yaml` runs tier 2, plus a few tools on Cromwell.

Both get `test_inputs/` from the archive that `tests/data/bundle.json` names, and do nothing except
warn while its `url` is empty. The first job downloads the archive (about 390 MB), checks its sha256
and unpacks it into GitHub's cache. The test jobs restore it from there, so the archive is downloaded
again only when the data changes or the cache has expired.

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

`python3 tests/data/bundle.py fetch` also fills `test_inputs/` in a fresh clone.

## Layout

| Path | Contents |
|---|---|
| `run_task.py` | Adds the resource inputs, runs one task with miniwdl or Cromwell, and returns outputs as absolute paths. A failure raises `TaskFailed`, with `run_dir`. |
| `cromwell_backend.py`, `cromwell/` | The Cromwell runner: generated wrapper workflow, server, Cloud Storage upload and download; and the server configurations. |
| `data/` | Scripts that build, check and package `test_inputs/`. |
| `helpers.py` | `run_tool()`, which loads `tools/inputs/<tool>.json` and applies overrides (`None` drops a key). Also the VCF/BAM/TSV assertions and the `known_bug`, `new_bug` and `missing_input` markers. |
| `conftest.py` | Session fixtures shared across files, such as the germline HaplotypeCaller chain. |
| `tools/inputs/*.json` | Input templates. `${TEST_INPUTS}` and `${FIXTURES}` are expanded at run time. |
| `tools/fixtures/` | Small hand-made inputs that `test_inputs/` lacks, such as SV VCFs, a pVACseq report and a bedgraph. |
| `tools/test_<family>.py` | The tests, grouped by family. |

Some tools consume another tool's output (kallisto feeds transcript_to_gene, and biscuit_align
feeds markdup, pileup and vcf2bed). The upstream run is cached per module. If it fails, its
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
  - the HLA BAMs have no chr6
  - no graft/host BAMs for xenosplit
  - two tools that no workflow references

Running with `-rsx` lists every skip and xfail reason.

## Environment limits

- Most images are amd64 only. On an arm64 Mac they run under emulation, which is slow and lacks
  AVX. Tools that need it (flexbar in `trim_fastq` and `sequence_align_and_tag`) die with an
  illegal instruction, and `run_tool` turns that into a skip on arm64 hosts only.
- miniwdl bind-mounts inputs, so a task that runs `mv` on an input fails with "Device or resource
  busy". Pass `copy_input_files=True` to `run_tool` for those. Cromwell doesn't need it.
- `test_filter_vcf_coding_variant` needs internet access: `filter_vep --ontology` looks terms up
  in a web service.
