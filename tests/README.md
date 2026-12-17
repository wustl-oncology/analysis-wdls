# Tool tests

Each of the 126 WDL 1.0 tools in `definitions/tools/` has at least one pytest test in
`tests/tools/`. A test runs one task through miniwdl on the small chr17 bundle in
`test_inputs/` and checks the outputs. Each test asserts that every output exists, is
non-empty and is well-formed (valid VCF/BAM/TSV/gzip). It also checks one cheap real property,
such as the TP53 hotspot (chr17:7675088 C>T) being called, records surviving a filter, or a
sample being renamed.

## Setup (once per machine)

### 1. Python environment

You need miniwdl (1.16+), pytest, and host samtools/bcftools/tabix/bgzip for the output
checks. The tests look for miniwdl at `$MINIWDL`, then `tmp/conda_miniwdl/bin/miniwdl`, then
`PATH`. They look for samtools and the others in `tmp/conda_hisat2/bin`, then `PATH`.

```bash
conda create -y -p tmp/conda_miniwdl -c conda-forge -c bioconda \
    python=3.12 miniwdl pytest samtools bcftools htslib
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
workaround for the biscuit WDL bugs. Without Docker they fail, and their downstream tests
(markdup, vcf2bed, bedgraph_to_bigwig) skip.

### 4. Resources

Run the suite on a compute node, not a login node. Give it at least 4 CPUs and 16 GB.
Several tasks hardcode a large Java heap (see "Environment limits"), so set
`WDL_MEMORY_MAX=16G` to let them start. Tests run serially. Expect roughly 1–2 hours for
`-m tier1` the first time, while images are pulled, and less afterwards. For example, with LSF:

```bash
bsub -Is -n 4 -M 16G -R 'rusage[mem=16G]' -q <interactive-queue> bash
cd analysis-wdls
export PATH=$PWD/tmp/conda_miniwdl/bin:$PATH WDL_MEMORY_MAX=16G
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
```

Markers are defined in `pytest.ini`:

| Marker | Meaning |
|---|---|
| `tier1` | Runs on the bundled `test_inputs/` |
| `tier2` | Needs data the bundle lacks; skips with a reason |
| `slow` | Takes several minutes (manta, smoove, VEP, and similar) |

Settings come from environment variables:

| Variable | Default | Meaning |
|---|---|---|
| `MINIWDL` | `tmp/conda_miniwdl/bin/miniwdl`, then `PATH` | miniwdl binary |
| `WDL_RUNS_DIR` | `tmp/wdl_runs/` (gitignored) | where run directories go |
| `WDL_CPU_MAX` / `WDL_MEMORY_MAX` | `4` / `3G` | clamp every task's runtime request |
| `WDL_TASK_TIMEOUT` | `900` | seconds before a run is killed |

Each run gets its own directory, `tmp/wdl_runs/<tool or run name>/<timestamp>/`. When a run fails, the error
names that directory, and the task's `stderr.txt` and `command` are under it.

## Layout

| Path | Contents |
|---|---|
| `run_task.py` | Writes the inputs JSON, runs `miniwdl run --task` and returns outputs as absolute paths. A failure raises `TaskFailed`, with `run_dir`. |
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

Every task's memory request is clamped to 3 GB, but some commands hardcode a larger Java heap,
such as `-Xmx16g` in sort_vcf, `-Xmx8g` in the GATK3 tools and `-Xmx38g` in
picard_merge_vcfs. On a small Docker VM, the JVM may refuse to start or be OOM-killed. That
is a limit of the test machine, not a WDL bug.

Manta's `mergeLocusGraph` step reserves 4 GB inside the container. On a Docker VM with less
than about 5 GB (Docker Desktop's default is 4 GB), `test_manta_somatic` fails with "Task
memory requirement exceeds full available resources".
