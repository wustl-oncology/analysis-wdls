"""Run one WDL task (or workflow) and return its outputs.

Usage from a test:

    from run_task import run_task
    out = run_task("samtools_flagstat", "samtoolsFlagstat",
                   {"bam": "${TEST_INPUTS}/bam/tumor_small.bam", ...})
    out["flagstats"]  # absolute local path to the output file

Two runners share this interface, chosen by $WDL_RUNNER or `pytest --runner`:

  miniwdl   (default) `miniwdl run --task` on this machine; see _run_miniwdl below
  cromwell  a Cromwell server, normally on Google Cloud Batch; see cromwell_backend.py

Tools are sized for production (up to 76 GB), so both runners pass small `cores` and
`memory_gb` inputs to every task that declares them; see resource_inputs().
"""

import functools
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TOOLS_DIR = REPO / "definitions" / "tools"
TEST_INPUTS = REPO / "test_inputs"
# Absolute, as miniwdl runs in a subdirectory of it.
RUNS_DIR = Path(os.environ.get("WDL_RUNS_DIR", REPO / "tmp" / "wdl_runs")).resolve()
INPUT_TEMPLATES = Path(__file__).resolve().parent / "tools" / "inputs"
FIXTURES = Path(__file__).resolve().parent / "tools" / "fixtures"


# Input names that set a task's size. The first name in each tuple is the convention; the
# others are older names that some tools keep (hlahd_dna, optitype_dna, phlat, pvac*, strelka).
RESOURCE_INPUTS = {
    "cores": ("cores", "threads", "nthreads", "n_threads", "cpu_reserved"),
    "memory_gb": ("memory_gb", "mem"),
    "preemptible_tries": ("preemptible_tries",),
}


def runner():
    """The selected runner: "miniwdl" or "cromwell"."""
    name = os.environ.get("WDL_RUNNER", "miniwdl").lower()
    if name not in ("miniwdl", "cromwell"):
        raise ValueError(f"WDL_RUNNER must be miniwdl or cromwell, not {name!r}")
    return name


def _find_miniwdl():
    env = os.environ.get("MINIWDL")
    if env:
        return env
    local = REPO / "tmp" / "conda_miniwdl" / "bin" / "miniwdl"
    if local.exists():
        return str(local)
    found = shutil.which("miniwdl")
    if found:
        return found
    raise RuntimeError("miniwdl not found; set $MINIWDL or put it on PATH")


class TaskFailed(RuntimeError):
    """Raised when miniwdl exits non-zero. Carries the run dir and log tail."""

    def __init__(self, message, run_dir=None, stderr_tail=""):
        super().__init__(message)
        self.run_dir = run_dir
        self.stderr_tail = stderr_tail


def resolve_placeholders(obj, test_inputs=TEST_INPUTS):
    """Recursively replace ${TEST_INPUTS} and ${FIXTURES} in every string of obj."""
    if isinstance(obj, str):
        return obj.replace("${TEST_INPUTS}", str(test_inputs)).replace("${FIXTURES}", str(FIXTURES))
    if isinstance(obj, list):
        return [resolve_placeholders(x, test_inputs) for x in obj]
    if isinstance(obj, dict):
        return {k: resolve_placeholders(v, test_inputs) for k, v in obj.items()}
    return obj


def load_inputs(tool, **overrides):
    """Load tests/tools/inputs/<tool>.json (placeholders resolved) and apply overrides.

    An override whose value is None removes that key.
    """
    path = INPUT_TEMPLATES / f"{tool}.json"
    data = json.loads(path.read_text()) if path.exists() else {}
    for k, v in overrides.items():
        if v is None:
            data.pop(k, None)
        else:
            data[k] = v
    return resolve_placeholders(data)


def _tail(path, n=60):
    try:
        lines = Path(path).read_text(errors="replace").splitlines()
    except OSError:
        return ""
    return "\n".join(lines[-n:])


def _failure_details(run_dir):
    """Collect the tail of the most relevant logs under a failed run dir."""
    parts = []
    run_dir = Path(run_dir)
    # Task stderr files hold the tool's own error message.
    for stderr in sorted(run_dir.rglob("stderr.txt"), key=lambda p: p.stat().st_mtime)[-2:]:
        parts.append(f"--- {stderr.relative_to(run_dir)} ---\n{_tail(stderr, 40)}")
    for log in sorted(run_dir.rglob("*.log"), key=lambda p: p.stat().st_mtime)[-1:]:
        parts.append(f"--- {log.relative_to(run_dir)} ---\n{_tail(log, 25)}")
    return "\n".join(parts)


@functools.lru_cache(maxsize=None)
def load_wdl(path):
    """Parse and type-check a WDL file (cached per process)."""
    try:
        import WDL
    except ImportError as exc:
        raise RuntimeError("the miniwdl Python package must be installed in the environment that "
                           "runs pytest (pip install miniwdl)") from exc
    return WDL.load(str(path))


def load_target(wdl_path, task, workflow=False):
    """The WDL.Task or WDL.Workflow to run."""
    doc = load_wdl(wdl_path)
    if workflow or not task:
        if doc.workflow is None:
            raise ValueError(f"{wdl_path} has no workflow")
        return doc.workflow
    for t in doc.tasks:
        if t.name == task:
            return t
    raise ValueError(f"{wdl_path} has no task {task!r}; it has {[t.name for t in doc.tasks]}")


def resource_inputs(target, given, min_cores=None, min_memory_gb=None):
    """Small test-sized values for the resource inputs that `target` declares.

    target: WDL.Task or WDL.Workflow. For a workflow this includes the inputs of its calls
            that the workflow leaves unset, such as `applyBqsr.memory_gb`.
    given: the inputs the test passes; these are never overridden.
    min_cores, min_memory_gb: per-test floors, for a tool that can't run at the usual test size.

    Sizes come from $WDL_TEST_CORES (2) and $WDL_TEST_MEMORY_GB (4). A test never gets more
    than the tool's own default unless a floor asks for it.
    """
    import WDL
    sizes = {
        "cores": (int(os.environ.get("WDL_TEST_CORES", 2)), min_cores),
        "memory_gb": (int(os.environ.get("WDL_TEST_MEMORY_GB", 4)), min_memory_gb),
    }
    if runner() == "cromwell":
        sizes["preemptible_tries"] = (0, None)  # a Spot preemption would look like a flaky test
    injected = {}
    for binding in target.available_inputs:
        name, decl = binding.name, binding.value
        if name in given or not isinstance(decl.type, WDL.Type.Int):
            continue
        for kind, (size, floor) in sizes.items():
            if name.rsplit(".", 1)[-1] not in RESOURCE_INPUTS[kind]:
                continue
            if isinstance(decl.expr, WDL.Expr.Int):
                size = min(size, decl.expr.value)
            injected[name] = max(size, floor or 0)
    return injected


def _realpaths(value):
    """Replace each existing absolute path in an output value with its real path.

    miniwdl returns symlinks in a new timestamped directory on every run. The files behind them
    keep the same path when a run comes from the call cache, so a test that feeds one tool's
    output to another can hit the cache too.
    """
    if isinstance(value, str) and value.startswith("/") and os.path.exists(value):
        return os.path.realpath(value)
    if isinstance(value, list):
        return [_realpaths(v) for v in value]
    if isinstance(value, dict):
        return {k: _realpaths(v) for k, v in value.items()}
    return value


def run_task(wdl, task, inputs, name=None, workflow=False, timeout=None,
             cpu_max=None, memory_max=None, extra_args=(), copy_input_files=False,
             min_cores=None, min_memory_gb=None, call_cache=True):
    """Run `task` from `wdl` with `inputs` and return {output_name: value}.

    wdl: tool name ("bgzip"), file name, or path. Bare names resolve under
         definitions/tools/.
    task: task to run. Ignored when workflow=True, in which case the WDL's
          workflow is run.
    inputs: dict of input name -> value. ${TEST_INPUTS} and ${FIXTURES} are expanded.
    name: run-dir label (default: the task name). Runs land in
          tmp/wdl_runs/<name>/<timestamp>_.../
    min_cores, min_memory_gb: floors for the injected resource inputs.
    call_cache: set to False when the test reads the run's logs, which a cached run lacks.
    cpu_max, memory_max, extra_args, copy_input_files: miniwdl only.
    Raises TaskFailed with the log tail on any failure or timeout.
    """
    wdl_path = Path(wdl)
    if not wdl_path.suffix:
        wdl_path = TOOLS_DIR / f"{wdl}.wdl"
    elif not wdl_path.is_absolute() and not wdl_path.exists():
        wdl_path = TOOLS_DIR / wdl_path
    if not wdl_path.exists():
        raise FileNotFoundError(wdl_path)
    target = load_target(wdl_path, task, workflow)

    label = name or task or wdl_path.stem
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)
    base = RUNS_DIR / label
    base.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    run_dir = base / f"{stamp}_{os.getpid()}_{time.time_ns() % 100000}"
    run_dir.mkdir()

    prefix = target.name + "."
    inputs = {k[len(prefix):] if k.startswith(prefix) else k: v
              for k, v in resolve_placeholders(inputs).items()}
    inputs.update(resource_inputs(target, inputs, min_cores, min_memory_gb))

    if runner() == "cromwell":
        from cromwell_backend import run_cromwell
        result = run_cromwell(wdl_path, target, inputs, label, run_dir, timeout)
    else:
        result = _run_miniwdl(wdl_path, None if workflow else task, inputs, label, run_dir, timeout,
                              cpu_max, memory_max, extra_args, copy_input_files, call_cache)
    result["_run_dir"] = str(run_dir)
    return result


def _run_miniwdl(wdl_path, task, inputs, label, run_dir, timeout, cpu_max, memory_max,
                 extra_args, copy_input_files, call_cache):
    inputs_json = run_dir / "inputs.json"
    inputs_json.write_text(json.dumps(inputs, indent=2))
    out_json = run_dir / "outputs.json"

    cmd = [_find_miniwdl(), "run", str(wdl_path), "-i", str(inputs_json),
           "-d", str(run_dir), "-o", str(out_json), "--verbose"]
    if task:
        cmd += ["--task", task]
    if copy_input_files:
        cmd.append("--copy-input-files")
    cmd += list(extra_args)

    # A runtime request above the maximum is rounded down to it; 0 means what this host has.
    env = dict(os.environ)
    cpu_max = cpu_max or os.environ.get("WDL_CPU_MAX")
    memory_max = memory_max or os.environ.get("WDL_MEMORY_MAX")
    if cpu_max:
        env["MINIWDL__TASK_RUNTIME__CPU_MAX"] = str(cpu_max)
    if memory_max:
        env["MINIWDL__TASK_RUNTIME__MEMORY_MAX"] = str(memory_max)
    env.setdefault("MINIWDL__TASK_RUNTIME__CPU_MAX", "0")
    env.setdefault("MINIWDL__TASK_RUNTIME__MEMORY_MAX", "0")
    env.setdefault("MINIWDL__SCHEDULER__TASK_CONCURRENCY", "1")
    env.setdefault("MINIWDL__FILE_IO__ALLOW_ANY_INPUT", "true")
    # Cromwell exports TMPDIR to every task and miniwdl does not; varscan_germline relies on it.
    env.setdefault("MINIWDL__TASK_RUNTIME__ENV", json.dumps({"TMPDIR": "/tmp"}))
    # The cache lives beside the runs because its entries point at files in them.
    use_cache = call_cache and os.environ.get("WDL_CALL_CACHE", "1") != "0"
    env["MINIWDL__CALL_CACHE__GET"] = env["MINIWDL__CALL_CACHE__PUT"] = str(use_cache).lower()
    env.setdefault("MINIWDL__CALL_CACHE__DIR", str(RUNS_DIR / ".call_cache"))

    timeout = timeout or int(os.environ.get("WDL_TASK_TIMEOUT", 900))
    try:
        proc = subprocess.run(cmd, cwd=run_dir, env=env, capture_output=True,
                              text=True, timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        tail = (exc.stderr or b"")[-4000:] if isinstance(exc.stderr, bytes) else (exc.stderr or "")[-4000:]
        raise TaskFailed(f"{label}: timed out after {timeout}s in {run_dir}\n{tail}\n{_failure_details(run_dir)}",
                         run_dir=run_dir) from None

    if proc.returncode != 0:
        stderr_tail = "\n".join(proc.stderr.splitlines()[-40:])
        raise TaskFailed(
            f"{label}: miniwdl exited {proc.returncode} (run dir {run_dir})\n"
            f"{stderr_tail}\n{_failure_details(run_dir)}",
            run_dir=run_dir, stderr_tail=stderr_tail)

    data = json.loads(out_json.read_text())
    outputs = data.get("outputs", data)
    # Strip the "<task>." / "<workflow>." prefix from output keys.
    return {k.split(".", 1)[1] if "." in k else k: _realpaths(v) for k, v in outputs.items()}
