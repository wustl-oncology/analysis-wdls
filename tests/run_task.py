"""Run one WDL task (or workflow) with miniwdl and return its outputs.

Usage from a test:

    from run_task import run_task
    out = run_task("samtools_flagstat", "samtoolsFlagstat",
                   {"bam": "${TEST_INPUTS}/bam/tumor_small.bam", ...})
    out["flagstats"]  # absolute path to the output file

Every task's runtime memory and cpu are clamped through miniwdl's
MINIWDL__TASK_RUNTIME__{CPU,MEMORY}_MAX settings, so tasks that ask for 48 GB
still schedule on a small Docker Desktop VM.
"""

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
RUNS_DIR = Path(os.environ.get("WDL_RUNS_DIR", REPO / "tmp" / "wdl_runs"))
INPUT_TEMPLATES = Path(__file__).resolve().parent / "tools" / "inputs"
FIXTURES = Path(__file__).resolve().parent / "tools" / "fixtures"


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


def run_task(wdl, task, inputs, name=None, workflow=False, timeout=None,
             cpu_max=None, memory_max=None, extra_args=(), copy_input_files=False):
    """Run `task` from `wdl` with `inputs` and return {output_name: value}.

    wdl: tool name ("bgzip"), file name, or path. Bare names resolve under
         definitions/tools/.
    task: task name to pass to --task. Ignored when workflow=True, in which
          case the WDL's workflow is run.
    inputs: dict of input name -> value. ${TEST_INPUTS} and ${FIXTURES} are expanded.
    name: run-dir label (default: the task name). Runs land in
          tmp/wdl_runs/<name>/<timestamp>_.../
    Raises TaskFailed with the log tail on any failure or timeout.
    """
    wdl_path = Path(wdl)
    if not wdl_path.suffix:
        wdl_path = TOOLS_DIR / f"{wdl}.wdl"
    elif not wdl_path.is_absolute() and not wdl_path.exists():
        wdl_path = TOOLS_DIR / wdl_path
    if not wdl_path.exists():
        raise FileNotFoundError(wdl_path)

    label = name or task or wdl_path.stem
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)
    base = RUNS_DIR / label
    base.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    run_dir = base / f"{stamp}_{os.getpid()}_{time.time_ns() % 100000}"
    run_dir.mkdir()

    inputs = resolve_placeholders(inputs)
    inputs_json = run_dir / "inputs.json"
    inputs_json.write_text(json.dumps(inputs, indent=2))
    out_json = run_dir / "outputs.json"

    cmd = [_find_miniwdl(), "run", str(wdl_path), "-i", str(inputs_json),
           "-d", str(run_dir / "."), "-o", str(out_json), "--verbose"]
    if not workflow and task:
        cmd += ["--task", task]
    if copy_input_files:
        cmd.append("--copy-input-files")
    cmd += list(extra_args)

    env = dict(os.environ)
    env.setdefault("MINIWDL__TASK_RUNTIME__CPU_MAX", str(cpu_max or os.environ.get("WDL_CPU_MAX", 4)))
    env.setdefault("MINIWDL__TASK_RUNTIME__MEMORY_MAX", str(memory_max or os.environ.get("WDL_MEMORY_MAX", "3G")))
    env.setdefault("MINIWDL__SCHEDULER__TASK_CONCURRENCY", "1")
    env.setdefault("MINIWDL__FILE_IO__ALLOW_ANY_INPUT", "true")
    if cpu_max:
        env["MINIWDL__TASK_RUNTIME__CPU_MAX"] = str(cpu_max)
    if memory_max:
        env["MINIWDL__TASK_RUNTIME__MEMORY_MAX"] = str(memory_max)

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
    result = {k.split(".", 1)[1] if "." in k else k: v for k, v in outputs.items()}
    result["_run_dir"] = str(run_dir)
    return result
