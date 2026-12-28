"""The Cromwell runner behind run_task(), for `pytest --runner=cromwell`.

Cromwell runs only workflows, so each task is wrapped in a generated one-call workflow that
passes the test's inputs and returns every task output. Submissions go to a Cromwell server over
its REST API. The server is either $CROMWELL_URL, or one that conftest.py starts for the pytest
session and stops at the end.

With $WDL_GCS_ROOT set, tasks run on Google Cloud Batch (tests/cromwell/gcpbatch.conf). Test data
is read from that bucket and outputs are downloaded, so tests see local paths either way.
Without it, tasks run in local Docker (tests/cromwell/local.conf).

Copy the test data to the bucket before the first run, and again whenever it changes:

    python tests/cromwell_backend.py sync

Google access uses the google-cloud-storage package and application-default credentials.
"""

import base64
import hashlib
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import requests

from run_task import (FIXTURES, REPO, RUNS_DIR, TEST_INPUTS, TaskFailed, _failure_details, load_wdl)

CONF_DIR = Path(__file__).resolve().parent / "cromwell"
API = "/api/workflows/v1"
SYNC_MARKER = "_SYNC_COMPLETE"
NOT_FOUND_GRACE = 120  # seconds


# ---------------------------------------------------------------- Google Cloud Storage

def gcs_root():
    """gs://bucket/prefix without a trailing slash, or None to use local Docker."""
    root = os.environ.get("WDL_GCS_ROOT", "").rstrip("/")
    if root and not root.startswith("gs://"):
        raise RuntimeError(f"WDL_GCS_ROOT must start with gs://, not {root!r}")
    if "_" in root.removeprefix("gs://").partition("/")[0]:
        # Tasks with localization_optional pass gs:// paths to GATK, which parses them as Java URIs.
        raise RuntimeError(f"WDL_GCS_ROOT={root}: use a bucket without underscores in its name, "
                           "as GATK 4.1 can't read gs:// paths in one that has them")
    return root or None


_client = None


def _blob(uri):
    global _client
    if _client is None:
        try:
            from google.cloud import storage
        except ImportError as exc:
            raise RuntimeError("the Cromwell runner needs `pip install google-cloud-storage` "
                               "when WDL_GCS_ROOT is set") from exc
        _client = storage.Client(project=os.environ.get("WDL_GCP_PROJECT"))
    bucket, _, key = uri[len("gs://"):].partition("/")
    return _client.bucket(bucket).blob(key)


def _data_files(base):
    return sorted(p for p in base.rglob("*") if p.is_file() and p.name != ".DS_Store")


def data_prefixes():
    """{local directory: gs:// prefix} for the shared test data.

    Each prefix holds a hash of the data, so changing it never alters files another run is using.
    """
    inputs_hash = hashlib.sha256((TEST_INPUTS / "manifest.json").read_bytes()).hexdigest()[:12]
    fixtures = hashlib.sha256()
    for p in _data_files(FIXTURES):
        fixtures.update(p.relative_to(FIXTURES).as_posix().encode() + b"\0" + p.read_bytes())
    return {TEST_INPUTS: f"{gcs_root()}/test_inputs/{inputs_hash}",
            FIXTURES: f"{gcs_root()}/fixtures/{fixtures.hexdigest()[:12]}"}


def _changed_inputs(checksums):
    """Files in test_inputs/manifest.json that are missing or changed on disk.

    Compares sizes, and with checksums=True the contents too (a few seconds).
    """
    changed = []
    for name, meta in json.loads((TEST_INPUTS / "manifest.json").read_text()).items():
        p = TEST_INPUTS / name
        if (not p.is_file() or p.stat().st_size != meta["bytes"]
                or (checksums and hashlib.sha256(p.read_bytes()).hexdigest() != meta["sha256"])):
            changed.append(name)
    return changed


def _check_inputs(checksums):
    changed = _changed_inputs(checksums)
    if changed:
        raise RuntimeError(f"files in {TEST_INPUTS} don't match its manifest.json: {', '.join(changed[:5])}"
                           f"{' ...' if len(changed) > 5 else ''}")


def sync():
    """Upload test_inputs/ and the fixtures to WDL_GCS_ROOT, skipping files already there."""
    if not gcs_root():
        sys.exit("set WDL_GCS_ROOT=gs://bucket/prefix first")
    _check_inputs(checksums=True)
    for base, prefix in data_prefixes().items():
        files = _data_files(base)
        print(f"{base} -> {prefix} ({len(files)} files)")
        for p in files:
            blob = _blob(f"{prefix}/{p.relative_to(base).as_posix()}")
            if blob.exists():
                blob.reload()
                if blob.md5_hash == base64.b64encode(hashlib.md5(p.read_bytes()).digest()).decode():
                    continue
            print(f"  {p.relative_to(base)}")
            blob.upload_from_filename(str(p))
        _blob(f"{prefix}/{SYNC_MARKER}").upload_from_string("")
    print("done")


def check_synced():
    """Raise RuntimeError unless the bucket has the test data that is on disk."""
    _check_inputs(checksums=False)
    for base, prefix in data_prefixes().items():
        if not _blob(f"{prefix}/{SYNC_MARKER}").exists():
            raise RuntimeError(f"{base} is not in the bucket at {prefix}; "
                               "run `python tests/cromwell_backend.py sync`")


_prefixes = None
_uploaded = {}    # (local path, mtime, size) -> gs:// URI
_downloaded = {}  # local copy of a task output -> the gs:// URI it came from


def _to_gcs(path):
    """The gs:// URI for a local input file, uploading it if it isn't in the bucket.

    Files that share a local directory share a gs:// directory, because Cromwell localizes by
    directory and tools expect an index beside its BAM, VCF or FASTA.
    """
    global _prefixes
    if path.startswith("gs://"):
        return path
    if path in _downloaded:
        return _downloaded[path]
    # Resolve symlinks in the directory only: a link with another name must keep that name.
    p = Path(path)
    p = p.parent.resolve() / p.name
    _prefixes = _prefixes or data_prefixes()
    for base, prefix in _prefixes.items():
        if p.is_relative_to(base.resolve()):
            return f"{prefix}/{p.relative_to(base.resolve()).as_posix()}"
    stat = p.stat()
    key = (path, stat.st_mtime_ns, stat.st_size)
    if key not in _uploaded:
        parent = hashlib.sha256(str(p.parent).encode()).hexdigest()[:12]
        session = os.environ.get("WDL_TEST_SESSION", str(os.getpid()))
        uri = f"{gcs_root()}/uploads/{session}/{parent}/{p.name}"
        _blob(uri).upload_from_filename(path)
        _uploaded[key] = uri
    return _uploaded[key]


def _download(uri, out_dir, workflow_id):
    """Copy a task output to out_dir and return the local path.

    Files that were side by side stay side by side. An output from outside the workflow's run
    directory is an input that was passed through; those get a directory for each gs:// directory.
    """
    parent, _, name = uri.rpartition("/")
    _, in_run_dir, below = parent.partition(f"/{workflow_id}/")
    local = out_dir / (below if in_run_dir else hashlib.sha256(parent.encode()).hexdigest()[:12]) / name
    if not local.exists():
        local.parent.mkdir(parents=True, exist_ok=True)
        part = local.with_name(local.name + ".part")
        _blob(uri).download_to_filename(str(part))
        part.rename(local)
    _downloaded[str(local)] = uri
    return str(local)


def _map_strings(value, fn):
    if isinstance(value, str):
        return fn(value)
    if isinstance(value, list):
        return [_map_strings(v, fn) for v in value]
    if isinstance(value, dict):
        return {k: _map_strings(v, fn) for k, v in value.items()}
    return value


def _map_files(value, wdl_type, fn):
    """Apply fn to every File in a JSON input value of the given WDL type."""
    import WDL
    if value is None:
        return None
    if isinstance(wdl_type, WDL.Type.File):
        return fn(value)
    if isinstance(wdl_type, WDL.Type.Array):
        return [_map_files(v, wdl_type.item_type, fn) for v in value]
    if isinstance(wdl_type, WDL.Type.Map):
        return {k: _map_files(v, wdl_type.item_type[1], fn) for k, v in value.items()}
    if isinstance(wdl_type, WDL.Type.StructInstance):
        return {k: _map_files(v, wdl_type.members[k], fn) for k, v in value.items()}
    return value


# ---------------------------------------------------------------- wrapper workflow

def wrapper_wdl(wdl_path, task, inputs):
    """A workflow that calls `task` with the given inputs and returns all of its outputs.

    Names get an in_/out_ prefix, because a task may use one name for an input and an output.
    """
    types = {b.name: b.value.type for b in task.available_inputs}
    unknown = sorted(set(inputs) - set(types))
    if unknown:
        raise TaskFailed(f"{task.name} has no input named {', '.join(unknown)}")
    lines = ["version 1.0", "", f'import "{wdl_path.relative_to(REPO)}" as tool', "",
             "workflow wrapper {", "  input {"]
    lines += [f"    {types[k]} in_{k}" for k in inputs]
    lines += ["  }", f"  call tool.{task.name} as run {{", "    input:"]
    lines.append(",\n".join(f"    {k} = in_{k}" for k in inputs))
    lines += ["  }", "  output {"]
    lines += [f"    {o.type} out_{o.name} = run.{o.name}" for o in task.outputs]
    lines += ["  }", "}", ""]
    return "\n".join(lines)


def _write_imports_zip(wdl_path, zip_path):
    """Zip a WDL file and everything it imports, at their paths within the repository."""
    paths = set()

    def visit(doc):
        paths.add(Path(doc.pos.abspath))
        for imported in doc.imports:
            visit(imported.doc)

    visit(load_wdl(wdl_path))
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(paths):
            zf.write(p, p.relative_to(REPO))


# ---------------------------------------------------------------- running

def _request(method, url, retry=True, **kwargs):
    """An HTTP request that rides out a busy server: 16 test workers share one Cromwell.

    Use retry=False to submit a workflow. After any error, even a 503, Cromwell may have accepted
    it, and a second try would run it twice.
    """
    for attempt in range(5 if retry else 1):
        try:
            resp = requests.request(method, url, timeout=120, **kwargs)
            if resp.status_code < 500:
                return resp
            error = f"HTTP {resp.status_code}: {resp.text[:500]}"
        except (requests.ConnectionError, requests.Timeout) as exc:
            error = str(exc)
        if retry:
            time.sleep(2 ** attempt)
    raise TaskFailed(f"Cromwell request {method} {url} failed: {error}")


def _get_json(url, **kwargs):
    resp = _request("GET", url, **kwargs)
    if resp.status_code != 200:
        raise TaskFailed(f"Cromwell request GET {url} failed: HTTP {resp.status_code}: {resp.text[:500]}")
    return resp.json()


def _wait(url, timeout):
    """Wait for a workflow to end and return its status, or None if the timeout comes first."""
    start = last_seen = time.monotonic()
    while time.monotonic() - start < timeout:
        time.sleep(10 if gcs_root() else 2)
        resp = _request("GET", url + "/status")
        if resp.status_code == 200:
            last_seen = time.monotonic()
            if resp.json()["status"] in ("Succeeded", "Failed", "Aborted"):
                return resp.json()["status"]
        # A new workflow is a 404 until the server has stored it.
        elif resp.status_code != 404 or time.monotonic() - last_seen > NOT_FOUND_GRACE:
            raise TaskFailed(f"Cromwell request GET {url}/status failed: "
                             f"HTTP {resp.status_code}: {resp.text[:500]}")
    return None


def _save_logs(metadata, run_dir):
    """Copy each call's stdout and stderr to run_dir/logs, named the way miniwdl names them.

    When a call was retried, the earlier attempts get -attempt1, -attempt2, ... after the name.
    """
    for call, shards in metadata.get("calls", {}).items():
        last = {}
        for shard in shards:
            index = shard.get("shardIndex", -1)
            last[index] = max(last.get(index, 1), shard.get("attempt", 1))
        for shard in shards:
            index, attempt = shard.get("shardIndex", -1), shard.get("attempt", 1)
            name = call if index < 0 else f"{call}-{index}"
            log_dir = run_dir / "logs" / (name if attempt == last[index] else f"{name}-attempt{attempt}")
            log_dir.mkdir(parents=True, exist_ok=True)
            for stream in ("stdout", "stderr"):
                src, dst = shard.get(stream), log_dir / f"{stream}.txt"
                if not src:
                    continue
                try:
                    if src.startswith("gs://"):
                        _blob(src).download_to_filename(str(dst))
                    else:
                        shutil.copyfile(src, dst)
                except Exception as exc:  # a task that never started has no logs
                    dst.unlink(missing_ok=True)
                    (log_dir / f"{stream}.missing").write_text(f"{src}\n{exc}\n")


def _failure_messages(failures):
    for failure in failures or []:
        yield failure.get("message", "")
        yield from _failure_messages(failure.get("causedBy"))


def run_cromwell(wdl_path, target, inputs, label, run_dir, timeout=None):
    """Run a WDL.Task or WDL.Workflow on the Cromwell server; see run_task()."""
    import WDL
    server = os.environ.get("CROMWELL_URL", "").rstrip("/")
    if not server:
        raise RuntimeError("no Cromwell server: use `pytest --runner=cromwell`, or set CROMWELL_URL")
    # Batch jobs spend minutes on queueing and VM startup, so a test's own timeout, which is
    # meant for miniwdl, can only raise this.
    timeout = max(timeout or 0, int(os.environ.get("WDL_CROMWELL_TIMEOUT", 3600)))

    if gcs_root():
        types = {b.name: b.value.type for b in target.available_inputs}
        inputs = {k: _map_files(v, types[k], _to_gcs) if k in types else v for k, v in inputs.items()}

    if isinstance(target, WDL.Workflow):
        if load_wdl(wdl_path).imports:
            raise NotImplementedError(f"{wdl_path}: workflow=True with imports isn't supported on Cromwell")
        source, workflow_name, in_prefix, out_prefix = wdl_path.read_text(), target.name, "", ""
    else:
        source = wrapper_wdl(wdl_path, target, inputs)
        workflow_name, in_prefix, out_prefix = "wrapper", "in_", "out_"
    inputs_text = json.dumps({f"{workflow_name}.{in_prefix}{k}": v for k, v in inputs.items()}, indent=2)
    (run_dir / "workflow.wdl").write_text(source)
    (run_dir / "inputs.json").write_text(inputs_text)
    _write_imports_zip(wdl_path, run_dir / "imports.zip")

    files = {
        "workflowSource": ("workflow.wdl", source),
        "workflowInputs": ("inputs.json", inputs_text),
        "workflowDependencies": ("imports.zip", (run_dir / "imports.zip").read_bytes()),
    }
    if os.environ.get("CROMWELL_OPTIONS"):
        files["workflowOptions"] = ("options.json", Path(os.environ["CROMWELL_OPTIONS"]).read_text())
    resp = _request("POST", server + API, retry=False, files=files,
                    data={"workflowType": "WDL", "workflowTypeVersion": "1.0"})
    if resp.status_code != 201:
        raise TaskFailed(f"{label}: Cromwell refused the workflow (HTTP {resp.status_code}): "
                         f"{resp.text[:2000]}", run_dir=run_dir)
    workflow_id = resp.json()["id"]
    url = f"{server}{API}/{workflow_id}"
    (run_dir / "cromwell_id.txt").write_text(workflow_id + "\n")

    status = _wait(url, timeout)
    if status is None:
        _request("POST", url + "/abort")
        raise TaskFailed(f"{label}: timed out after {timeout}s; aborted {url} (run dir {run_dir})",
                         run_dir=run_dir)

    metadata = _get_json(url + "/metadata", params={"expandSubWorkflows": "false"})
    (run_dir / "metadata.json").write_text(json.dumps(metadata, indent=2))
    _save_logs(metadata, run_dir)
    if status != "Succeeded":
        messages = "\n".join(dict.fromkeys(_failure_messages(metadata.get("failures"))))
        raise TaskFailed(f"{label}: Cromwell workflow {status} (run dir {run_dir})\n"
                         f"{messages[:4000]}\n{_failure_details(run_dir)}",
                         run_dir=run_dir, stderr_tail=messages)

    def fetch(value):
        return _download(value, run_dir / "out", workflow_id) if value.startswith("gs://") else value

    outputs = _get_json(url + "/outputs")["outputs"]
    skip = len(workflow_name) + 1 + len(out_prefix)
    return {k[skip:]: _map_strings(v, fetch) for k, v in outputs.items()}


# ---------------------------------------------------------------- server

def _find_jar():
    jar = os.environ.get("CROMWELL_JAR")
    if jar:
        if not Path(jar).is_file():
            raise RuntimeError(f"CROMWELL_JAR={jar} does not exist")
        return jar
    jars = sorted((REPO / "tmp" / "cromwell").glob("cromwell-*.jar"),
                  key=lambda p: [int(n) for n in re.findall(r"\d+", p.stem)])
    if not jars:
        raise RuntimeError("no Cromwell jar: set CROMWELL_JAR, or put cromwell-<version>.jar in tmp/cromwell/ "
                           "(https://github.com/broadinstitute/cromwell/releases)")
    return str(jars[-1])


def start_server(timeout=180):
    """Start a Cromwell server on a free port. Returns (process, url)."""
    if gcs_root() and not os.environ.get("WDL_GCP_PROJECT"):
        raise RuntimeError("set WDL_GCP_PROJECT along with WDL_GCS_ROOT")
    conf = os.environ.get("CROMWELL_CONF") or CONF_DIR / ("gcpbatch.conf" if gcs_root() else "local.conf")
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    server_dir = RUNS_DIR / "cromwell_server" / f"{time.strftime('%Y%m%d_%H%M%S')}_{os.getpid()}"
    server_dir.mkdir(parents=True)
    log_path = server_dir / "server.log"
    env = dict(os.environ)
    env.setdefault("WDL_CROMWELL_LOCAL_ROOT", str(server_dir / "cromwell-executions"))
    with open(log_path, "w") as log:
        proc = subprocess.Popen(
            [os.environ.get("CROMWELL_JAVA", "java"), f"-Xmx{os.environ.get('CROMWELL_HEAP', '2g')}",
             f"-Dconfig.file={conf}", f"-Dwebservice.port={port}", "-jar", _find_jar(), "server"],
            cwd=server_dir, env=env, stdout=log, stderr=subprocess.STDOUT,
            start_new_session=True)  # Ctrl-C goes to pytest, which then stops the server itself
    url = f"http://127.0.0.1:{port}"
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline and proc.poll() is None:
        try:
            if requests.get(url + "/engine/v1/version", timeout=5).status_code == 200:
                return proc, url
        except requests.RequestException:
            pass
        time.sleep(1)
    stop_server(proc)
    tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-30:])
    raise RuntimeError(f"Cromwell did not start; see {log_path}\n{tail}")


def stop_server(proc, timeout=120):
    """Stop a server from start_server(). It aborts any running jobs on the way out."""
    if proc.poll() is None:
        proc.send_signal(signal.SIGTERM)
        try:
            proc.wait(timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait()


if __name__ == "__main__":
    if sys.argv[1:] != ["sync"]:
        sys.exit(__doc__)
    sync()
