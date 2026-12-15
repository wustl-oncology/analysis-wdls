#!/usr/bin/env python3
"""Export declared Cromwell outputs without executing workflow tasks."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import sys


def validate_calls(metadata):
    for name, attempts in metadata.get("calls", {}).items():
        # Earlier failed attempts are allowed only if that shard later succeeded.
        shards = {}
        for attempt in attempts:
            key = attempt.get("shardIndex", -1)
            if key not in shards or attempt.get("attempt", 1) >= shards[key].get("attempt", 1):
                shards[key] = attempt
        for attempt in shards.values():
            if attempt.get("executionStatus") != "Done":
                raise ValueError("Incomplete call: " + name)
            if attempt.get("returnCode") not in (None, 0):
                raise ValueError("Nonzero return code: " + name)
            if attempt.get("subWorkflowMetadata"):
                validate_calls(attempt["subWorkflowMetadata"])


def make_plan(metadata, destination):
    if metadata.get("status") != "Succeeded":
        failures = metadata.get("failures", [])
        if metadata.get("status") != "Failed" or not failures:
            raise ValueError("Expected completed workflow metadata")
        if any(not f.get("message", "").startswith(
                "Cannot copy output files to given final_workflow_outputs_dir") for f in failures):
            raise ValueError("Failure is not limited to final output export")
    validate_calls(metadata)
    root = Path(metadata["workflowRoot"])
    if not root.is_absolute() or root.name != metadata["id"]:
        raise ValueError("Invalid workflowRoot/id")
    if destination == root or root in destination.parents:
        raise ValueError("Destination must be outside the source workflow")
    sources = {}

    def remap(value):
        if isinstance(value, dict):
            return {key: remap(item) for key, item in value.items()}
        if isinstance(value, list):
            return [remap(item) for item in value]
        if not isinstance(value, str) or not value.startswith("/"):
            return value
        source = Path(value)
        if ".." in source.parts or not source.is_relative_to(root):
            raise ValueError("Output path is outside workflowRoot: " + value)
        # Preserve the workflow ID and complete nested call/shard/attempt path.
        target = destination / source.relative_to(root.parent.parent)
        sources[source] = target
        return str(target)

    outputs = metadata.get("outputs")
    if not outputs:
        raise ValueError("Metadata has no declared workflow outputs")
    mapped = remap(outputs)
    if not sources:
        raise ValueError("No file outputs found")
    if len(set(sources.values())) != len(sources):
        raise ValueError("Export plan contains a destination collision")
    return sources, mapped


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def export(metadata_path, destination, check=False):
    metadata_bytes = metadata_path.read_bytes()
    metadata = json.loads(metadata_bytes)
    sources, outputs = make_plan(metadata, destination)
    sizes = {}
    for source in sources:
        if not source.is_file():
            raise FileNotFoundError("Missing retained output: " + str(source))
        with source.open("rb") as stream:
            stream.read(1)
        sizes[source] = source.stat().st_size
    total = sum(sizes.values())
    if destination.exists():
        raise FileExistsError("Refusing to overwrite: " + str(destination))
    parent = destination.parent
    while not parent.exists():
        parent = parent.parent
    free = shutil.disk_usage(parent).free
    print(f"Declared file paths: {len(sources)}; copy bytes: {total:,}; free bytes: {free:,}", flush=True)
    if free < total:
        raise OSError("Insufficient free space for complete export")
    if check:
        print("Export preflight passed; no files written and no workflow tasks run.")
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.mkdir()
    manifest = []
    with (destination / "export_manifest.jsonl").open("x") as audit:
        for index, (source, target) in enumerate(sorted(sources.items()), 1):
            print(f"[{index}/{len(sources)}] {source.name} ({sizes[source]:,} bytes)", flush=True)
            before = source.stat()
            target.parent.mkdir(parents=True, exist_ok=True)
            digest = hashlib.sha256()
            with source.open("rb") as reader, target.open("xb") as writer:
                for block in iter(lambda: reader.read(8 * 1024 * 1024), b""):
                    writer.write(block)
                    digest.update(block)
            after = source.stat()
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise RuntimeError("Source changed while copying: " + str(source))
            if target.stat().st_size != before.st_size or sha256(target) != digest.hexdigest():
                raise RuntimeError("Copied file verification failed: " + str(target))
            entry = {"source": str(source), "destination": str(target),
                     "bytes": before.st_size, "sha256": digest.hexdigest()}
            audit.write(json.dumps(entry) + "\n")
            audit.flush()
            manifest.append(entry)
    (destination / "outputs.json").write_text(json.dumps(outputs, indent=2) + "\n")
    summary = {"export_status": "Succeeded", "workflow_id": metadata["id"],
               "original_workflow_status": metadata["status"],
               "metadata_source": str(metadata_path),
               "metadata_sha256": hashlib.sha256(metadata_bytes).hexdigest(),
               "files_verified": len(manifest), "bytes_copied": total,
               "finished_utc": datetime.now(timezone.utc).isoformat(),
               "workflow_tasks_executed": 0}
    (destination / "export_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Export succeeded: " + str(destination), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    try:
        export(args.metadata.absolute(), args.destination.absolute(), args.check)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        print("Export failed: " + str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
