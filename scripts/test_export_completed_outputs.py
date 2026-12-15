"""Local tests for collision-free, copy-only output recovery."""

import contextlib
import copy
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from export_completed_outputs import export, make_plan


class ExportTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name)
        self.root = self.base / "cromwell-executions/workflow/id"
        self.first = self.root / "call-first/execution/annotated.expression.vcf.gz"
        self.second = self.root / "call-second/execution/annotated.expression.vcf.gz"
        self.first.parent.mkdir(parents=True)
        self.second.parent.mkdir(parents=True)
        self.first.write_bytes(b"first distinct result\n")
        self.second.write_bytes(b"second distinct result\n")
        self.destination = self.base / "recovered"
        self.metadata = {
            "status": "Failed", "workflowRoot": str(self.root), "id": "id",
            "failures": [{"message": "Cannot copy output files to given final_workflow_outputs_dir as multiple files will be copied to the same path"}],
            "calls": {"workflow.first": [{"executionStatus": "Done", "returnCode": 0}]},
            "outputs": {"workflow.first": str(self.first),
                        "workflow.nested": {"orfanage": [str(self.second), str(self.first)]},
                        "workflow.empty": [], "workflow.count": 2,
                        "workflow.absent": None},
        }
        self.metadata_path = self.base / "metadata.json"

    def run_export(self, check=False):
        self.metadata_path.write_text(json.dumps(self.metadata))
        with contextlib.redirect_stdout(io.StringIO()):
            export(self.metadata_path, self.destination, check)

    def test_colliding_names_and_aliases_preserve_both_and_hashes(self):
        self.run_export()
        out = json.loads((self.destination / "outputs.json").read_text())
        first = Path(out["workflow.first"])
        second = Path(out["workflow.nested"]["orfanage"][0])
        self.assertNotEqual(first, second)
        self.assertEqual(str(first), out["workflow.nested"]["orfanage"][1])
        self.assertEqual(first.read_bytes(), self.first.read_bytes())
        self.assertEqual(second.read_bytes(), self.second.read_bytes())
        self.assertEqual(out["workflow.count"], 2)
        self.assertIsNone(out["workflow.absent"])
        entries = [json.loads(row) for row in (self.destination / "export_manifest.jsonl").read_text().splitlines()]
        self.assertEqual(len(entries), 2)
        for row in entries:
            self.assertEqual(hashlib.sha256(Path(row["destination"]).read_bytes()).hexdigest(), row["sha256"])
        self.assertEqual(json.loads((self.destination / "export_summary.json").read_text())["workflow_tasks_executed"], 0)

    def test_check_writes_nothing(self):
        self.run_export(check=True)
        self.assertFalse(self.destination.exists())

    def test_missing_source_does_not_create_destination(self):
        self.second.unlink()
        with self.assertRaises(FileNotFoundError):
            self.run_export()
        self.assertFalse(self.destination.exists())

    def test_existing_destination_refused(self):
        self.destination.mkdir()
        with self.assertRaises(FileExistsError):
            self.run_export()

    def test_real_analysis_failure_refused(self):
        self.metadata["failures"] = [{"message": "Task failed with return code 137"}]
        with self.assertRaises(ValueError):
            make_plan(self.metadata, self.destination)

    def test_running_or_failed_latest_call_refused(self):
        for state in ["Running", "Failed"]:
            self.metadata["calls"]["workflow.first"][0]["executionStatus"] = state
            with self.assertRaises(ValueError):
                make_plan(self.metadata, self.destination)

    def test_successful_retry_allowed(self):
        self.metadata["calls"]["workflow.first"] = [
            {"executionStatus": "Failed", "attempt": 1, "shardIndex": 0},
            {"executionStatus": "Done", "returnCode": 0, "attempt": 2, "shardIndex": 0}]
        make_plan(self.metadata, self.destination)

    def test_unrecovered_failed_shard_refused(self):
        self.metadata["calls"]["workflow.first"] = [
            {"executionStatus": "Failed", "attempt": 1, "shardIndex": 0},
            {"executionStatus": "Done", "returnCode": 0, "attempt": 2, "shardIndex": 1}]
        with self.assertRaises(ValueError):
            make_plan(self.metadata, self.destination)

    def test_nested_failure_refused(self):
        self.metadata["calls"]["workflow.first"][0]["subWorkflowMetadata"] = {
            "calls": {"child": [{"executionStatus": "Failed"}]}}
        with self.assertRaises(ValueError):
            make_plan(self.metadata, self.destination)

    def test_escape_and_source_destination_refused(self):
        escaped = copy.deepcopy(self.metadata)
        escaped["outputs"]["escape"] = str(self.root / "../other/file")
        with self.assertRaises(ValueError):
            make_plan(escaped, self.destination)
        with self.assertRaises(ValueError):
            make_plan(self.metadata, self.root / "recovered")


if __name__ == "__main__":
    unittest.main()
