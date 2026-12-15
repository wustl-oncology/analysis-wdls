# Cromwell output export

Set `use_relative_output_paths` to `false` in the options JSON passed with
`java -jar cromwell.jar run ... -o options.json`. Combine
[the example](../example_data/cromwell.output_options.json) with your existing
options and set `final_workflow_outputs_dir` to a fresh destination.

This preserves workflow, task, shard and attempt directories. Setting it to
`true` removes task directories and can collide on repeated filenames such as
`annotated.expression.vcf.gz` or pVACview R scripts. WDL output names alone do
not namespace copied files. See [Cromwell's options documentation](https://cromwell.readthedocs.io/en/stable/wf_options/Overview/).

## Recover completed outputs

If every task completed and only final copying failed, retain scratch and use:

```bash
python3 scripts/export_completed_outputs.py \
  --metadata /path/to/metadata.json \
  --destination /path/to/new/immuno_outputs --check

python3 scripts/export_completed_outputs.py \
  --metadata /path/to/metadata.json \
  --destination /path/to/new/immuno_outputs
```

Requires Python 3.9 or later. This copies all declared local file outputs,
including large BAM/CRAM files, so preflight checks source readability and
destination free space. Nested objects and arrays are supported; repeated
references to the same path are copied once. Distinct paths remain separate.
Only succeeded workflows or export-only failures with completed calls are
accepted. No workflow tasks, Docker rebuild or predictions are needed.

The new directory contains:

- `outputs.json`: original output keys/objects with copied file paths.
- `export_manifest.jsonl`: source, destination, size and SHA-256 for each copy.
- `export_summary.json`: written only after all destination hashes verify.

An existing destination is never overwritten. Originals, frozen snapshots and
metadata are not modified. The original Cromwell status remains `Failed`;
`export_status: Succeeded` separately records successful recovery. Incomplete
exports have no success summary; use a fresh destination for another attempt.
