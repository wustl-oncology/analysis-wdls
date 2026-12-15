# pVACnc

## Inputs and selection

Run `definitions/pvacnc.wdl` standalone, or enable the human immuno branch
with `enable_pvacnc: true`.

Required upstream inputs are the tumor RNA BAM, StringTie `-e` GTF,
expression-annotated VEP VCF, MHC alleles and matched genome, annotation and
peptide references. A phased VCF and its index are optional. A supplied phased
VCF must contain only the selected tumor sample; the integrated phasing
subworkflow already produces this format.

Both callers:

1. Retain `FILTER=PASS` ALT alleles from the source VCF.
2. Exclude alleles whose reference span overlaps any annotated reference CDS.
3. Project variants into predicted ORFs from both transcript branches.
4. Retain distinct no-`-e` protein-changing events; prefer successful `-e`
   events for identical WT/MT protein sequences of the same allele and strand.
5. Generate a derived main VCF and, when a phased VCF is supplied, an
   ORF-specific proximal VCF.
6. Run pVACseq with the matching VCF pair, then pVACview annotation.

Routing is independent between callers. An ORFanage hit does not suppress
a TransDecoder result.

Canonical pVACseq prediction reports are not required. The integrated human
workflow still obtains the expression-annotated VCF from the canonical
pVACseq subworkflow. Moving that annotation upstream is needed for independent
scheduling.

## ORF-specific proximal variants

Reference transcript IDs do not establish a shared protein coordinate system
with predicted ORFs. Each caller runs `pvacnc-prepare-proximal` on its main
VCF, mapping, predicted CDS models and the original phased VCF. TransDecoder
also supplies its matching CDS and peptide FASTAs.

Nearby substitutions are reannotated on the actual spliced CDS and strand.
Only supported proximal missense effects are emitted; synonymous, stop-changing,
indel, outside-CDS and invalid-model cases are audited. Original allele,
FILTER, genotype and phase information is preserved; no phase is inferred.
Main WT/MT protein annotations, biotypes, quality fields and expression values
are unchanged apart from explicit ORF Feature/HGVS prefixes and identical-valued
TX aliases when present. Parent transcript provenance stays in the mapping.

pVACseq receives each caller's corrected main/proximal VCFs. Viewer annotation,
Ribo matching and published mappings use that same caller's corrected mapping.
Without a phased VCF, the original prepared main VCF/mapping is used and no
proximal VCF is passed. Canonical pVACseq and upstream SR processing are unchanged.

## Containers

| Tool | Default image |
|---|---|
| ORFanage | `quay.io/biocontainers/orfanage:1.2.0--heaafb18_2` |
| TransDecoder | `quay.io/biocontainers/transdecoder:6.0.0--pl5321hdfd78af_0` |
| Preparation and pVACview annotation | `jinglunli/pvacnc:latest` |
| Ribo-seq support | `jinglunli/pvacnc:latest` |

Images can be overridden through workflow inputs. Publish `latest` alongside
each versioned image and record the resolved digest for reproducibility.

The preparation image is maintained outside this repository. It includes
Python, `bgzip`, `tabix` and the entry points:

- `pvacnc-prepare`
- `pvacnc-transdecoder-prepare`
- `pvacnc-prepare-proximal` (image `0.3.6`)
- `pvacnc-annotate-pvacview`
- `pvacnc-annotate-vep` (image `0.3.7`)

The wrappers use image-local executables rather than a host Conda environment.
Inputs pinned to an older preparation image must be updated to `0.3.7` or a
compatible `latest` build. Use `pvacnc.preparation_docker` for standalone runs
or `immuno.pvacnc_preparation_docker` in the human workflow. Existing sample
input files are not rewritten by this source update.

## ORF prediction and translation

ORFanage uses `BEST`. TransDecoder uses strand-specific prediction,
a configurable minimum ORF length (default 30 aa), partial and complete
ORFs, and multiple ORFs per transcript. No BLAST/Pfam retention evidence
is supplied.

Both callers translate frameshift alleles through the full spliced parent
transcript to the first new stop codon or transcript end. ORFanage checks
that reconstructed wild-type translation agrees with its CDS translation.

Candidate-specific model, projection and VCF-construction failures are
recorded in caller-specific skip tables. A lane with zero candidates skips
prediction and viewer annotation independently, while retaining preparation
and audit outputs.

## Annotation and expression

With-`-e` ORFs matched to a source VEP transcript retain its reference
transcript context and gene metadata, including MANE Select, Canonical and TSL.
They retain the source WDL/Kallisto `TX` and `GX` values.
With proximal annotation enabled, the Feature identifies the predicted ORF;
the original reference Feature is retained separately in the mapping.

No-`-e` rescue ORFs retain sample-specific identifiers and StringTie expression.
Unique coordinate-level VEP gene symbols are joined with `/`. Reference
transcript fields remain unset; full VEP contexts are retained in the mapping.

Synthetic translated ORFs use `BIOTYPE=protein_coding` for pVACseq
compatibility. The source reference biotype does not replace that field.
ORF provenance remains in the mapping; predicted-ORF consequences are not
ordinary reference-CDS VEP annotations.

In pVACview, no-`-e` MANE Select, Canonical and TSL fields remain empty.
`Transcript Pass` displays `de novo` and is exempt only from the
reference-transcript-quality tier check. Other tier criteria are unchanged.

### Original VEP annotation table

Both callers write `<sample>.Combined.all_epitopes.aggregated.vep_annotations.tsv`
beside the combined aggregated report. Columns are `Candidate ID`, `DNA variant`,
`StringTie mode`, `VEP gene`, `VEP transcript/feature`, `VEP biotype`,
`VEP consequence` and `Context relationship`. Each original VEP context gets
its own row; candidate counts must therefore use unique Candidate IDs, not rows.

The join uses the exact DNA allele and aggregated `Best Transcript` to select
its mapping. Contexts come from the original expression-annotated VEP VCF,
not the synthetic pVACnc CSQ. `StringTie mode` is `reference` or `de novo`.
Reference-mode parent-transcript matches are placed first and labeled
`Parent transcript match`; other annotations remain `Other reference context`.
Transcript version suffixes are ignored only for parent-ID comparison.
De novo candidates retain all contexts as `Reference context; no parent assignment`.
Missing gene values stay empty; a record without CSQ gets `No VEP context`.
Multi-ALT contexts are assigned to their ALT allele, not pooled across alleles.

This is a separate TSV, not a pVACview tier, filtering step, VEP rerun or new
viewer tab. Existing reports and reference/protein annotations are not replaced.
The integrated task already receives the original VCF; standalone viewer and
`pvacncResume` calls must supply `source_vcf` and `source_annotated_vcf`, respectively.
The task requires image `0.3.7` or later and includes the table in combined
outputs and the viewer archive. Standalone module outputs also expose
`orfanage_vep_annotations` and `transdecoder_vep_annotations` arrays.

## Outputs

Cromwell final copying must retain task paths: set `use_relative_output_paths`
to `false`. See [collision-safe export and copy-only recovery](output_export.md).

Integrated outputs are separated into `pvacnc/orfanage/` and
`pvacnc/transdecoder/`.

Standalone model outputs use matching branch folders:

```text
with_e_orfanage_outputs/<sample>.with_e.orfanage.gtf
no_e_orfanage_outputs/<sample>.no_e.orfanage.gtf
with_e_transdecoder_outputs/<sample>.with_e.transdecoder.genome.gff3
no_e_transdecoder_outputs/<sample>.no_e.transdecoder.genome.gff3
```

TransDecoder also exports cDNA, CDS, peptide, transcript-GFF3 and summary
files. Preparation files use `<sample>.orfanage.*` or
`<sample>.transdecoder.*`, including VCF/index, mapping, routing, effects,
noncanonical blocks, skip reports and audits.

Prediction reports are in caller-specific MHC-I, MHC-II and combined
directories. Standard pVACseq/pVACview filenames are retained within those
directories. Prediction logs use `orfanage_prediction_logs/` and
`transdecoder_prediction_logs/`.

Each caller also publishes its effective candidate count. With proximal
annotation enabled, preparation outputs include corrected indexed VCFs,
the corrected mapping, per-allele/ORF comparison audit, skipped annotations
and summary. Report arrays contain explicit TSV, JSON and R files; the
complete `pvacseq_predictions/` tree, including `www/` and logs, is in
`<sample>.<caller>.pvacview_bundle.tar.gz`. Extract it before opening the viewer.

This update does not change SR runtime memory defaults. The WDL graphs and
archive are checked locally; a fresh SR runtime with the new image remains
to be validated. The shared helper was regression-tested for both callers,
origins and strands on saved EO771 inputs.

## Optional Ribo-seq support

Enable `enable_pvacnc_riboseq_support` in human immuno or
`enable_riboseq_support` in the standalone workflow. Supply equal-length
BAM, BAM-index and sample-label arrays.

Each caller publishes:

- `*.riboseq_support_by_bam.tsv`
- `*.riboseq_allele_summary.tsv`
- `*.riboseq_candidate_summary.tsv`
- `*.riboseq_run_summary.tsv`
- `*.riboseq_orf_support_by_bam.tsv`
- `*.riboseq_orf_candidate_summary.tsv`

Evidence levels distinguish SNV ALT support (level 1), variant-coordinate
coverage (level 2), and aligned-base coverage in the same ORF's noncanonical
blocks (level 3). Level 3 requires matching BAM/ORF strand; there is no
P-site or frame check. Coordinate coverage is not proof of ORF translation.

Insertions use the VCF anchor. Deletions use any aligned-base overlap across
`POS` through `POS + len(REF) - 1`; full-span coverage is not required.
REF/ALT assessment applies only to SNVs.

Default MAPQ and base-quality thresholds are zero; secondary, supplementary,
QC-fail and duplicate reads are retained. Stricter filters are available as
WDL inputs. Ribo evidence does not change pVACseq filtering or pVACview tiers.

Build and test instructions:
[0.3.1](pvacnc_riboseq_031.md),
[0.3.2](pvacnc_riboseq_032.md),
[standalone 0.3.3 correction](pvacnc_riboseq_033.md).
The standalone 0.3.3 correction does not change WDL image defaults.

## Non-human runs

`definitions/nonhuman_immuno.wdl` does not yet call pVACnc. Use the standalone
workflow with matched non-human references and species-supported predictors.

The EO771 configuration uses GRCm39/Ensembl 113 and `H-2-Db`, `H-2-Kb`,
`H2-IAb`. Its completed upstream run did not publish a phased VCF.

Do not use `prediction_algorithms: [all]` for the tested pVACtools 7.0.1
mouse configuration: PRIME failed on H-2 alleles. The EO771 configuration uses:

- Class I: MHCflurryEL, MHCflurry, NetMHC, NetMHCcons, NetMHCpan,
  NetMHCpanEL, PickPocket, SMM, SMMPMBEC.
- Class II: NetMHCIIpan, NetMHCIIpanEL, NNalign, SMMalign.

Check contig consistency, species-specific transcript identifiers, VEP fields,
expression/read counts, optional phasing and empty-result behavior before
integrating the non-human parent workflow.
# Official same-noncanonical-block support (2026-10-16)

WDL interface `0.3.5` uses `jinglunli/pvacnc:latest` for preparation,
pVACview annotation and Ribo support. The pVACtools image is unchanged. Level 3
requires coverage in the residual noncanonical block containing the full REF
span, not any block in the ORF. Existing reference_annotation is forwarded
internally to both callers for CDS+stop_codon masking. Coordinate/ALT and read
quality settings are unchanged. See [configuration, contract and tests](pvacnc_riboseq_035.md).
