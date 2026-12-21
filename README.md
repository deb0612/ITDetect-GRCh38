# ITDetect-GRCh38 (v1.0.4-R01)

**GRCh38 FLT3-ITD analysis workflow and `DupSize + Insertion` net-insertion-length correction for ITDetect.**

This is an **unofficial derivative/extension**, not an upstream ITDetect release. Upstream: [cpmsnuh/ITDetect](https://github.com/cpmsnuh/ITDetect) (MIT License). Original ITDetect developers are credited in [UPSTREAM_ATTRIBUTION.md](UPSTREAM_ATTRIBUTION.md).

## What changed

- Preserves the original `DupSize` and `Insertion` values.
- Adds `Insertion_Length`, `NetInsertionLength`, `Length_QC` to filtered TSV and VCF INFO.
- `Insertion_Length = 0` if `Insertion` is `-`, `.` or empty; otherwise `len(Insertion)`.
- `NetInsertionLength = int(DupSize) + Insertion_Length`.
- `Length_QC = PASS` if `NetInsertionLength == len(ALT)-len(REF)` (for a single pure insertion allele representation); otherwise `REVIEW`.
- Provides a standalone reannotation tool for existing VCF/TSV and GRCh38 workflow scripts.
- Does **not** change ITDetect Java caller, candidate-selection criteria, read counts, VAF, or AR.

## Installation

### Requirements

- Python 3 (tested on Python 3.12 for the standalone length annotator).
- For complete ITDetect calling: obtain the **official upstream ITDetect distribution** with its Java binary and dependencies and satisfy its Java/Python/reference/BAM requirements. This repository deliberately **does not redistribute** upstream binaries or dependencies.
- GRCh38 reference FASTA and its `.fai` index supplied by the user (not distributed).

### Use as a patch on an upstream-based ITDetect working directory

1. Download the [official ITDetect distribution](https://github.com/cpmsnuh/ITDetect).
2. Place/unpack its contents in your own ITDetect working directory, keeping `bin/ITDetect.jar` and `lib/`.
3. Copy `source/bin/ITDetect_Filter.py` from this repository to `<workdir>/bin/ITDetect_Filter.py` (back up the original first).
4. Run the standalone reannotation command below to add fields to existing results.

The `scripts/05a_*` through `05d_*` workflow utilities are included as **environment-specific research helpers** and reference paths from their development environment. Review and adapt path settings, manifest schema, reference build, and outputs before using them on another system. They are **not** turnkey installers.

## Annotate existing results (no realignment or ITDetect rerun required)

```bash
python3 scripts/05e_ITDetect_NetInsertionLength.py \
  --input /your/results/FLT3.IDT.hg38.filtered.result.txt \
  --vcf /your/results/FLT3.IDT.hg38.filtered.vcf \
  --outdir ./netlength_results
```

Outputs: `<input-name>.netlength.tsv` and `<vcf-name>.netlength.vcf`. Original inputs are not overwritten.

## Offline synthetic checks

```bash
python3 tests/test_net_insertion_length.py
python3 -m py_compile scripts/*.py source/bin/ITDetect_Filter.py
```

## Internal validation summary (not patient data)

In an internal GRCh38 historical-output reannotation batch: 135 TSV/VCF pairs were processed successfully; 16 retained ITD event records passed allele-length consistency checks (`Length_QC=PASS`); 6/16 had a nonzero additional insertion length. These are internal **representation consistency** checks, not an independent accuracy, analytical sensitivity or clinical validation of the detector. Details in [VALIDATION_SUMMARY.md](VALIDATION_SUMMARY.md).

## Important interpretation limits

- `Length_QC=PASS` verifies an arithmetic relationship to the supplied VCF REF/ALT, not the truth of the ITD call. For mixed substitutions/deletions or complex alleles, a `REVIEW` requires more interpretation.
- `NetInsertionLength % 3 == 0` is **not** proof of a protein-level in-frame mutation; transcript/CDS and full mutant sequence are needed.
- Multiple candidate records at a locus may be redundant; no independent haplotype confirmation is implied.

## License and attribution

Licensed under the MIT terms in [LICENSE](LICENSE). This is derived from the MIT-licensed original software; preserve original author credit and the original upstream copyright notice, `Copyright (c) 2020 cpmsnuh`, is retained in the repository license. Third-party Java dependencies are obtained from upstream rather than being redistributed here.

## DOI and citation

**Archived GitHub release:** `v1.0.4-R01` (2026-12-21).

**Zenodo DOI (reported for this release):** [10.5281/zenodo.25477468](https://doi.org/10.5281/zenodo.25477468).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25477468.svg)](https://doi.org/10.5281/zenodo.25477468)

**Software extension author:** Hsu PC. GitHub citation metadata is provided in [CITATION.cff](CITATION.cff). The DOI was supplied by the repository maintainer; confirm that the Zenodo record's creator metadata also displays **Hsu PC** (GitHub edits do not automatically change existing Zenodo metadata).

**Source release:** [v1.0.4-R01](https://github.com/deb0612/ITDetect-GRCh38/releases/tag/v1.0.4-R01).

