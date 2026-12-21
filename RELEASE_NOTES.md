# ITDetect-GRCh38 v1.0.4-R01 — Net Insertion Length Correction

Unofficial GRCh38 workflow extension for MIT-licensed upstream ITDetect.

## Added
- `Insertion_Length`: length of extra inserted sequence (0 for `-`/`.`).
- `NetInsertionLength = DupSize + Insertion_Length`.
- `Length_QC`: consistency against `len(ALT)-len(REF)` for pure insertion alleles.
- TSV/VCF reannotation without overwriting original results.
- Offline synthetic tests and example GRCh38 target-region file.

## Fixed
- Corrected VCF INFO header quoting in the patched Python filter (R01 correction).

## Unchanged
- Java ITD detection algorithm; ITD candidate filtering rules; raw support reads, VAF and AR.

## Validation
- 135/135 GRCh38 analysis result files processed, 0 failures, 0 missing VCF.
- 16/16 retained GRCh38 ITD event records passed the internal length consistency check, 0 REVIEW.
- 6/16 events required an extension beyond DupSize.
- This is not an independent ITD truth-set, LoD, or clinical performance validation.

## Packaging
No patient-level BAM, clinical output, internal logs, server manifests or reference FASTA. The upstream Java JAR, libraries, and third-party dependencies are not distributed in this source-only release. See README for installation.
