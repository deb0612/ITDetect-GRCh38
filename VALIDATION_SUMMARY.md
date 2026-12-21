# Internal functionality validation — 2026-12-21

| Check | Result |
|---|---|
| GRCh38 production_v1.0.3 output pairs processed | 135 |
| Processing errors | 0 |
| Missing VCF | 0 |
| Filtered event records | 16 |
| Length_QC PASS | 16 |
| Length_QC REVIEW | 0 |
| Events with `NetInsertionLength != DupSize` | 6 |
| Synthetic tests in repository | PASS |

Length correction only normalizes the genomic insertion allele length. It does not establish independent variant truth, protein frame status, clone independence, clinical accuracy, or limit of detection. Event- and sample-level private research data are intentionally omitted.
