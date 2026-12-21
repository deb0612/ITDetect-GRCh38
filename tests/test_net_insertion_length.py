#!/usr/bin/env python3
"""Offline synthetic regression checks for ITDetect net insertion-length patch."""
import csv
import importlib.util
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
module_path = root / 'scripts/05e_ITDetect_NetInsertionLength.py'
spec = importlib.util.spec_from_file_location('itd_net_length', module_path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

# Pure insertion VCF net allele length must equal duplicated sequence plus spacer.
for dup, ins, expected in [(52, 'AA', 54), (28, 'A'*26, 54), (38,'G',39), (19,'CG',21), (66,'-',66), (66,'.',66)]:
    got = mod.measure('C', 'C' + 'A'*expected, str(dup), ins)
    assert got == (str(0 if ins in ('-', '.', '') else len(ins)),str(expected),'PASS'), got

# Mismatched REF/ALT must not be silently reported as PASS.
assert mod.measure('A','A'+'T'*53,52,'AA')[2] == 'REVIEW'

with tempfile.TemporaryDirectory() as temp:
    directory = Path(temp)
    tsv = directory / 'input.tsv'
    tsv.write_text('Ref\tAlt\tDupSize\tInsertion\n' + 'C\tC'+'A'*54+'\t52\tAA\n')
    annotated = directory / 'annotated.tsv'
    n, review = mod.annotate_tsv(tsv, annotated)
    result = list(csv.DictReader(annotated.open(),delimiter='\t'))
    assert n == 1 and review == 0
    assert result[0]['NetInsertionLength'] == '54'
    vcf = directory / 'input.vcf'
    vcf.write_text('##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr13\t123\t.\tC\tC'+'A'*54+'\t.\t.\tDupSize=52;Insertion=AA\n')
    out = directory / 'annotated.vcf'
    mod.annotate_vcf(vcf,out)
    text = out.read_text()
    assert 'NetInsertionLength=54' in text and 'Length_QC=PASS' in text
    assert text.count('##INFO=<ID=NetInsertionLength,') == 1
print('PASS: synthetic calculations, QC mismatch, TSV and VCF annotations')
