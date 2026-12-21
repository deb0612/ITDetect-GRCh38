#!/usr/bin/env python3
"""Add NetInsertionLength to existing ITDetect TSV/VCF without modifying originals.

Works with legacy ITDetect outputs and the v1.0.4 output. Uses no external libraries.
Usage: python 05e_ITDetect_NetInsertionLength.py --input result.txt [--vcf filtered.vcf] [--outdir DIR]
"""
import argparse
import csv
from pathlib import Path

FIELDS = ("Insertion_Length", "NetInsertionLength", "Length_QC")

def measure(ref, alt, dup, insertion):
    insertion = insertion.strip()
    n = 0 if insertion in ("", ".", "-") else len(insertion)
    total = int(dup) + n
    qc = "PASS" if total == len(alt) - len(ref) else "REVIEW"
    return str(n), str(total), qc

def annotate_tsv(source, dest):
    with source.open(newline="") as fin, dest.open("w", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        required = {"Ref", "Alt", "DupSize", "Insertion"}
        if not required.issubset(set(reader.fieldnames or [])):
            raise ValueError("Missing columns: " + str(required - set(reader.fieldnames or [])))
        fields = list(reader.fieldnames)
        for field in FIELDS:
            if field not in fields: fields.append(field)
        writer = csv.DictWriter(fout, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        n = review = 0
        for row in reader:
            if not any(row.values()): continue
            vals = measure(row["Ref"], row["Alt"], row["DupSize"], row["Insertion"])
            row.update(zip(FIELDS, vals))
            writer.writerow(row)
            n += 1; review += vals[2] != "PASS"
    return n, review

def annotate_vcf(source, dest):
    defs = [
      '##INFO=<ID=Insertion_Length,Number=1,Type=Integer,Description="Length of additional insertion sequence">',
      '##INFO=<ID=NetInsertionLength,Number=1,Type=Integer,Description="DupSize plus Insertion_Length; not an in-frame assertion">',
      '##INFO=<ID=Length_QC,Number=1,Type=String,Description="NetInsertionLength equals ALT minus REF length">'
    ]
    with source.open() as fin, dest.open("w") as fout:
        seen = set(); lines = fin.readlines()
        for line in lines:
            if line.startswith('##INFO=<ID='):
                seen.add(line.split('ID=',1)[1].split(',',1)[0])
        for line in lines:
            if line.startswith('#CHROM'):
                for definition in defs:
                    key = definition.split('ID=',1)[1].split(',',1)[0]
                    if key not in seen: fout.write(definition+'\n')
            if line.startswith('#') or not line.strip():
                fout.write(line); continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8: raise ValueError('Malformed VCF line: '+line[:100])
            infos = dict(x.split('=',1) for x in parts[7].split(';') if '=' in x)
            if 'DupSize' not in infos or 'Insertion' not in infos:
                raise ValueError('VCF missing DupSize or Insertion')
            vals = measure(parts[3], parts[4], infos['DupSize'], infos['Insertion'])
            for field, value in zip(FIELDS, vals): infos[field] = value
            # preserve original INFO field order, only replace/add new entries
            original = [x for x in parts[7].split(';') if x and x.split('=',1)[0] not in FIELDS]
            original.extend(field+'='+value for field,value in zip(FIELDS,vals))
            parts[7] = ';'.join(original)
            fout.write('\t'.join(parts)+'\n')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', required=True, type=Path)
    ap.add_argument('--vcf', type=Path)
    ap.add_argument('--outdir', type=Path)
    args=ap.parse_args()
    outdir=args.outdir or args.input.parent
    outdir.mkdir(parents=True, exist_ok=True)
    dst=outdir / (args.input.name + '.netlength.tsv')
    if args.input.resolve() == dst.resolve(): raise ValueError('Refuse input overwrite')
    n, review=annotate_tsv(args.input, dst)
    print('TSV:', dst, 'events=',n,'REVIEW=',review)
    if args.vcf:
        dst2=outdir / (args.vcf.name+'.netlength.vcf')
        annotate_vcf(args.vcf,dst2)
        print('VCF:',dst2)

if __name__ == '__main__': main()
