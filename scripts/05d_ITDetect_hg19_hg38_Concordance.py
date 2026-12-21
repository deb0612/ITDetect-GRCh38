#!/usr/bin/env python3

import csv
import gzip
import subprocess
import hashlib
from pathlib import Path
from collections import Counter, defaultdict

VERSION = "1.0.0"

ROOT = Path("/mnt/Activate_temp/ITDetect_hg38")

INVENTORY = ROOT / "validation/05d1_hg19_VCF_Inventory.tsv"

SUMMARY = ROOT / "results/FLT3_ITD/summary_v1.0.4"

HG38_EVENTS = SUMMARY / "FLT3_ITD_Filtered_Events.tsv"

HG38_SAMPLES = SUMMARY / "FLT3_ITD_AllSamples_Summary.tsv"

OUTPUT = ROOT / "validation/hg19_hg38_concordance"

HG19_REF = Path(
    "/home/ubuntu/Pipeline/Reference/hg19/"
    "hg19.p13.plusMT.no_alt_analysis_set.fa"
)

HG38_REF = Path(
    "/home/ubuntu/Pipeline/Reference/hg38/"
    "Homo_sapiens_assembly38.fasta"
)

HG19_START = 28608020
HG19_END = 28608360

HG38_START = 28033883
HG38_END = 28034223

OFFSET = HG19_START - HG38_START

METRICS = [
    "RawReadCount",
    "RefReadCount",
    "AltReadCount",
    "VAF",
    "AR"
]


def read_tsv(path):

    with path.open() as f:

        return list(
            csv.DictReader(f, delimiter="\t")
        )


def write_tsv(name, rows, fields):

    path = OUTPUT / name

    with path.open("w") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(rows)


def fetch_reference(path, start, end):

    text = subprocess.check_output(
        [
            "samtools", "faidx", str(path),
            "chr13:{}-{}".format(start, end)
        ],
        universal_newlines=True
    )

    sequence = "".join(
        line.strip()
        for line in text.splitlines()
        if not line.startswith(">")
    ).upper()

    if len(sequence) != end - start + 1:

        raise RuntimeError(
            "Reference length mismatch"
        )

    return sequence


def parse_info(text):

    return dict(
        item.split("=", 1)
        for item in text.split(";")
        if "=" in item
    )


def normalize_insertion(sequence):

    return (
        "" if sequence in ("", ".", "-")
        else sequence.upper()
    )


def haplotype_hash(reference, pos, ref, alt):

    offset = pos - HG38_START

    ref = ref.upper()
    alt = alt.upper()

    if offset < 0 or offset + len(ref) > len(reference):

        raise RuntimeError(
            "Variant outside validated target"
        )

    if reference[offset:offset + len(ref)] != ref:

        raise RuntimeError(
            "REF mismatch at {}".format(pos)
        )

    haplotype = (
        reference[:offset]
        + alt
        + reference[offset + len(ref):]
    )

    return hashlib.sha256(
        haplotype.encode("ascii")
    ).hexdigest()


def collect_hg19(inventory, reference):

    events = []

    for sample in inventory:

        if sample["Inventory_QC"] != "PASS":
            continue

        path = sample["HG19_VCF"]

        if not path.endswith(
            (".filtered.vcf", ".filtered.vcf.gz")
        ):
            raise RuntimeError(
                "Not a filtered VCF: " + path
            )

        opener = (
            gzip.open if path.endswith(".gz")
            else open
        )

        count = 0

        with opener(path, "rt") as f:

            for line in f:

                if line.startswith("#") or not line.strip():
                    continue

                fields = line.rstrip().split("\t")

                if fields[0] not in ("chr13", "13"):

                    raise RuntimeError(
                        "Unexpected chromosome"
                    )

                info = parse_info(fields[7])

                count += 1

                pos19 = int(fields[1])
                pos38 = pos19 - OFFSET

                row = {
                    "Sample": sample["Sample"],
                    "Event_ID": "{}_hg19_E{:02d}".format(
                        sample["Sample"], count
                    ),
                    "Chrom": "chr13",
                    "HG19_POS": pos19,
                    "Converted_HG38_POS": pos38,
                    "REF": fields[3],
                    "ALT": fields[4],
                    "DupSize": int(info["DupSize"]),
                    "Insertion": info["Insertion"],
                    "Haplotype_SHA256": haplotype_hash(
                        reference, pos38,
                        fields[3], fields[4]
                    ),
                    "Source_VCF": path
                }

                for metric in METRICS:

                    row[metric] = info[metric]

                events.append(row)

        if count != int(sample["Event_Count"]):

            raise RuntimeError(
                "Inventory count mismatch: "
                + sample["Sample"]
            )

    return events


def main():

    OUTPUT.mkdir(parents=True, exist_ok=True)

    ref19 = fetch_reference(
        HG19_REF, HG19_START, HG19_END
    )

    ref38 = fetch_reference(
        HG38_REF, HG38_START, HG38_END
    )

    if ref19 != ref38:

        raise RuntimeError(
            "Reference target sequences differ"
        )

    inventory = read_tsv(INVENTORY)

    hg38_samples = read_tsv(HG38_SAMPLES)

    hg38_events = read_tsv(HG38_EVENTS)

    for rows in (inventory, hg38_samples):

        ids = [r["Sample"] for r in rows]

        if len(ids) != len(set(ids)):

            raise RuntimeError(
                "Duplicate sample IDs"
            )

    hg38_map = {
        r["Sample"]: r
        for r in hg38_samples
    }

    old_events = collect_hg19(
        inventory, ref38
    )

    write_tsv(
        "HG19_Filtered_Events.tsv",
        old_events,
        list(old_events[0])
    )

    comparable = {
        r["Sample"]
        for r in inventory
        if r["Inventory_QC"] == "PASS"
    }

    sample_rows = []

    for old in inventory:

        sample = old["Sample"]

        if sample not in hg38_map:

            raise RuntimeError(
                "Missing hg38 sample: " + sample
            )

        new = hg38_map[sample]

        if new["Execution_QC"] != "PASS":

            raise RuntimeError(
                "hg38 QC failure: " + sample
            )

        n38 = int(new["Filtered_Count"])

        if old["Inventory_QC"] != "PASS":

            n19 = ""
            detection = "NOT_COMPARABLE"
            count_qc = "NOT_COMPARABLE"

        else:

            n19 = int(old["Event_Count"])

            detection = (
                "PASS"
                if (n19 > 0) == (n38 > 0)
                else "DIFFERENT"
            )

            count_qc = (
                "PASS" if n19 == n38
                else "DIFFERENT"
            )

        sample_rows.append({
            "Sample": sample,
            "Group": old["Group"],
            "HG19_QC": old["Inventory_QC"],
            "HG19_Count": n19,
            "HG38_Count": n38,
            "Detection_Concordance": detection,
            "Event_Count_Concordance": count_qc
        })

    write_tsv(
        "Sample_Concordance.tsv",
        sample_rows,
        list(sample_rows[0])
    )

    new_by_key = defaultdict(list)

    for row in hg38_events:

        if row["Sample"] not in comparable:
            continue

        if row["Chrom"] != "chr13":

            raise RuntimeError(
                "Unexpected hg38 chromosome"
            )

        key = (
            row["Sample"],
            haplotype_hash(
                ref38,
                int(row["POS"]),
                row["REF"],
                row["ALT"]
            )
        )

        new_by_key[key].append(row)

    comparisons = []
    unmatched = []

    for old in old_events:

        key = (
            old["Sample"],
            old["Haplotype_SHA256"]
        )

        candidates = new_by_key.get(key, [])

        if len(candidates) != 1:

            unmatched.append({
                "Sample": old["Sample"],
                "Event_ID": old["Event_ID"],
                "Build": "hg19",
                "Reason": (
                    "NO_MATCH" if not candidates
                    else "AMBIGUOUS_MATCH"
                )
            })

            continue

        new = candidates.pop()

        row = {
            "Sample": old["Sample"],
            "HG19_Event_ID": old["Event_ID"],
            "HG38_Event_ID": new["Event_ID"],
            "HG19_POS": old["HG19_POS"],
            "Converted_HG38_POS":
                old["Converted_HG38_POS"],
            "HG38_POS": new["POS"],
            "POS_Difference":
                int(new["POS"])
                - old["Converted_HG38_POS"],
            "Haplotype_Concordance": "PASS",
            "HG19_DupSize": old["DupSize"],
            "HG38_DupSize": new["DupSize"],
            "DupSize_Concordance": (
                "PASS"
                if old["DupSize"] == int(new["DupSize"])
                else "DIFFERENT"
            ),
            "HG19_Insertion": old["Insertion"],
            "HG38_Insertion": new["Insertion"],
            "Insertion_Concordance": (
                "PASS"
                if normalize_insertion(old["Insertion"])
                == normalize_insertion(new["Insertion"])
                else "DIFFERENT"
            ),
            "REF_ALT_Concordance": (
                "PASS"
                if old["REF"] == new["REF"]
                and old["ALT"] == new["ALT"]
                else "DIFFERENT"
            )
        }

        for metric in METRICS:

            a = float(old[metric])
            b = float(new[metric])

            row["HG19_" + metric] = old[metric]
            row["HG38_" + metric] = new[metric]

            row["Delta_" + metric] = round(
                b - a, 6
            )

        row["Delta_VAF_PercentagePoint"] = round(
            (
                float(new["VAF"])
                - float(old["VAF"])
            ) * 100, 4
        )

        comparisons.append(row)

    for candidates in new_by_key.values():

        for new in candidates:

            unmatched.append({
                "Sample": new["Sample"],
                "Event_ID": new["Event_ID"],
                "Build": "hg38",
                "Reason": "UNMATCHED"
            })

    if comparisons:

        write_tsv(
            "Event_Concordance.tsv",
            comparisons,
            list(comparisons[0])
        )

    write_tsv(
        "Unmatched_Events.tsv",
        unmatched,
        ["Sample", "Event_ID", "Build", "Reason"]
    )

    print("========== Concordance Summary ==========")

    print("Version:", VERSION)
    print("Reference sequence: IDENTICAL")
    print("Coordinate offset:", OFFSET)
    print("Comparable BAMs:", len(comparable))

    print(
        "Detection concordance:",
        dict(Counter(
            r["Detection_Concordance"]
            for r in sample_rows
        ))
    )

    print(
        "Event count concordance:",
        dict(Counter(
            r["Event_Count_Concordance"]
            for r in sample_rows
        ))
    )

    print("HG19 events:", len(old_events))
    print("Matched haplotypes:", len(comparisons))
    print("Unmatched records:", len(unmatched))

    for field in [
        "DupSize_Concordance",
        "Insertion_Concordance",
        "REF_ALT_Concordance"
    ]:

        print(
            field + ":",
            dict(Counter(
                r[field] for r in comparisons
            ))
        )

    for metric in METRICS:

        print(
            metric + " identical:",
            sum(
                r["Delta_" + metric] == 0
                for r in comparisons
            ),
            "/", len(comparisons)
        )

    print("Output:", OUTPUT)


if __name__ == "__main__":

    main()

