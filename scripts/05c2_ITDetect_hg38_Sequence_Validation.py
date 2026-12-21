#!/usr/bin/env python3

import csv
import subprocess
import hashlib
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations


VERSION = "1.0.0"

ROOT = Path("/mnt/Activate_temp/ITDetect_hg38")

REFERENCE = Path(
    "/home/ubuntu/Pipeline/Reference/hg38/"
    "Homo_sapiens_assembly38.fasta"
)

OUTPUT = ROOT / "results/FLT3_ITD/summary_v1.0.4"

INPUT = OUTPUT / "FLT3_ITD_Raw_Events.tsv"

CHROM = "chr13"

# 1-based inclusive reference window
START = 28032883
END = 28035223


def fetch_reference():

    region = "{}:{}-{}".format(
        CHROM, START, END
    )

    result = subprocess.check_output(
        [
            "samtools", "faidx",
            str(REFERENCE), region
        ],
        universal_newlines=True
    )

    sequence = "".join(
        line.strip()
        for line in result.splitlines()
        if not line.startswith(">")
    ).upper()

    if len(sequence) != END - START + 1:

        raise RuntimeError(
            "Reference length mismatch"
        )

    return sequence


def find_matches(reference, sequence):

    matches = []

    offset = reference.find(sequence)

    while offset >= 0:

        start = START + offset

        end = start + len(sequence) - 1

        matches.append((start, end))

        offset = reference.find(
            sequence, offset + 1
        )

    return matches


def validate_event(row, reference):

    result = dict(row)

    result.update({
        "REF_QC": "FAIL",
        "Sequence_QC": "REVIEW",
        "Duplication_Sequence": "",
        "Insertion_Orientation": "",
        "Duplication_Direction": "",
        "Duplication_Start": "",
        "Duplication_End": "",
        "Reference_Match_Count": 0,
        "Adjacent_Match_Count": 0,
        "Candidate_Regions": "",
        "Haplotype_SHA256": "",
        "Review_Reason": ""
    })

    pos = int(row["POS"])

    ref = row["REF"].upper()

    alt = row["ALT"].upper()

    dup_size = int(row["DupSize"])

    insertion = row["Insertion"].upper()

    if insertion in ("-", ".", ""):

        insertion = ""

    offset = pos - START

    if (
        row["Chrom"] != CHROM
        or offset < 0
        or offset + len(ref) > len(reference)
    ):

        result["Review_Reason"] = "OUTSIDE_REFERENCE"

        return result

    if reference[offset:offset + len(ref)] != ref:

        result["Review_Reason"] = "REF_MISMATCH"

        return result

    result["REF_QC"] = "PASS"

    haplotype = (
        reference[:offset]
        + alt
        + reference[offset + len(ref):]
    )

    result["Haplotype_SHA256"] = (
        hashlib.sha256(
            haplotype.encode("ascii")
        ).hexdigest()
    )

    if len(ref) != 1 or not alt.startswith(ref):

        result["Review_Reason"] = (
            "UNSUPPORTED_VCF_REPRESENTATION"
        )

        return result

    inserted = alt[len(ref):]

    if len(inserted) != dup_size + len(insertion):

        result["Review_Reason"] = "LENGTH_MISMATCH"

        return result

    candidates = []

    if not insertion:

        candidates.append(
            (inserted, "NONE")
        )

    else:

        if inserted.endswith(insertion):

            candidates.append((
                inserted[:-len(insertion)],
                "AFTER_DUPLICATION"
            ))

        if inserted.startswith(insertion):

            candidates.append((
                inserted[len(insertion):],
                "BEFORE_DUPLICATION"
            ))

    if not candidates:

        result["Review_Reason"] = (
            "INSERTION_SEQUENCE_NOT_AT_EDGE"
        )

        return result

    all_matches = set()

    adjacent = defaultdict(set)

    for sequence, orientation in candidates:

        if len(sequence) != dup_size:

            continue

        for start, end in find_matches(
            reference, sequence
        ):

            all_matches.add(
                (start, end, sequence)
            )

            direction = None

            if start == pos + 1:

                direction = "DOWNSTREAM"

            elif end == pos:

                direction = "UPSTREAM"

            if direction:

                adjacent[
                    (start, end, sequence, direction)
                ].add(orientation)

    result["Reference_Match_Count"] = len(
        all_matches
    )

    result["Adjacent_Match_Count"] = len(
        adjacent
    )

    result["Candidate_Regions"] = ";".join(
        "{}:{}-{}".format(CHROM, s, e)
        for s, e in sorted({
            (s, e)
            for s, e, seq in all_matches
        })
    )

    if len(adjacent) != 1:

        result["Review_Reason"] = (
            "NO_ADJACENT_MATCH"
            if not adjacent
            else "MULTIPLE_ADJACENT_MATCHES"
        )

        return result

    key, orientations = next(
        iter(adjacent.items())
    )

    start, end, sequence, direction = key

    result.update({
        "Sequence_QC": "PASS",
        "Duplication_Sequence": sequence,
        "Insertion_Orientation": "|".join(
            sorted(orientations)
        ),
        "Duplication_Direction": direction,
        "Duplication_Start": start,
        "Duplication_End": end,
        "Review_Reason": ""
    })

    return result


def write_tsv(path, rows, fields):

    temporary = path.with_suffix(".tmp")

    with temporary.open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()

        writer.writerows(rows)

    temporary.replace(path)


def main():

    reference = fetch_reference()

    with INPUT.open() as handle:

        rows = list(
            csv.DictReader(handle, delimiter="\t")
        )

    if not rows:

        raise RuntimeError("No ITD events")

    results = [
        validate_event(row, reference)
        for row in rows
    ]

    fields = list(results[0])

    write_tsv(
        OUTPUT / "FLT3_ITD_Sequence_Validation.tsv",
        results,
        fields
    )

    review = [
        row for row in results
        if row["Sequence_QC"] != "PASS"
    ]

    write_tsv(
        OUTPUT / "FLT3_ITD_Sequence_Manual_Review.tsv",
        review,
        fields
    )

    retained = [
        row for row in results
        if row["Filter_Status"] == "RETAINED"
    ]

    bed_rows = []

    for row in retained:

        if row["Sequence_QC"] != "PASS":

            continue

        start = int(row["Duplication_Start"])

        end = int(row["Duplication_End"])

        if end - start + 1 != int(row["DupSize"]):

            raise RuntimeError(
                "BED length mismatch"
            )

        bed_rows.append((
            row["Chrom"],
            start - 1,
            end,
            row["Event_ID"]
        ))

    bed = OUTPUT / "FLT3_ITD_hg38_Regions.bed"

    temporary = bed.with_suffix(".tmp")

    with temporary.open("w") as handle:

        for row in sorted(bed_rows):

            handle.write(
                "\t".join(map(str, row)) + "\n"
            )

    temporary.replace(bed)

    # Compare alternate haplotypes within each BAM

    by_sample = defaultdict(list)

    for row in results:

        if row["Haplotype_SHA256"]:

            by_sample[row["Sample"]].append(row)

    comparisons = []

    for sample, events in by_sample.items():

        for a, b in combinations(events, 2):

            comparisons.append({
                "Sample": sample,
                "Event_A": a["Event_ID"],
                "Event_B": b["Event_ID"],
                "POS_A": a["POS"],
                "POS_B": b["POS"],
                "DupSize_A": a["DupSize"],
                "DupSize_B": b["DupSize"],
                "Filter_A": a["Filter_Status"],
                "Filter_B": b["Filter_Status"],
                "AltReads_A": a["AltReadCount"],
                "AltReads_B": b["AltReadCount"],
                "Haplotype_Comparison": (
                    "EQUIVALENT"
                    if a["Haplotype_SHA256"]
                    == b["Haplotype_SHA256"]
                    else "DIFFERENT"
                )
            })

    write_tsv(
        OUTPUT / "FLT3_ITD_Haplotype_Comparison.tsv",
        comparisons,
        [
            "Sample", "Event_A", "Event_B",
            "POS_A", "POS_B",
            "DupSize_A", "DupSize_B",
            "Filter_A", "Filter_B",
            "AltReads_A", "AltReads_B",
            "Haplotype_Comparison"
        ]
    )

    print("========== Sequence Validation ==========")

    print("Version:", VERSION)
    print("Raw events:", len(results))

    print(
        "REF QC:",
        dict(Counter(r["REF_QC"] for r in results))
    )

    print(
        "Sequence QC:",
        dict(Counter(r["Sequence_QC"] for r in results))
    )

    print("Retained events:", len(retained))
    print("BED regions:", len(bed_rows))
    print("Manual review:", len(review))

    print(
        "Haplotype comparison:",
        dict(Counter(
            r["Haplotype_Comparison"]
            for r in comparisons
        ))
    )

    print("Output:", OUTPUT)


if __name__ == "__main__":

    main()

