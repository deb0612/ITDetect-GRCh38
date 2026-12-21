#!/usr/bin/env python3

import csv
import json
import hashlib
from pathlib import Path
from collections import Counter


VERSION = "1.0.0"

ROOT = Path("/mnt/Activate_temp/ITDetect_hg38")

PRODUCTION = ROOT / "results/FLT3_ITD/production_v1.0.4"

BATCH_QC = ROOT / "validation/05b_ITDetect_AllSamples_QC_v1.0.4.tsv"

OUTPUT = ROOT / "results/FLT3_ITD/summary_v1.0.4"

EXPECTED_COUNT = 135

RAW_NAME = "FLT3.IDT.hg38"
FILTERED_NAME = "FLT3.IDT.hg38.filtered.vcf"

EVENT_FIELDS = [
    "Sample",
    "Group",
    "Event_ID",
    "Chrom",
    "POS",
    "REF",
    "ALT",
    "QUAL",
    "VCF_FILTER",
    "Gene",
    "RawReadCount",
    "RefReadCount",
    "AltReadCount",
    "VAF",
    "AR",
    "DupSize",
    "Insertion",
    "Insertion_Length",
    "NetInsertionLength",
    "Total_Inserted_Length",
    "Length_QC",
    "RepeatUnit",
    "RepeatRefCount",
    "RepeatInDupCount",
    "Filter_Status",
    "Original_INFO",
    "Source_VCF"
]


def sha256_file(path):

    digest = hashlib.sha256()

    with path.open("rb") as handle:

        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def verify_output(qc, path):

    expected = qc["Output_Fingerprint"][path.name]

    if not path.is_file():
        raise RuntimeError("Missing output: " + str(path))

    if sha256_file(path) != expected["SHA256"]:
        raise RuntimeError(
            "Output checksum mismatch: " + str(path)
        )


def parse_info(info):

    result = {}

    for item in info.split(";"):

        if "=" in item:

            key, value = item.split("=", 1)

            result[key] = value

        else:

            result[item] = True

    return result


def read_vcf(path):

    records = []
    header_found = False

    with path.open() as handle:

        for line in handle:

            if line.startswith("#CHROM"):
                header_found = True

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) < 8:
                raise RuntimeError(
                    "Invalid VCF record: " + str(path)
                )

            records.append({
                "Chrom": fields[0],
                "POS": int(fields[1]),
                "REF": fields[3],
                "ALT": fields[4],
                "QUAL": fields[5],
                "VCF_FILTER": fields[6],
                "Original_INFO": fields[7],
                "Info": parse_info(fields[7]),
                "Source_VCF": str(path)
            })

    if not header_found:
        raise RuntimeError(
            "Missing VCF header: " + str(path)
        )

    return records


def event_key(record):

    return (
        record["Chrom"],
        record["POS"],
        record["REF"],
        record["ALT"]
    )


def make_event(record, sample, group, event_id, status):

    info = record["Info"]

    required = [
        "RawReadCount",
        "RefReadCount",
        "AltReadCount",
        "VAF",
        "AR",
        "DupSize",
        "Insertion"
    ]

    for field in required:

        if field not in info:

            raise RuntimeError(
                "Missing INFO field: {} {}".format(
                    sample, field
                )
            )

    insertion = info["Insertion"]

    insertion_length = (
        0 if insertion in ("", "-", ".")
        else len(insertion)
    )

    total_length = (
        len(record["ALT"]) - len(record["REF"])
    )

    dup_size = int(info["DupSize"])

    length_qc = (
        "PASS"
        if total_length == dup_size + insertion_length
        else "REVIEW"
    )

    row = {
        field: record.get(field, "")
        for field in EVENT_FIELDS
    }

    for field in required + [
        "Gene",
        "RepeatUnit",
        "RepeatRefCount",
        "RepeatInDupCount"
    ]:

        row[field] = info.get(field, "")

    row.update({
        "Sample": sample,
        "Group": group,
        "Event_ID": event_id,
        "Insertion_Length": insertion_length,
        "NetInsertionLength": dup_size + insertion_length,
        "Total_Inserted_Length": total_length,
        "Length_QC": length_qc,
        "Filter_Status": status
    })

    return row


def write_tsv(name, rows, fields):

    path = OUTPUT / name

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

    OUTPUT.mkdir(parents=True, exist_ok=True)

    with BATCH_QC.open() as handle:

        batch_rows = list(
            csv.DictReader(handle, delimiter="\t")
        )

    if len(batch_rows) != EXPECTED_COUNT:
        raise RuntimeError("Unexpected BAM count")

    samples = [r["Sample"] for r in batch_rows]

    if len(samples) != len(set(samples)):
        raise RuntimeError("Duplicate sample IDs")

    summary = []
    raw_events = []
    filtered_events = []
    removed_events = []
    collection_qc = []

    for batch in batch_rows:

        sample = batch["Sample"]
        group = batch["Group"]

        print("Collecting:", sample, flush=True)

        if batch["Execution_QC"] != "PASS":
            raise RuntimeError(
                "Batch QC failed: " + sample
            )

        done = PRODUCTION / sample / "DONE.json"

        with done.open() as handle:
            qc = json.load(handle)

        if (
            qc["Status"] != "PASS"
            or qc["Version"] != "1.0.4"
            or qc["REF_Validation"] != "PASS"
            or qc["Sample"] != sample
            or qc["Group"] != group
        ):
            raise RuntimeError(
                "Invalid DONE.json: " + sample
            )

        workdir = Path(qc["Run_Directory"])

        if workdir.resolve() != Path(
            batch["Run_Directory"]
        ).resolve():
            raise RuntimeError(
                "Run directory mismatch: " + sample
            )

        raw_path = workdir / RAW_NAME
        filtered_path = workdir / FILTERED_NAME

        for name in [
            RAW_NAME,
            FILTERED_NAME,
            "FLT3.IDT.hg38.filtered.result.txt"
        ]:
            verify_output(qc, workdir / name)

        raw = read_vcf(raw_path)
        filtered = read_vcf(filtered_path)

        if (
            len(raw) != int(qc["Raw_Count"])
            or len(filtered) != int(qc["Filtered_Count"])
            or len(raw) != int(batch["Raw_Count"])
            or len(filtered) != int(batch["Filtered_Count"])
        ):
            raise RuntimeError(
                "VCF count mismatch: " + sample
            )

        raw_keys = Counter(
            event_key(r) for r in raw
        )

        filtered_keys = Counter(
            event_key(r) for r in filtered
        )

        if filtered_keys - raw_keys:
            raise RuntimeError(
                "Filtered event missing in raw VCF: "
                + sample
            )

        if any(n > 1 for n in raw_keys.values()):
            raise RuntimeError(
                "Duplicate variant key requires review: "
                + sample
            )

        filtered_map = {
            event_key(r): r for r in filtered
        }

        raw = sorted(
            raw,
            key=lambda r: (
                r["Chrom"],
                r["POS"],
                r["REF"],
                r["ALT"]
            )
        )

        length_review = 0

        for number, record in enumerate(raw, 1):

            key = event_key(record)

            retained = key in filtered_map

            status = (
                "RETAINED" if retained else "REMOVED"
            )

            event_id = "{}_E{:02d}".format(
                sample, number
            )

            row = make_event(
                record, sample, group,
                event_id, status
            )

            raw_events.append(row)

            if row["Length_QC"] != "PASS":
                length_review += 1

            if retained:

                filtered_row = make_event(
                    filtered_map[key],
                    sample,
                    group,
                    event_id,
                    status
                )

                for field in [
                    "RawReadCount",
                    "RefReadCount",
                    "AltReadCount",
                    "VAF",
                    "AR",
                    "DupSize",
                    "Insertion"
                ]:

                    if row[field] != filtered_row[field]:

                        raise RuntimeError(
                            "Raw/Filtered INFO mismatch: "
                            + event_id + " " + field
                        )

                filtered_events.append(filtered_row)

            else:

                removed_events.append(row)

        summary.append({
            "Sample": sample,
            "Group": group,
            "Execution_QC": "PASS",
            "Regional_Reads": qc["Regional_Reads"],
            "Raw_Count": len(raw),
            "Filtered_Count": len(filtered),
            "Removed_Count": len(raw) - len(filtered),
            "ITD_Status": (
                "DETECTED" if filtered
                else "NOT_DETECTED"
            ),
            "Index_Type": qc["Index_Type"],
            "Run_Directory": str(workdir)
        })

        collection_qc.append({
            "Sample": sample,
            "Output_SHA256_QC": "PASS",
            "VCF_Count_QC": "PASS",
            "Raw_Filtered_Matching_QC": "PASS",
            "Length_Review_Count": length_review,
            "Collection_QC": "PASS"
        })

    write_tsv(
        "FLT3_ITD_AllSamples_Summary.tsv",
        summary,
        list(summary[0])
    )

    write_tsv(
        "FLT3_ITD_Raw_Events.tsv",
        raw_events,
        EVENT_FIELDS
    )

    write_tsv(
        "FLT3_ITD_Filtered_Events.tsv",
        filtered_events,
        EVENT_FIELDS
    )

    write_tsv(
        "FLT3_ITD_Removed_Events.tsv",
        removed_events,
        EVENT_FIELDS
    )

    write_tsv(
        "FLT3_ITD_Collection_QC.tsv",
        collection_qc,
        list(collection_qc[0])
    )

    print("\n========== Collection Summary ==========")

    print("Total BAMs:", len(summary))

    print(
        "ITD-positive BAMs:",
        sum(r["Filtered_Count"] > 0 for r in summary)
    )

    print("Raw events:", len(raw_events))
    print("Filtered events:", len(filtered_events))
    print("Removed events:", len(removed_events))

    print(
        "Length QC REVIEW:",
        sum(
            r["Length_QC"] != "PASS"
            for r in raw_events
        )
    )

    print("Collection QC:", len(collection_qc), "PASS")

    print("Output:", OUTPUT)


if __name__ == "__main__":

    main()

