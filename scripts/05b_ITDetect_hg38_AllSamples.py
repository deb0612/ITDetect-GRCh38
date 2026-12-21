#!/usr/bin/env python3

import csv
import datetime
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from collections import Counter


VERSION = "1.0.0"

ROOT = Path("/mnt/Activate_temp/ITDetect_hg38")

MANIFEST = Path(
    "/mnt/Activate_temp/FLT3-ITD/"
    "manifest_AllSamples/FLT3_BAM_manifest.tsv"
)

WRAPPER = ROOT / "scripts/05a_ITDetect_hg38.py"

OUTPUT = ROOT / "results/FLT3_ITD/production_v1.0.4"

LOG_ROOT = ROOT / "logs/05b_AllSamples_v1.0.4"

QC_DIR = ROOT / "validation"

QC_FILE = QC_DIR / "05b_ITDetect_AllSamples_QC_v1.0.4.tsv"

LOCK = ROOT / "05b_ITDetect_AllSamples_v1.0.4.lock"

EXPECTED_COUNT = 135

EXPECTED_GROUPS = {
    "BM_Tumor": 104,
    "PB_Tumor": 17,
    "TAF_Tumor": 3,
    "Normal": 11
}

FIELDS = [
    "No",
    "Sample",
    "Group",
    "Execution_QC",
    "Run_Mode",
    "Index_Type",
    "Regional_Reads",
    "Raw_Count",
    "Filtered_Count",
    "REF_Validation",
    "Elapsed_Seconds",
    "Run_Directory",
    "Log",
    "Message"
]


def timestamp():

    return datetime.datetime.now().strftime(
        "%Y-%m-%d %H:%M:%S"
    )


def load_manifest():

    with MANIFEST.open() as handle:

        reader = csv.DictReader(
            handle, delimiter="\t"
        )

        required = {"Sample", "Group", "BAM"}

        if not required.issubset(reader.fieldnames or []):

            raise RuntimeError(
                "Invalid manifest columns"
            )

        rows = list(reader)

    if len(rows) != EXPECTED_COUNT:

        raise RuntimeError(
            "Expected {} BAMs, found {}".format(
                EXPECTED_COUNT, len(rows)
            )
        )

    samples = [r["Sample"] for r in rows]

    if len(samples) != len(set(samples)):

        raise RuntimeError(
            "Duplicate sample IDs in manifest"
        )

    groups = Counter(r["Group"] for r in rows)

    if dict(groups) != EXPECTED_GROUPS:

        raise RuntimeError(
            "Unexpected group counts: " + str(groups)
        )

    for row in rows:

        if not re.fullmatch(
            r"[A-Za-z0-9_.-]+", row["Sample"]
        ) or row["Sample"] in {".", ".."}:

            raise RuntimeError(
                "Invalid sample ID: " + row["Sample"]
            )

    return rows


def write_qc(rows):

    temporary = QC_FILE.with_suffix(".tmp")

    with temporary.open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=FIELDS,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(rows)

    os.replace(str(temporary), str(QC_FILE))


def run_sample(number, row, log_dir):

    sample = row["Sample"]
    group = row["Group"]

    started = time.time()

    log = log_dir / (sample + ".log")

    done = OUTPUT / sample / "DONE.json"

    result = {
        field: "" for field in FIELDS
    }

    result.update({
        "No": number,
        "Sample": sample,
        "Group": group,
        "Execution_QC": "FAILED",
        "Log": str(log)
    })

    print("=" * 65, flush=True)

    print(
        "[{}/{}] {} | {}".format(
            number, EXPECTED_COUNT, sample, group
        ),
        flush=True
    )

    print("Started: " + timestamp(), flush=True)

    try:

        cmd = [
            sys.executable,
            str(WRAPPER),
            "--sample", sample,
            "--output-root", str(OUTPUT),
            "--verbose"
        ]

        with log.open("w") as handle:

            process = subprocess.run(
                cmd,
                stdout=handle,
                stderr=subprocess.STDOUT,
                cwd=str(ROOT)
            )

        content = log.read_text(
            errors="replace"
        )

        if process.returncode != 0:

            raise RuntimeError(
                "Wrapper exit code: {}".format(
                    process.returncode
                )
            )

        if not done.is_file():

            raise RuntimeError(
                "DONE.json not found"
            )

        with done.open() as handle:

            qc = json.load(handle)

        if qc.get("Status") != "PASS":

            raise RuntimeError(
                "DONE.json status is not PASS"
            )

        if qc.get("Version") != "1.0.3":

            raise RuntimeError(
                "Unexpected wrapper version"
            )

        if qc.get("Sample") != sample:

            raise RuntimeError(
                "Sample ID mismatch"
            )

        if qc.get("Group") != group:

            raise RuntimeError(
                "Sample group mismatch"
            )

        if not qc.get("Input_Fingerprint"):

            raise RuntimeError(
                "Missing Input_Fingerprint"
            )

        if not qc.get("Output_Fingerprint"):

            raise RuntimeError(
                "Missing Output_Fingerprint"
            )

        if qc.get("REF_Validation") != "PASS":

            raise RuntimeError(
                "Reference validation failed"
            )

        result.update({
            "Execution_QC": "PASS",
            "Run_Mode": (
                "SKIPPED"
                if "SKIPPED:" in content
                else "EXECUTED"
            ),
            "Index_Type": qc["Index_Type"],
            "Regional_Reads": qc["Regional_Reads"],
            "Raw_Count": qc["Raw_Count"],
            "Filtered_Count": qc["Filtered_Count"],
            "REF_Validation": qc["REF_Validation"],
            "Run_Directory": qc["Run_Directory"],
            "Message": "OK"
        })

    except Exception as error:

        result["Execution_QC"] = "FAILED"
        result["Message"] = str(error)

    result["Elapsed_Seconds"] = round(
        time.time() - started, 2
    )

    print(
        "Status: {} | Mode: {} | Raw: {} | Filtered: {}".format(
            result["Execution_QC"],
            result["Run_Mode"],
            result["Raw_Count"],
            result["Filtered_Count"]
        ),
        flush=True
    )

    if result["Execution_QC"] != "PASS":

        print(
            "Error: " + result["Message"],
            flush=True
        )

    print("Finished: " + timestamp(), flush=True)

    return result


def main():

    rows = load_manifest()

    if not WRAPPER.is_file():

        raise RuntimeError(
            "Wrapper not found"
        )

    QC_DIR.mkdir(
        parents=True, exist_ok=True
    )

    try:

        fd = os.open(
            str(LOCK),
            os.O_CREAT | os.O_EXCL | os.O_WRONLY
        )

    except FileExistsError:

        raise RuntimeError(
            "Batch lock exists: " + str(LOCK)
        )

    try:

        with os.fdopen(fd, "w") as handle:

            handle.write(
                "PID={}\nStarted={}\n".format(
                    os.getpid(), timestamp()
                )
            )

        batch_id = datetime.datetime.now().strftime(
            "%Y%m%d_%H%M%S_%f"
        )

        log_dir = LOG_ROOT / batch_id

        log_dir.mkdir(
            parents=True, exist_ok=False
        )

        if QC_FILE.exists():

            import shutil

            shutil.copy2(
                str(QC_FILE),
                str(
                    QC_DIR /
                    ("05b_QC_previous_" + batch_id + ".tsv")
                )
            )

        results = []

        write_qc(results)

        print("Batch version: " + VERSION, flush=True)
        print("Total BAMs: " + str(len(rows)), flush=True)
        print("Batch started: " + timestamp(), flush=True)
        print("Log directory: " + str(log_dir), flush=True)

        for number, row in enumerate(rows, 1):

            result = run_sample(
                number, row, log_dir
            )

            results.append(result)

            write_qc(results)

        passed = [
            r for r in results
            if r["Execution_QC"] == "PASS"
        ]

        failed = [
            r for r in results
            if r["Execution_QC"] != "PASS"
        ]

        skipped = [
            r for r in passed
            if r["Run_Mode"] == "SKIPPED"
        ]

        positive = [
            r for r in passed
            if int(r["Filtered_Count"]) > 0
        ]

        print("\n========== Batch Summary ==========", flush=True)

        print("Total:", len(results))
        print("PASS:", len(passed))
        print("FAILED:", len(failed))
        print("SKIPPED:", len(skipped))
        print("EXECUTED:", len(passed) - len(skipped))
        print("ITD-positive BAMs:", len(positive))
        print("QC:", QC_FILE)
        print("Finished:", timestamp(), flush=True)

        return 1 if failed else 0

    finally:

        if LOCK.exists():

            LOCK.unlink()


if __name__ == "__main__":

    sys.exit(main())

