#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
ITDetect hg38 Extended Pipeline v1.0
Module A: FLT3-ITD

Compatible with Python 3.7.
Original ITDetect.jar and ITDetect_Filter.py are preserved.
"""

import argparse
import csv
import datetime
import json
import hashlib
import os
import re
import subprocess
import tempfile
import shutil
import sys
import time
from pathlib import Path


VERSION = "1.0.4"

ROOT = Path("/mnt/Activate_temp/ITDetect_hg38")

REFERENCE = Path(
    "/home/ubuntu/Pipeline/Reference/hg38/"
    "Homo_sapiens_assembly38.fasta"
)

TARGET = ROOT / "reference/FLT3/FLT3.exon.hg38.txt"

JAR = ROOT / "source/bin/ITDetect.jar"

FILTER = ROOT / "source/bin/ITDetect_Filter.py"
NET_LENGTH_SCRIPT = ROOT / "scripts/05e_ITDetect_NetInsertionLength.py"

MANIFEST = Path(
    "/mnt/Activate_temp/FLT3-ITD/"
    "manifest_AllSamples/FLT3_BAM_manifest.tsv"
)

REBUILT_INDEX = MANIFEST.parent / "rebuilt_index"

DEFAULT_OUTPUT = ROOT / "results/FLT3_ITD/production_v1.0.4"

REGION = "chr13:28033883-28034223"

RCNT = 3
REPEAT = 10
ECNT = 6


def timestamp():
    return datetime.datetime.now().isoformat(
        timespec="seconds"
    )


def run_command(command, log_file, cwd=None):

    with open(str(log_file), "w") as log:

        log.write("Command:\n")
        log.write(repr([str(x) for x in command]) + "\n\n")
        log.flush()

        subprocess.run(
            [str(x) for x in command],
            stdout=log,
            stderr=subprocess.STDOUT,
            cwd=str(cwd) if cwd else None,
            check=True
        )


def capture(command):

    return subprocess.check_output(
        [str(x) for x in command],
        stderr=subprocess.STDOUT,
        universal_newlines=True
    )


def require_file(path):

    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(
            "Missing or empty file: {}".format(path)
        )


def load_sample(sample):

    with open(str(MANIFEST)) as handle:

        reader = csv.DictReader(handle, delimiter="\t")

        rows = [
            row for row in reader
            if row["Sample"] == sample
        ]

    if len(rows) != 1:
        raise RuntimeError(
            "Expected exactly one manifest entry: "
            "{}; found {}".format(sample, len(rows))
        )

    return rows[0]


def select_index(sample, bam):

    rebuilt = REBUILT_INDEX / (sample + ".bam.bai")

    if rebuilt.is_file():
        require_file(rebuilt)
        return rebuilt, "REBUILT"

    candidates = [
        Path(str(bam) + ".bai"),
        bam.with_suffix(".bai")
    ]

    for candidate in candidates:
        if candidate.is_file():
            require_file(candidate)
            return candidate, "ORIGINAL"

    raise RuntimeError(
        "BAM index not found: {}".format(bam)
    )


def create_local_bam(bam, index, workdir):

    local_bam = workdir / "input.bam"
    local_bai = workdir / "input.bam.bai"

    os.symlink(str(bam.resolve()), str(local_bam))
    os.symlink(str(index.resolve()), str(local_bai))

    return local_bam


def reference_length(chrom):

    with open(str(REFERENCE) + ".fai") as handle:

        for line in handle:

            fields = line.rstrip("\n").split("\t")

            if fields[0] == chrom:
                return int(fields[1])

    raise RuntimeError(
        "Chromosome missing from reference: " + chrom
    )


def check_bam(bam):

    subprocess.run(
        ["samtools", "quickcheck", "-v", str(bam)],
        check=True
    )

    header = capture(
        ["samtools", "view", "-H", bam]
    )

    bam_length = None

    for line in header.splitlines():

        if not line.startswith("@SQ\t"):
            continue

        tags = dict(
            item.split(":", 1)
            for item in line.split("\t")[1:]
            if ":" in item
        )

        if tags.get("SN") == "chr13":
            bam_length = int(tags["LN"])
            break

    ref_length = reference_length("chr13")

    if bam_length != ref_length:

        raise RuntimeError(
            "chr13 length mismatch: BAM={}, REF={}".format(
                bam_length, ref_length
            )
        )

    count = int(
        capture([
            "samtools", "view", "-c", bam, REGION
        ]).strip()
    )

    if count == 0:
        raise RuntimeError(
            "No alignment records in FLT3 target"
        )

    return count


def check_log(log_file):

    data = log_file.read_bytes()

    if b"\x00" in data:
        raise RuntimeError(
            "NUL bytes detected: {}".format(log_file)
        )

    text = data.decode("utf-8", errors="replace")

    pattern = (
        r"Exception in thread|"
        r"[\w.]+Exception\s*:|"
        r"Traceback \(most recent call last\)|"
        r"ERROR:|Error occurred"
    )

    if re.search(pattern, text, re.IGNORECASE):
        raise RuntimeError(
            "Error detected in log: {}".format(log_file)
        )


def get_reference_sequence(chrom, start, end):

    region = "{}:{}-{}".format(chrom, start, end)

    result = capture([
        "samtools", "faidx", REFERENCE, region
    ])

    return "".join(
        line.strip()
        for line in result.splitlines()
        if not line.startswith(">")
    ).upper()


def validate_vcf(vcf):

    require_file(vcf)

    if b"\x00" in vcf.read_bytes():
        raise RuntimeError(
            "NUL bytes in VCF: {}".format(vcf)
        )

    header_found = False
    count = 0

    with open(str(vcf)) as handle:

        for line in handle:

            if line.startswith("#CHROM"):
                header_found = True
                continue

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if not header_found or len(fields) < 8:
                raise RuntimeError(
                    "Malformed VCF: {}".format(vcf)
                )

            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[3].upper()

            if chrom != "chr13":
                raise RuntimeError(
                    "Unexpected chromosome: " + chrom
                )

            if pos < 1 or not re.fullmatch(
                r"[ACGTN]+", ref
            ):
                raise RuntimeError(
                    "Invalid VCF POS or REF"
                )

            expected = get_reference_sequence(
                chrom, pos, pos + len(ref) - 1
            )

            if ref != expected:
                raise RuntimeError(
                    "REF mismatch: {}:{} VCF={} FASTA={}".format(
                        chrom, pos, ref, expected
                    )
                )

            count += 1

    if not header_found:
        raise RuntimeError(
            "Missing #CHROM header: {}".format(vcf)
        )

    return count


def write_json(path, data):

    temporary = path.with_suffix(".tmp")

    with open(str(temporary), "w") as handle:

        json.dump(
            data,
            handle,
            indent=4,
            ensure_ascii=False
        )

        handle.write("\n")

    os.replace(str(temporary), str(path))


def sha256_file(path):

    digest = hashlib.sha256()

    with open(str(path), "rb") as handle:

        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def file_fingerprint(path, checksum=False):

    path = Path(path).resolve()

    require_file(path)

    stat = path.stat()

    result = {
        "Path": str(path),
        "Size": stat.st_size,
        "Mtime_NS": stat.st_mtime_ns
    }

    if checksum:
        result["SHA256"] = sha256_file(path)

    return result


def input_fingerprint(bam, index):

    return {
        "BAM": file_fingerprint(bam),
        "BAI": file_fingerprint(index, True),
        "Reference": file_fingerprint(REFERENCE),
        "Reference_FAI": file_fingerprint(
            Path(str(REFERENCE) + ".fai"), True
        ),
        "Target": file_fingerprint(TARGET, True),
        "ITDetect_JAR": file_fingerprint(JAR, True),
        "ITDetect_Filter": file_fingerprint(FILTER, True),
        "Wrapper": file_fingerprint(
            Path(__file__), True
        ),
        "Net_Length_Annotator": file_fingerprint(NET_LENGTH_SCRIPT, True),
        "Parameters": {
            "RCNT": RCNT,
            "Repeat": REPEAT,
            "ECNT": ECNT
        }
    }


def output_fingerprint(workdir):

    return {
        name: file_fingerprint(workdir / name, True)
        for name in [
            "FLT3.IDT.hg38",
            "FLT3.IDT.hg38.filtered.vcf",
            "FLT3.IDT.hg38.filtered.result.txt",
            "FLT3.IDT.hg38.filtered.result.txt.netlength.tsv",
            "FLT3.IDT.hg38.filtered.vcf.netlength.vcf"
        ]
    }


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--sample", required=True
    )

    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT
    )

    parser.add_argument(
        "--verbose",
        action="store_true"
    )

    args = parser.parse_args()

    sample = args.sample

    if not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
        raise RuntimeError("Invalid sample name")

    if sample in (".", ".."):
        raise RuntimeError("Invalid sample name")

    for path in [
        REFERENCE,
        Path(str(REFERENCE) + ".fai"),
        TARGET,
        JAR,
        FILTER,
        MANIFEST
    ]:
        require_file(path)

    row = load_sample(sample)

    bam = Path(row["BAM"]).resolve()

    require_file(bam)

    index, index_type = select_index(sample, bam)

    current_fingerprint = input_fingerprint(
        bam, index
    )

    outdir = args.output_root.resolve() / sample

    outdir.mkdir(parents=True, exist_ok=True)

    done = outdir / "DONE.json"

    # Prevent concurrent execution of the same sample.
    lock = outdir / "RUNNING.lock"

    try:

        fd = os.open(
            str(lock),
            os.O_CREAT | os.O_EXCL | os.O_WRONLY
        )

        with os.fdopen(fd, "w") as handle:
            handle.write(str(os.getpid()) + "\n")

    except FileExistsError:

        raise RuntimeError(
            "Sample locked: {}".format(lock)
        )

    try:

        # Skip previously completed results only after
        # rechecking their VCF files.

        if done.is_file():

            with open(str(done)) as handle:
                previous = json.load(handle)

            if previous.get("Status") != "PASS":
                raise RuntimeError("Invalid DONE.json")

            if previous.get("BAM") != str(bam):
                raise RuntimeError(
                    "BAM path changed since previous run"
                )

            previous_dir = Path(previous["Run_Directory"])

            if "Input_Fingerprint" not in previous:
                raise RuntimeError(
                    "LEGACY_RESULT: Missing input fingerprint. "
                    "Use a new output root for v1.0.4."
                )

            if previous["Input_Fingerprint"] != current_fingerprint:
                raise RuntimeError(
                    "INPUT_CHANGED: Fingerprint mismatch"
                )

            if previous.get("Output_Fingerprint") != output_fingerprint(
                previous_dir
            ):
                raise RuntimeError(
                    "OUTPUT_CHANGED: Fingerprint mismatch"
                )

            raw_count = validate_vcf(
                previous_dir / "FLT3.IDT.hg38"
            )

            filtered_count = validate_vcf(
                previous_dir / "FLT3.IDT.hg38.filtered.vcf"
            )

            if (
                raw_count != previous["Raw_Count"]
                or filtered_count != previous["Filtered_Count"]
            ):
                raise RuntimeError(
                    "Previously completed VCF count changed"
                )

            print("SKIPPED: {} already completed".format(
                sample
            ))

            return 0

        started = time.time()

        # Keep previous failed attempts for inspection.
        run_name = datetime.datetime.now().strftime(
            "run_%Y%m%d_%H%M%S_%f"
        )

        workdir = outdir / run_name

        workdir.mkdir()

        tmpdir = workdir / "tmp"
        tmpdir.mkdir()

        qc = {
            "Version": VERSION,
            "Input_Fingerprint": current_fingerprint,
            "Sample": sample,
            "Group": row["Group"],
            "BAM": str(bam),
            "BAM_Index": str(index),
            "Index_Type": index_type,
            "Reference": str(REFERENCE),
            "Target": str(TARGET),
            "Region": REGION,
            "RCNT": RCNT,
            "Repeat": REPEAT,
            "ECNT": ECNT,
            "Run_Directory": str(workdir),
            "Started": timestamp(),
            "Status": "RUNNING"
        }

        qc_file = workdir / "QC.json"

        write_json(qc_file, qc)

        local_link_dir = None

        print("Sample:", sample, flush=True)
        print("BAM:", bam, flush=True)
        print("Index:", index_type, flush=True)
        print("Output:", workdir, flush=True)

        try:

            if index_type == "ORIGINAL":

                local_bam = bam

            else:

                local_link_dir = Path(
                    tempfile.mkdtemp(
                        prefix="ITDetect_" + sample + "_",
                        dir="/tmp"
                    )
                )

                local_bam = create_local_bam(
                    bam, index, local_link_dir
                )

                qc["Local_Link_Directory"] = str(
                    local_link_dir
                )

            qc["Analysis_BAM"] = str(local_bam)

            qc["Regional_Reads"] = check_bam(local_bam)

            raw = workdir / "FLT3.IDT.hg38"

            filtered = workdir / (
                "FLT3.IDT.hg38.filtered.vcf"
            )

            result_txt = workdir / (
                "FLT3.IDT.hg38.filtered.result.txt"
            )

            java_command = [
                "java", "-jar", JAR,
                "-b", local_bam,
                "-r", REFERENCE,
                "-t", TARGET,
                "-o", raw,
                "-rcnt", RCNT,
                "-repeat", REPEAT,
                "-tmp", tmpdir
            ]

            if args.verbose:
                java_command.append("-verbose")

            java_log = workdir / "ITDetect.Java.log"

            run_command(
                java_command, java_log, workdir
            )

            check_log(java_log)

            qc["Raw_Count"] = validate_vcf(raw)

            filter_log = workdir / "ITDetect.Filter.log"

            run_command(
                [
                    sys.executable,
                    FILTER,
                    raw,
                    TARGET,
                    ECNT
                ],
                filter_log,
                workdir
            )

            check_log(filter_log)

            qc["Filtered_Count"] = validate_vcf(filtered)

            require_file(result_txt)

            if b"\x00" in result_txt.read_bytes():
                raise RuntimeError(
                    "NUL bytes in filtered result"
                )

            # Add derived length fields; all original outputs remain available.
            annotation_log = workdir / "ITDetect.NetLength.log"
            run_command(
                [sys.executable, NET_LENGTH_SCRIPT,
                 "--input", result_txt,
                 "--vcf", filtered],
                annotation_log, workdir
            )
            check_log(annotation_log)

            if qc["Filtered_Count"] > qc["Raw_Count"]:
                raise RuntimeError(
                    "Filtered count exceeds raw count"
                )

            if input_fingerprint(bam, index) != current_fingerprint:
                raise RuntimeError(
                    "Input changed during analysis"
                )

            qc["Output_Fingerprint"] = output_fingerprint(
                workdir
            )

            qc["REF_Validation"] = "PASS"
            qc["Status"] = "PASS"

            qc["Finished"] = timestamp()

            qc["Elapsed_Seconds"] = round(
                time.time() - started, 2
            )

            write_json(qc_file, qc)

            # DONE is created only after successful QC.
            write_json(done, qc)

            print(
                "PASS: {} Raw={} Filtered={}".format(
                    sample,
                    qc["Raw_Count"],
                    qc["Filtered_Count"]
                ),
                flush=True
            )

            return 0

        except Exception as exc:

            qc["Status"] = "FAILED"
            qc["Error"] = str(exc)
            qc["Finished"] = timestamp()

            qc["Elapsed_Seconds"] = round(
                time.time() - started, 2
            )

            write_json(qc_file, qc)

            raise

        finally:

            if local_link_dir is not None:
                shutil.rmtree(str(local_link_dir))

    finally:

        if lock.exists():
            lock.unlink()


if __name__ == "__main__":

    try:
        sys.exit(main())

    except Exception as exc:
        print("ERROR:", str(exc), file=sys.stderr)
        sys.exit(1)

