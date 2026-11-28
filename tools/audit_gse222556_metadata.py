#!/usr/bin/env python3
"""Conservative Gate-0 metadata audit for GSE222556.

This script inventories literal public identifiers. It never assigns biological
meaning to the P/M or numeric title tokens. A complete GEO annotation file can
confirm which sample labels occur in the cell-level data, but it cannot by
itself decode treatment, timepoint, site, or batch unless those fields are
explicitly present.
"""

from __future__ import annotations


import argparse
import csv
import gzip
import hashlib
import json
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path


TITLE_RE = re.compile(
    r"^(?P<patient>P\d{2})_(?P<letter>[PM])(?P<number>[12])-(?P<aliquot>\d+)$"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_registry(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {
        "sample_accession",
        "sample_title_verbatim",
        "patient_token_literal",
        "title_suffix_opaque",
        "title_decode_confirmed",
        "treatment",
        "timepoint",
        "anatomical_site",
        "library_batch",
    }
    missing = required.difference(rows[0] if rows else {})
    if missing:
        raise ValueError(f"Registry missing columns: {sorted(missing)}")
    return rows


def annotation_audit(path: Path | None, registry_titles: set[str]) -> dict:
    result = {
        "status": "NOT_PROVIDED",
        "sha256": None,
        "header": [],
        "rows": None,
        "unique_samples": None,
        "samples_missing_from_registry": [],
        "registry_samples_missing_from_annotation": [],
        "explicit_analysis_fields": [],
        "major_cell_types": [],
        "minor_cell_states": None,
        "cell_counts": [],
    }
    if path is None or not path.exists():
        return result

    explicit_candidates = {
        "treatment",
        "timepoint",
        "anatomical_site",
        "site",
        "library_batch",
        "sequencing_batch",
        "batch",
    }
    result["sha256"] = sha256(path)
    try:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames or []
            public_columns = {"Barcode", "Sample", "sample", "Major cell type", "major_cell_type",
                              "Minor cell state", "minor_cell_state"}
            result["header"] = [
                field for field in fieldnames
                if field in public_columns or field.strip().lower().replace(" ", "_") in explicit_candidates
            ]
            sample_values: set[str] = set()
            major_values: set[str] = set()
            minor_values: set[str] = set()
            cell_counts: Counter[tuple[str, str, str]] = Counter()
            row_count = 0
            for row in reader:
                row_count += 1
                sample = (row.get("Sample") or row.get("sample") or "").strip()
                major = (
                    row.get("Major cell type")
                    or row.get("major_cell_type")
                    or ""
                ).strip()
                minor = (
                    row.get("Minor cell state")
                    or row.get("minor_cell_state")
                    or ""
                ).strip()
                if sample:
                    sample_values.add(sample)
                if major:
                    major_values.add(major)
                if minor:
                    minor_values.add(minor)
                if sample:
                    cell_counts[(sample, major, minor)] += 1
    except (EOFError, OSError, UnicodeDecodeError, csv.Error) as exc:
        result["status"] = "INCOMPLETE_OR_INVALID_GZIP"
        result["error_type"] = type(exc).__name__
        result["error"] = "Input annotation could not be fully read or decoded."
        return result

    result["explicit_analysis_fields"] = sorted(
        field
        for field in result["header"]
        if field.strip().lower().replace(" ", "_") in explicit_candidates
    )
    result["rows"] = row_count
    result["unique_samples"] = len(sample_values)
    result["major_cell_types"] = sorted(major_values)
    result["minor_cell_states"] = len(minor_values)
    result["cell_counts"] = [
        {
            "sample": sample,
            "major_cell_type": major,
            "minor_cell_state": minor,
            "n_cells": count,
        }
        for (sample, major, minor), count in sorted(cell_counts.items())
    ]
    result["samples_missing_from_registry"] = sorted(sample_values - registry_titles)
    result["registry_samples_missing_from_annotation"] = sorted(
        registry_titles - sample_values
    )
    result["status"] = "COMPLETE"
    return result


def write_inventory(path: Path, rows: list[dict[str, str]]) -> None:
    by_patient: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_patient[row["patient_token_literal"]].append(row)

    with path.open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "patient_token_literal",
            "n_samples",
            "sample_accessions",
            "sample_titles_verbatim",
            "opaque_suffixes",
            "title_pattern_parse_status",
            "treatment",
            "timepoint",
            "anatomical_site",
            "library_batch",
            "decode_status",
        ]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for patient in sorted(by_patient):
            patient_rows = sorted(
                by_patient[patient], key=lambda item: item["sample_title_verbatim"]
            )
            pattern_ok = all(
                TITLE_RE.fullmatch(item["sample_title_verbatim"])
                for item in patient_rows
            )
            writer.writerow(
                {
                    "patient_token_literal": patient,
                    "n_samples": len(patient_rows),
                    "sample_accessions": ";".join(
                        item["sample_accession"] for item in patient_rows
                    ),
                    "sample_titles_verbatim": ";".join(
                        item["sample_title_verbatim"] for item in patient_rows
                    ),
                    "opaque_suffixes": ";".join(
                        item["title_suffix_opaque"] for item in patient_rows
                    ),
                    "title_pattern_parse_status": (
                        "LITERAL_PATTERN_MATCH" if pattern_ok else "PATTERN_MISMATCH"
                    ),
                    "treatment": "UNRESOLVED",
                    "timepoint": "UNRESOLVED",
                    "anatomical_site": "UNRESOLVED",
                    "library_batch": "UNRESOLVED",
                    "decode_status": "NOT_CONFIRMED_DO_NOT_INFER",
                }
            )


def write_cell_counts(path: Path, annotation: dict) -> None:
    fields = [
        "sample",
        "major_cell_type",
        "minor_cell_state",
        "n_cells",
        "annotation_audit_status",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        if annotation["status"] != "COMPLETE":
            writer.writerow(
                {
                    "sample": "",
                    "major_cell_type": "",
                    "minor_cell_state": "",
                    "n_cells": "",
                    "annotation_audit_status": annotation["status"],
                }
            )
            return
        for row in annotation["cell_counts"]:
            writer.writerow({**row, "annotation_audit_status": "COMPLETE"})


def write_sample_support(
    path: Path, annotation: dict, registry_titles: set[str]
) -> dict[str, int | str]:
    fields = [
        "sample_title_verbatim",
        "total_annotated_cells",
        "epithelial_major_cells",
        "myeloid_major_cells",
        "macrophage_label_cells",
        "cancer_label_cells",
        "support_status",
        "macrophage_label_rule",
        "cancer_label_rule",
    ]
    totals: Counter[str] = Counter()
    epithelial: Counter[str] = Counter()
    myeloid: Counter[str] = Counter()
    macrophage: Counter[str] = Counter()
    cancer: Counter[str] = Counter()
    observed: set[str] = set()
    if annotation["status"] == "COMPLETE":
        for row in annotation["cell_counts"]:
            sample = row["sample"]
            major = row["major_cell_type"]
            minor = row["minor_cell_state"]
            count = int(row["n_cells"])
            observed.add(sample)
            totals[sample] += count
            if major == "Epithelial cell":
                epithelial[sample] += count
            if major == "Myeloid cell":
                myeloid[sample] += count
            if major == "Myeloid cell" and minor.endswith(" Mac"):
                macrophage[sample] += count
            if major == "Epithelial cell" and "cancer" in minor.lower():
                cancer[sample] += count

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for sample in sorted(registry_titles):
            if annotation["status"] != "COMPLETE":
                status = annotation["status"]
                values = {field: "" for field in fields[1:6]}
            elif sample not in observed:
                status = "MISSING_FROM_PROCESSED_ANNOTATION"
                values = {field: "" for field in fields[1:6]}
            else:
                status = "OBSERVED_IN_PROCESSED_ANNOTATION"
                values = {
                    "total_annotated_cells": totals[sample],
                    "epithelial_major_cells": epithelial[sample],
                    "myeloid_major_cells": myeloid[sample],
                    "macrophage_label_cells": macrophage[sample],
                    "cancer_label_cells": cancer[sample],
                }
            writer.writerow(
                {
                    "sample_title_verbatim": sample,
                    **values,
                    "support_status": status,
                    "macrophage_label_rule": (
                        "major=Myeloid cell AND minor label ends with ' Mac'"
                    ),
                    "cancer_label_rule": (
                        "major=Epithelial cell AND minor label contains 'cancer'"
                    ),
                }
            )

    if annotation["status"] != "COMPLETE":
        return {"status": annotation["status"]}
    metric_values = {
        "total_annotated_cells": [totals[sample] for sample in observed & registry_titles],
        "epithelial_major_cells": [epithelial[sample] for sample in observed & registry_titles],
        "myeloid_major_cells": [myeloid[sample] for sample in observed & registry_titles],
        "macrophage_label_cells": [macrophage[sample] for sample in observed & registry_titles],
        "cancer_label_cells": [cancer[sample] for sample in observed & registry_titles],
    }
    descriptive_distribution = {}
    for name, values in metric_values.items():
        ordered = sorted(values)
        descriptive_distribution[name] = {
            "n": len(ordered),
            "min": ordered[0],
            "median": statistics.median(ordered),
            "max": ordered[-1],
            "n_zero": sum(value == 0 for value in ordered),
            "n_lt_50": sum(value < 50 for value in ordered),
            "n_lt_100": sum(value < 100 for value in ordered),
            "n_lt_200": sum(value < 200 for value in ordered),
        }
    return {
        "status": "COMPLETE",
        "registry_samples": len(registry_titles),
        "observed_samples": len(observed & registry_titles),
        "missing_samples": len(registry_titles - observed),
        "samples_with_epithelial_major_cells": sum(
            epithelial[sample] > 0 for sample in observed & registry_titles
        ),
        "samples_with_myeloid_major_cells": sum(
            myeloid[sample] > 0 for sample in observed & registry_titles
        ),
        "samples_with_macrophage_label_cells": sum(
            macrophage[sample] > 0 for sample in observed & registry_titles
        ),
        "samples_with_cancer_label_cells": sum(
            cancer[sample] > 0 for sample in observed & registry_titles
        ),
        "samples_without_explicit_cancer_label_cells": sorted(
            sample
            for sample in observed & registry_titles
            if cancer[sample] == 0
        ),
        "descriptive_distribution_not_q_thresholds": descriptive_distribution,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--annotation", type=Path)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--cell-counts", type=Path, required=True)
    parser.add_argument("--sample-support", type=Path, required=True)
    parser.add_argument("--report-json", type=Path, required=True)
    args = parser.parse_args()
    from public_support import output_directory, need
    output_names = ['inventory','cell_counts','sample_support','report_json'] if 'annotation' in vars(args) else ['inventory_out','registry_out','pairs_out','arm_summary_out','support_summary_out','audit_json_out']
    for name in output_names:
        p=getattr(args,name);output_directory(p.parent)
        need(not p.exists(),'Output already exists: '+p.name)


    rows = read_registry(args.registry)
    titles = {row["sample_title_verbatim"] for row in rows}
    patients = {row["patient_token_literal"] for row in rows}
    suffix_families = Counter()
    aliquots = Counter()
    unmatched_titles = []
    for title in sorted(titles):
        match = TITLE_RE.fullmatch(title)
        if not match:
            unmatched_titles.append(title)
            continue
        suffix_families[f"{match.group('letter')}{match.group('number')}"] += 1
        aliquots[match.group("aliquot")] += 1

    hard_failures = []
    if len(rows) != 67:
        hard_failures.append(f"EXPECTED_67_ROWS_OBSERVED_{len(rows)}")
    if len(titles) != 67:
        hard_failures.append(f"EXPECTED_67_UNIQUE_TITLES_OBSERVED_{len(titles)}")
    if len(patients) != 34:
        hard_failures.append(f"EXPECTED_34_PATIENT_TOKENS_OBSERVED_{len(patients)}")
    if unmatched_titles:
        hard_failures.append("TITLE_PATTERN_MISMATCH")
    if any(row["title_decode_confirmed"].lower() == "true" for row in rows):
        hard_failures.append("UNSUPPORTED_TITLE_DECODE_PRESENT")

    annotation = annotation_audit(args.annotation, titles)
    report = {
        "schema_version": "2.0.0",
        "status": "PASS_LITERAL_INVENTORY" if not hard_failures else "FAIL",
        "registry": {
            "sha256": sha256(args.registry),
            "samples": len(rows),
            "unique_titles": len(titles),
            "literal_patient_tokens": len(patients),
            "suffix_family_counts_no_semantic_interpretation": dict(
                sorted(suffix_families.items())
            ),
            "aliquot_token_counts_no_semantic_interpretation": dict(
                sorted(aliquots.items())
            ),
            "unmatched_titles": unmatched_titles,
        },
        "annotation": annotation,
        "analysis_fields": {
            "treatment": "UNRESOLVED",
            "timepoint": "UNRESOLVED",
            "anatomical_site": "UNRESOLVED",
            "library_batch": "UNRESOLVED",
        },
        "gates": {
            "TITLE_DECODE_CONFIRMED": False,
            "BATCH_STATUS": "UNOBSERVED",
            "BASELINE_COHORT_RECOVERABLE": "PARTIAL_NOT_ANALYSIS_READY",
            "APPLICATION": "HOLD",
            "METHOD": "MAY_CONTINUE",
        },
        "hard_failures": hard_failures,
        "interpretation_contract": [
            "P/M and numeric suffix tokens are literal identifiers only.",
            "Specimen pairs must not be counted as unique patients.",
            "A single chemistry/platform does not establish a single batch.",
            "Cell-level annotation can confirm sample-label coverage but cannot decode missing clinical metadata unless explicit fields exist.",
        ],
    }

    args.inventory.parent.mkdir(parents=True, exist_ok=True)
    args.cell_counts.parent.mkdir(parents=True, exist_ok=True)
    args.sample_support.parent.mkdir(parents=True, exist_ok=True)
    args.report_json.parent.mkdir(parents=True, exist_ok=True)
    write_inventory(args.inventory, rows)
    write_cell_counts(args.cell_counts, annotation)
    report["sample_support_summary"] = write_sample_support(
        args.sample_support, annotation, titles
    )
    annotation.pop("cell_counts", None)
    with args.report_json.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
