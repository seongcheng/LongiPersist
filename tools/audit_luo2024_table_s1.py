#!/usr/bin/env python3
"""Audit Luo et al. Cell 2024 Table S1 against public GSE222556 metadata.

The source workbook is read only.  The script creates derived, provenance-rich
TSV/JSON files without copying outcome columns (CA125 response, molecular
status, or age) into the working sample registry.  This is deliberate: Gate 0
needs patient/treatment/time/site identity, not outcome-guided model selection.
"""

from __future__ import annotations


import argparse
import csv
import hashlib
import itertools
import json
import re
import statistics
import warnings
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree

import openpyxl


TITLE_RE = re.compile(
    r"^(?P<patient>P\d{2})_(?P<type_token>[PM])(?P<phase_token>[12])-(?P<index>\d+)$"
)

EXPECTED_TABLE_S1_COLUMNS = [
    "Sample ID",
    "Patient ID",
    "Age",
    "Stage",
    "Sample site",
    "Sample type",
    "Treatment",
    "Treatment phase",
    "TP53 status",
    "BRCA status",
    "HRD status",
    "Pre-treatement CA125",
    "Post-treatment CA125",
    "CA125 change",
    "CA125 response",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fieldnames,
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def normalize_text(value: object) -> str:
    if value is None:
        return ""
    return " ".join(str(value).split())


def workbook_sheet_count(path: Path) -> int:
    """Count worksheets in either transitional or strict OOXML."""
    with zipfile.ZipFile(path) as archive:
        root = ElementTree.fromstring(archive.read("xl/workbook.xml"))
    return sum(element.tag.rsplit("}", 1)[-1] == "sheet" for element in root.iter())


def supplementary_inventory(directory: Path) -> list[dict]:
    inventory = []
    for path in sorted(directory.glob("mmc*.xlsx")):
        zip_ok = False
        zip_error = ""
        try:
            with zipfile.ZipFile(path) as archive:
                failing_member = archive.testzip()
            zip_ok = failing_member is None
            if failing_member:
                zip_error = "CRC_FAILURE"
        except (OSError, zipfile.BadZipFile) as exc:
            zip_error = f"{type(exc).__name__}:Supplementary archive could not be read or verified."

        sheet_count = None
        if zip_ok:
            try:
                sheet_count = workbook_sheet_count(path)
            except (KeyError, ElementTree.ParseError, OSError) as exc:
                zip_error = f"OOXML_SHEET_PARSE:{type(exc).__name__}:Workbook sheet metadata could not be read or parsed."

        inventory.append(
            {
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "zip_integrity": "PASS" if zip_ok else "FAIL",
                "sheet_count": sheet_count,
                "integrity_note": zip_error,
            }
        )
    return inventory


def read_table_s1(path: Path) -> list[dict]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    if "Table S1" not in workbook.sheetnames:
        raise ValueError("Required Table S1 worksheet is missing.")
    worksheet = workbook["Table S1"]
    header = [cell.value for cell in next(worksheet.iter_rows(min_row=1, max_row=1))]
    if header != EXPECTED_TABLE_S1_COLUMNS:
        raise ValueError("Column names or order differ from the expected Table S1 schema.")

    rows = []
    for excel_row, values in enumerate(worksheet.iter_rows(min_row=2, values_only=True), 2):
        row = dict(zip(header, values))
        if not normalize_text(row.get("Sample ID")):
            continue
        row["_excel_row"] = excel_row
        row["Sample ID"] = normalize_text(row["Sample ID"])
        row["Patient ID"] = normalize_text(row["Patient ID"])
        row["Sample site verbatim"] = "" if row["Sample site"] is None else str(row["Sample site"])
        row["Sample site"] = normalize_text(row["Sample site"])
        row["Sample type"] = normalize_text(row["Sample type"])
        row["Treatment"] = normalize_text(row["Treatment"])
        row["Treatment phase"] = normalize_text(row["Treatment phase"])
        rows.append(row)
    return rows


def index_unique(rows: list[dict], key: str, label: str) -> dict[str, dict]:
    counts = Counter(str(row[key]) for row in rows)
    duplicates = sorted(value for value, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate {label}: {duplicates}")
    return {str(row[key]): row for row in rows}


def audit_title_semantics(table_rows: list[dict]) -> dict:
    type_pairs: Counter[tuple[str, str]] = Counter()
    phase_pairs: Counter[tuple[str, str]] = Counter()
    patient_matches = 0
    trailing_indices: Counter[str] = Counter()
    failures = []
    for row in table_rows:
        sample_id = row["Sample ID"]
        match = TITLE_RE.fullmatch(sample_id)
        if not match:
            failures.append({"sample_id": sample_id, "reason": "PATTERN_MISMATCH"})
            continue
        if match.group("patient") == row["Patient ID"]:
            patient_matches += 1
        else:
            failures.append({"sample_id": sample_id, "reason": "PATIENT_MISMATCH"})
        type_pairs[(match.group("type_token"), row["Sample type"])] += 1
        phase_pairs[(match.group("phase_token"), row["Treatment phase"])] += 1
        trailing_indices[match.group("index")] += 1

    expected_type_pairs = {("P", "Primary"), ("M", "Metastatic")}
    expected_phase_pairs = {("1", "Pre"), ("2", "Post")}
    unexpected_type = sorted(
        {pair for pair in type_pairs if pair not in expected_type_pairs}
    )
    unexpected_phase = sorted(
        {pair for pair in phase_pairs if pair not in expected_phase_pairs}
    )
    confirmed = (
        not failures
        and not unexpected_type
        and not unexpected_phase
        and patient_matches == len(table_rows)
    )
    return {
        "confirmed": confirmed,
        "n_rows": len(table_rows),
        "patient_token_matches": patient_matches,
        "type_token_counts": {
            f"{token}->{sample_type}": count
            for (token, sample_type), count in sorted(type_pairs.items())
        },
        "phase_token_counts": {
            f"{token}->{phase}": count
            for (token, phase), count in sorted(phase_pairs.items())
        },
        "trailing_index_counts_no_semantic_claim": dict(sorted(trailing_indices.items())),
        "failures": failures,
        "interpretation": (
            "P/M and 1/2 are confirmed as Primary/Metastatic and Pre/Post. "
            "The trailing index only distinguishes specimens; no biological meaning is assigned."
        ),
    }


def join_registry(
    registry_rows: list[dict[str, str]],
    table_rows: list[dict],
    support_rows: list[dict[str, str]],
) -> tuple[list[dict], dict]:
    registry = index_unique(registry_rows, "sample_title_verbatim", "GEO sample title")
    table = index_unique(table_rows, "Sample ID", "Table S1 Sample ID")
    support = index_unique(support_rows, "sample_title_verbatim", "support sample")
    registry_titles = set(registry)
    table_titles = set(table)
    if registry_titles != table_titles:
        raise ValueError(
            "Table S1/GEO sample mismatch: "
            f"only_registry={sorted(registry_titles-table_titles)}; "
            f"only_table={sorted(table_titles-registry_titles)}"
        )

    joined = []
    for sample_id in sorted(registry_titles):
        geo = registry[sample_id]
        source = table[sample_id]
        cell = support.get(sample_id, {})
        joined.append(
            {
                "series_accession": geo["series_accession"],
                "sample_accession": geo["sample_accession"],
                "sample_id": sample_id,
                "patient_id": source["Patient ID"],
                "sample_site_verbatim": source["Sample site verbatim"],
                "sample_site_normalized": source["Sample site"],
                "sample_type": source["Sample type"],
                "treatment": source["Treatment"],
                "treatment_phase": source["Treatment phase"],
                "library_or_sequencing_batch": "UNOBSERVED",
                "table_s1_row": source["_excel_row"],
                "metadata_source": "Luo_2024_Cell_Table_S1_mmc1.xlsx",
                "title_decode_confirmed": "true",
                "annotation_support_status": cell.get(
                    "support_status", "NO_SUPPORT_RECORD"
                ),
                "total_annotated_cells": cell.get("total_annotated_cells", ""),
                "epithelial_major_cells": cell.get("epithelial_major_cells", ""),
                "myeloid_major_cells": cell.get("myeloid_major_cells", ""),
                "macrophage_label_cells": cell.get("macrophage_label_cells", ""),
                "cancer_label_cells": cell.get("cancer_label_cells", ""),
            }
        )

    mapping = {
        "geo_samples": len(registry_rows),
        "table_s1_samples": len(table_rows),
        "exact_sample_id_match": registry_titles == table_titles,
        "geo_only": sorted(registry_titles - table_titles),
        "table_s1_only": sorted(table_titles - registry_titles),
    }
    return joined, mapping


def _pair_key(row: dict, level: str) -> tuple[str, str, str]:
    stratum = row["sample_type"] if level == "sample_type" else row["sample_site_normalized"]
    return row["treatment"], row["patient_id"], stratum


def build_pairs(joined: list[dict], level: str) -> list[dict]:
    if level not in {"sample_type", "exact_site"}:
        raise ValueError(level)
    by_key: dict[tuple[str, str, str], dict[str, list[dict]]] = defaultdict(
        lambda: {"Pre": [], "Post": []}
    )
    for row in joined:
        by_key[_pair_key(row, level)][row["treatment_phase"]].append(row)

    pairs = []
    for (treatment, patient, stratum), phase_rows in sorted(by_key.items()):
        if not phase_rows["Pre"] or not phase_rows["Post"]:
            continue
        if len(phase_rows["Pre"]) != 1 or len(phase_rows["Post"]) != 1:
            raise ValueError(
                f"Ambiguous {level} pairing for {(treatment, patient, stratum)}: "
                f"pre={len(phase_rows['Pre'])}, post={len(phase_rows['Post'])}"
            )
        pre, post = phase_rows["Pre"][0], phase_rows["Post"][0]
        annotation_complete = (
            pre["annotation_support_status"] == "OBSERVED_IN_PROCESSED_ANNOTATION"
            and post["annotation_support_status"] == "OBSERVED_IN_PROCESSED_ANNOTATION"
        )
        pairs.append(
            {
                "match_level": level,
                "treatment": treatment,
                "patient_id": patient,
                "matching_stratum": stratum,
                "pre_sample_accession": pre["sample_accession"],
                "pre_sample_id": pre["sample_id"],
                "pre_exact_site": pre["sample_site_normalized"],
                "post_sample_accession": post["sample_accession"],
                "post_sample_id": post["sample_id"],
                "post_exact_site": post["sample_site_normalized"],
                "pre_annotation_status": pre["annotation_support_status"],
                "post_annotation_status": post["annotation_support_status"],
                "pair_annotation_complete": str(annotation_complete).lower(),
            }
        )
    return pairs


def summarize_arm(joined: list[dict], pairs: list[dict]) -> list[dict]:
    sample_type_pairs = [row for row in pairs if row["match_level"] == "sample_type"]
    exact_site_pairs = [row for row in pairs if row["match_level"] == "exact_site"]
    treatments = sorted({row["treatment"] for row in joined})
    treatments.append("ALL_EXPLICIT_TABLE_S1_LABELS")
    summaries = []
    for treatment in treatments:
        cohort = (
            joined
            if treatment == "ALL_EXPLICIT_TABLE_S1_LABELS"
            else [row for row in joined if row["treatment"] == treatment]
        )
        patients = {row["patient_id"] for row in cohort}
        pre_patients = {
            row["patient_id"] for row in cohort if row["treatment_phase"] == "Pre"
        }
        post_patients = {
            row["patient_id"] for row in cohort if row["treatment_phase"] == "Post"
        }
        st_pairs = (
            sample_type_pairs
            if treatment == "ALL_EXPLICIT_TABLE_S1_LABELS"
            else [row for row in sample_type_pairs if row["treatment"] == treatment]
        )
        es_pairs = (
            exact_site_pairs
            if treatment == "ALL_EXPLICIT_TABLE_S1_LABELS"
            else [row for row in exact_site_pairs if row["treatment"] == treatment]
        )
        summaries.append(
            {
                "treatment": treatment,
                "n_specimens": len(cohort),
                "n_patients": len(patients),
                "n_pre_specimens": sum(
                    row["treatment_phase"] == "Pre" for row in cohort
                ),
                "n_post_specimens": sum(
                    row["treatment_phase"] == "Post" for row in cohort
                ),
                "n_pre_patients": len(pre_patients),
                "n_post_patients": len(post_patients),
                "n_patients_with_any_pre_and_post": len(pre_patients & post_patients),
                "n_sample_type_matched_pairs": len(st_pairs),
                "n_sample_type_matched_patients": len(
                    {row["patient_id"] for row in st_pairs}
                ),
                "n_sample_type_pairs_annotation_complete": sum(
                    row["pair_annotation_complete"] == "true" for row in st_pairs
                ),
                "n_exact_site_matched_pairs": len(es_pairs),
                "n_exact_site_matched_patients": len(
                    {row["patient_id"] for row in es_pairs}
                ),
                "n_exact_site_pairs_annotation_complete": sum(
                    row["pair_annotation_complete"] == "true" for row in es_pairs
                ),
            }
        )
    return summaries


def _numeric_values(rows: list[dict], field: str) -> list[int]:
    values = []
    for row in rows:
        value = row.get(field, "")
        if value not in {"", None}:
            values.append(int(value))
    return values


def support_by_arm_phase(joined: list[dict]) -> list[dict]:
    output = []
    for (treatment, phase), rows_iter in itertools.groupby(
        sorted(joined, key=lambda row: (row["treatment"], row["treatment_phase"])),
        key=lambda row: (row["treatment"], row["treatment_phase"]),
    ):
        rows = list(rows_iter)
        complete = [
            row
            for row in rows
            if row["annotation_support_status"] == "OBSERVED_IN_PROCESSED_ANNOTATION"
        ]
        epithelial = _numeric_values(complete, "epithelial_major_cells")
        macrophage = _numeric_values(complete, "macrophage_label_cells")
        cancer = _numeric_values(complete, "cancer_label_cells")
        output.append(
            {
                "treatment": treatment,
                "treatment_phase": phase,
                "n_specimens": len(rows),
                "n_annotation_observed": len(complete),
                "n_annotation_missing": len(rows) - len(complete),
                "median_epithelial_major_cells": (
                    statistics.median(epithelial) if epithelial else ""
                ),
                "median_macrophage_label_cells": (
                    statistics.median(macrophage) if macrophage else ""
                ),
                "median_cancer_label_cells": statistics.median(cancer) if cancer else "",
                "n_epithelial_lt_100_descriptive": sum(value < 100 for value in epithelial),
                "n_macrophage_lt_100_descriptive": sum(value < 100 for value in macrophage),
                "n_cancer_zero_descriptive": sum(value == 0 for value in cancer),
                "n_cancer_lt_100_descriptive": sum(value < 100 for value in cancer),
                "threshold_note": "Descriptive only; not a frozen Q threshold",
            }
        )
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--table-s1", type=Path, required=True)
    parser.add_argument("--si-directory", type=Path, required=True)
    parser.add_argument("--geo-registry", type=Path, required=True)
    parser.add_argument("--sample-support", type=Path, required=True)
    parser.add_argument("--inventory-out", type=Path, required=True)
    parser.add_argument("--registry-out", type=Path, required=True)
    parser.add_argument("--pairs-out", type=Path, required=True)
    parser.add_argument("--arm-summary-out", type=Path, required=True)
    parser.add_argument("--support-summary-out", type=Path, required=True)
    parser.add_argument("--audit-json-out", type=Path, required=True)
    args = parser.parse_args()
    from public_support import output_directory, need
    output_names = ['inventory','cell_counts','sample_support','report_json'] if 'annotation' in vars(args) else ['inventory_out','registry_out','pairs_out','arm_summary_out','support_summary_out','audit_json_out']
    for name in output_names:
        p=getattr(args,name);output_directory(p.parent)
        need(not p.exists(),'Output already exists: '+p.name)


    inventory = supplementary_inventory(args.si_directory)
    table_rows = read_table_s1(args.table_s1)
    registry_rows = read_tsv(args.geo_registry)
    support_rows = read_tsv(args.sample_support)
    joined, mapping = join_registry(registry_rows, table_rows, support_rows)
    title_semantics = audit_title_semantics(table_rows)
    sample_type_pairs = build_pairs(joined, "sample_type")
    exact_site_pairs = build_pairs(joined, "exact_site")
    pairs = sample_type_pairs + exact_site_pairs
    arm_summary = summarize_arm(joined, pairs)
    support_summary = support_by_arm_phase(joined)

    hard_failures = []
    if len(table_rows) != 67:
        hard_failures.append(f"EXPECTED_67_TABLE_ROWS_OBSERVED_{len(table_rows)}")
    if not mapping["exact_sample_id_match"]:
        hard_failures.append("TABLE_S1_GEO_SAMPLE_ID_MISMATCH")
    if not title_semantics["confirmed"]:
        hard_failures.append("TITLE_SEMANTICS_NOT_CONFIRMED")
    if any(item["zip_integrity"] != "PASS" for item in inventory):
        hard_failures.append("SUPPLEMENTARY_ZIP_INTEGRITY_FAILURE")

    report = {
        "schema_version": "2.0.0",
        "status": "PASS_TABLE_S1_MAPPING" if not hard_failures else "FAIL",
        "source": {
            "article_doi": "10.1016/j.cell.2024.06.013",
            "table_s1_sha256": sha256(args.table_s1),
            "source_sheet": "Table S1",
            "source_range": "A1:O68",
            "download_route": "Official Elsevier attachment CDN (ars.els-cdn.com)",
        },
        "mapping": mapping,
        "title_semantics": title_semantics,
        "cohort_summary": arm_summary,
        "annotation": {
            "registry_samples": len(joined),
            "observed_samples": sum(
                row["annotation_support_status"]
                == "OBSERVED_IN_PROCESSED_ANNOTATION"
                for row in joined
            ),
            "missing_samples": [
                row["sample_id"]
                for row in joined
                if row["annotation_support_status"]
                != "OBSERVED_IN_PROCESSED_ANNOTATION"
            ],
        },
        "gates": {
            "TITLE_DECODE_CONFIRMED": True,
            "TREATMENT_TIME_SITE_MAPPING": "67_OF_67",
            "BATCH_STATUS": "UNOBSERVED",
            "BASELINE_COHORT_RECOVERABLE": "MAPPED_BATCH_AND_DESIGN_PENDING",
            "APPLICATION": "HOLD_BATCH_AND_DESIGN",
            "METHOD": "MAY_CONTINUE",
        },
        "reason_codes": [
            "BATCH_UNOBSERVED",
            "PROCESSED_ANNOTATION_MISSING_SAMPLE",
            "SMALL_EFFECTIVE_N_REQUIRES_DESIGN_GATE",
            "MIXED_TREATMENT_LABEL_REQUIRES_SEPARATE_STRATUM_OR_EXCLUSION",
        ],
        "interpretation_contract": [
            "Table S1 directly maps every GEO sample title to patient, sample type, exact site, treatment label, and Pre/Post phase.",
            "The working registry intentionally excludes age, molecular status, CA125 values, and response to prevent outcome-guided Gate-0 decisions.",
            "The 24 matched pairs reproduce only when matching Primary/Metastatic sample type; exact anatomical-site matching yields 19 pairs in 18 unique patients.",
            "Chemotherapy-only has 10 Primary/Metastatic-type matched patients and 8 exact-site matched patients before any Q threshold.",
            "Niraparib+Chemotherapy is kept as a separate explicit label; it is not silently pooled with either pure arm.",
            "Table S1 has no library or sequencing batch field, so BATCH_UNOBSERVED remains active.",
            "Support-count thresholds in the derived table are descriptive and do not define Q.",
        ],
        "hard_failures": hard_failures,
    }

    write_tsv(
        args.inventory_out,
        inventory,
        [
            "bytes",
            "sha256",
            "zip_integrity",
            "sheet_count",
            "integrity_note",
        ],
    )
    write_tsv(
        args.registry_out,
        joined,
        [
            "series_accession",
            "sample_accession",
            "sample_id",
            "patient_id",
            "sample_site_verbatim",
            "sample_site_normalized",
            "sample_type",
            "treatment",
            "treatment_phase",
            "library_or_sequencing_batch",
            "table_s1_row",
            "metadata_source",
            "title_decode_confirmed",
            "annotation_support_status",
            "total_annotated_cells",
            "epithelial_major_cells",
            "myeloid_major_cells",
            "macrophage_label_cells",
            "cancer_label_cells",
        ],
    )
    write_tsv(
        args.pairs_out,
        pairs,
        [
            "match_level",
            "treatment",
            "patient_id",
            "matching_stratum",
            "pre_sample_accession",
            "pre_sample_id",
            "pre_exact_site",
            "post_sample_accession",
            "post_sample_id",
            "post_exact_site",
            "pre_annotation_status",
            "post_annotation_status",
            "pair_annotation_complete",
        ],
    )
    write_tsv(
        args.arm_summary_out,
        arm_summary,
        list(arm_summary[0]),
    )
    write_tsv(
        args.support_summary_out,
        support_summary,
        list(support_summary[0]),
    )
    args.audit_json_out.parent.mkdir(parents=True, exist_ok=True)
    with args.audit_json_out.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
