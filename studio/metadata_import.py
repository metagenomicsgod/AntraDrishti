"""Smart metadata-table import for AntraDrishti Studio.

The importer deliberately uses only the Python standard library so Studio can
read CSV/TSV and modern Excel (.xlsx) files in a fresh WSL installation.
"""

from __future__ import annotations

import csv
import re
import zipfile
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET


METADATA_FIELDS = [
    "sample_id", "group", "subject_id", "timepoint", "control_type",
    "disease_stage", "drug_sensitivity", "treatment_phase", "regimen",
    "antibiotic_history", "age", "sex", "bmi", "collection_date",
    "storage_temperature", "extraction_kit", "extraction_batch",
    "library_batch", "sequencing_run", "notes",
]

ALIASES = {
    "sample_id": {"sample", "sample id", "sample name", "sampleid", "specimen", "specimen id", "name"},
    "barcode": {"barcode", "barcode id", "ion barcode", "ioncode", "ion code", "index", "index id"},
    "group": {"group", "cohort", "condition", "phenotype", "case control", "category", "arm", "treatment group"},
    "subject_id": {"subject", "subject id", "patient", "patient id", "participant", "participant id", "individual", "biological sample"},
    "timepoint": {"timepoint", "time point", "visit", "visit number", "sampling time", "collection time"},
    "control_type": {"control type", "control", "material type", "sample type"},
    "disease_stage": {"disease stage", "stage", "disease status", "diagnosis"},
    "drug_sensitivity": {"drug sensitivity", "resistance", "drug resistance", "dst"},
    "treatment_phase": {"treatment phase", "phase"},
    "regimen": {"regimen", "treatment", "therapy"},
    "antibiotic_history": {"antibiotic history", "antibiotics", "prior antibiotics"},
    "age": {"age", "age years", "age in years"},
    "sex": {"sex", "gender"},
    "bmi": {"bmi", "body mass index"},
    "collection_date": {"collection date", "sample date", "sampling date", "date collected"},
    "storage_temperature": {"storage temperature", "storage temp", "temperature"},
    "extraction_kit": {"extraction kit", "dna extraction kit", "kit"},
    "extraction_batch": {"extraction batch", "dna extraction batch"},
    "library_batch": {"library batch", "library preparation batch", "library prep batch"},
    "sequencing_run": {"sequencing run", "run", "run id", "chip", "chip id"},
    "notes": {"notes", "note", "comments", "comment"},
    "marker_type": {"marker", "marker type", "assay", "pool", "panel", "library type", "analysis branch"},
}

COMBINED_PANEL_MODE = "combined_16s_target_panel"
LEGACY_COMBINED_PANEL_MODE = "_".join(("ion", "ampliseq", "microbiome", "health"))


def canonical_analysis_mode(mode: Any) -> str:
    value = str(mode or "").strip()
    return COMBINED_PANEL_MODE if value == LEGACY_COMBINED_PANEL_MODE else value


def normalized(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", " ", str(value or "").strip().lower()).strip()


def slug(value: Any) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "-", str(value or "").strip()).strip("-.")
    return cleaned[:80]


def _column_index(reference: str) -> int:
    letters = re.match(r"[A-Z]+", reference.upper())
    value = 0
    for char in letters.group(0) if letters else "A":
        value = value * 26 + ord(char) - 64
    return value - 1


def _xlsx_rows(path: Path) -> list[list[str]]:
    with zipfile.ZipFile(path) as book:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in book.namelist():
            root = ET.fromstring(book.read("xl/sharedStrings.xml"))
            for item in root:
                shared.append("".join(node.text or "" for node in item.iter() if node.tag.endswith("}t")))

        workbook = ET.fromstring(book.read("xl/workbook.xml"))
        relationships = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        targets = {rel.attrib["Id"]: rel.attrib["Target"] for rel in relationships}
        sheets = [node for node in workbook.iter() if node.tag.endswith("}sheet")]
        candidates: list[list[list[str]]] = []
        for sheet in sheets:
            rel_id = next((v for k, v in sheet.attrib.items() if k.endswith("}id")), "")
            target = targets.get(rel_id, "")
            if not target:
                continue
            member = target.lstrip("/")
            if not member.startswith("xl/"):
                member = "xl/" + member
            xml = ET.fromstring(book.read(member))
            rows: list[list[str]] = []
            for row_node in (node for node in xml.iter() if node.tag.endswith("}row")):
                values: dict[int, str] = {}
                for cell in (node for node in row_node if node.tag.endswith("}c")):
                    index = _column_index(cell.attrib.get("r", "A1"))
                    kind = cell.attrib.get("t", "")
                    value_node = next((node for node in cell.iter() if node.tag.endswith("}v")), None)
                    if kind == "inlineStr":
                        value = "".join(node.text or "" for node in cell.iter() if node.tag.endswith("}t"))
                    else:
                        value = value_node.text if value_node is not None and value_node.text else ""
                        if kind == "s" and value.isdigit() and int(value) < len(shared):
                            value = shared[int(value)]
                    values[index] = value.strip()
                if values:
                    rows.append([values.get(index, "") for index in range(max(values) + 1)])
            if rows:
                candidates.append(rows)
        if not candidates:
            raise ValueError("The Excel workbook contains no readable worksheet rows.")
        return max(candidates, key=lambda rows: _header_score(rows)[0])


def _text_rows(path: Path) -> list[list[str]]:
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    sample = text[:8192]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
    except csv.Error:
        dialect = csv.excel_tab if "\t" in sample else csv.excel
    return [[cell.strip() for cell in row] for row in csv.reader(text.splitlines(), dialect) if any(cell.strip() for cell in row)]


def read_table(path: Path) -> list[list[str]]:
    suffix = path.suffix.lower()
    if suffix == ".xlsx":
        return _xlsx_rows(path)
    if suffix == ".xls":
        raise ValueError("Legacy .xls is not supported safely. In Excel choose Save As > Excel Workbook (.xlsx), then import it again.")
    return _text_rows(path)


def _canonical_header(value: str) -> str | None:
    key = normalized(value)
    for field, aliases in ALIASES.items():
        if key == normalized(field) or key in aliases:
            return field
    return None


def _header_score(rows: list[list[str]]) -> tuple[int, int]:
    best = (0, 0)
    for index, row in enumerate(rows[:25]):
        mapped = {_canonical_header(cell) for cell in row}
        score = len(mapped - {None})
        if "sample_id" in mapped or "barcode" in mapped:
            score += 3
        if score > best[0]:
            best = (score, index)
    return best


def parse_table(path: Path) -> tuple[list[dict[str, str]], list[str], list[str]]:
    rows = read_table(path)
    score, header_index = _header_score(rows)
    if score < 4:
        raise ValueError("Could not identify a Sample or Barcode column in the metadata sheet.")
    header = rows[header_index]
    mapped = [_canonical_header(cell) for cell in header]
    recognized = [field for field in mapped if field]
    parsed: list[dict[str, str]] = []
    for values in rows[header_index + 1:]:
        record: dict[str, str] = {}
        for index, field in enumerate(mapped):
            if field and index < len(values) and str(values[index]).strip():
                record[field] = str(values[index]).strip()
        if record.get("sample_id") or record.get("barcode"):
            parsed.append(record)
    if not parsed:
        raise ValueError("No metadata records were found below the detected header row.")
    ignored = [cell for cell, field in zip(header, mapped) if cell and not field]
    return parsed, sorted(set(recognized)), ignored


def _label_parts(label: str, ion_mode: bool = False) -> tuple[str, str, str, bool, str]:
    label = label.strip()
    match = re.match(r"^(.+?)\s*[\(\[]\s*([^\)\]]+)\s*[\)\]]$", label)
    if not match:
        return slug(label), slug(label), "", False, ""
    subject = match.group(1).strip()
    group = match.group(2).strip()
    if ion_mode:
        marker = marker_value(group)
        if normalized(group) in {"t", "target", "target species", "species"}:
            marker = "target_species"
        elif normalized(group) in {"s", "16s", "16 s", "16s rrna"}:
            marker = "16s"
        if marker:
            return slug(subject), subject, "", False, marker
    return slug(f"{subject}-{group}"), subject, group, True, ""


def _barcode(value: Any) -> str:
    match = re.search(r"(\d+)", str(value or ""))
    return str(int(match.group(1))) if match else ""


def barcode_from_path(path: str) -> str:
    name = Path(path.replace("\\", "/")).name
    for pattern in (r"IonCode[_-]?0*(\d+)", r"barcode[_-]?0*(\d+)", r"index[_-]?0*(\d+)"):
        match = re.search(pattern, name, flags=re.IGNORECASE)
        if match:
            return str(int(match.group(1)))
    return ""


def marker_value(value: str) -> str:
    key = normalized(value)
    if "target" in key or "species" in key:
        return "target_species"
    if "16s" in key or "rrna" in key:
        return "16s"
    return ""


def control_value(value: str) -> str:
    key = normalized(value)
    if any(token in key for token in ("negative", "blank", "ntc", "no template")):
        return "negative_control"
    if any(token in key for token in ("positive", "mock")):
        return "positive_control"
    if "technical" in key or "replicate" in key:
        return "technical_replicate"
    return "sample"


def import_metadata(path: Path, sequence_files: list[dict[str, Any]], analysis_mode: str = "") -> dict[str, Any]:
    analysis_mode = canonical_analysis_mode(analysis_mode)
    source_rows, columns, ignored = parse_table(path)
    by_barcode: dict[str, list[int]] = {}
    by_sample: dict[str, list[int]] = {}
    updated = [dict(item) for item in sequence_files]
    for index, item in enumerate(updated):
        path_value = str(item.get("path", ""))
        barcode = _barcode(item.get("barcode")) or barcode_from_path(path_value)
        if barcode:
            by_barcode.setdefault(barcode, []).append(index)
        existing = normalized(item.get("sample_id"))
        if existing:
            by_sample.setdefault(existing, []).append(index)

    metadata_by_id: dict[str, dict[str, str]] = {}
    matched_files: set[int] = set()
    warnings: list[str] = []
    inferred_groups = 0
    inferred_pools = 0
    unmatched_rows: list[str] = []
    for source in source_rows:
        label = source.get("sample_id", "") or f"barcode-{_barcode(source.get('barcode'))}"
        sample_id, subject, inferred_group, inferred, label_marker = _label_parts(
            label, analysis_mode == COMBINED_PANEL_MODE
        )
        barcode = _barcode(source.get("barcode"))
        indexes = by_barcode.get(barcode, []) if barcode else by_sample.get(normalized(label), [])
        if not indexes:
            unmatched_rows.append(label)
            continue
        if inferred and not source.get("group"):
            inferred_groups += 1
        record = {field: str(source.get(field, "")).strip() for field in METADATA_FIELDS}
        record["sample_id"] = sample_id
        record["subject_id"] = record["subject_id"] or subject or sample_id
        record["group"] = record["group"] or inferred_group
        record["control_type"] = control_value(record["control_type"])
        if label != sample_id and not record["notes"] and not label_marker:
            record["notes"] = f"Imported label: {label}"
        existing_record = metadata_by_id.setdefault(sample_id, record)
        for key, value in record.items():
            if not value:
                continue
            if key == "notes" and existing_record.get("notes") and value not in existing_record["notes"]:
                existing_record["notes"] += " | " + value
            else:
                existing_record[key] = value
        marker = marker_value(source.get("marker_type", "")) or label_marker
        if label_marker:
            inferred_pools += 1
        for index in indexes:
            updated[index]["sample_id"] = sample_id
            if barcode:
                updated[index]["barcode"] = barcode
            if marker:
                updated[index]["marker_type"] = marker
            matched_files.add(index)

    if unmatched_rows:
        warnings.append("Metadata rows not matched to sequence files: " + ", ".join(unmatched_rows[:12]) + (" ..." if len(unmatched_rows) > 12 else ""))
    unmatched_files = [Path(str(item.get("path", "")).replace("\\", "/")).name for index, item in enumerate(updated) if index not in matched_files]
    if unmatched_files:
        warnings.append(f"{len(unmatched_files)} sequence file(s) have no matching metadata row.")
    if inferred_groups:
        warnings.append(f"Inferred subject and group from parenthesized labels for {inferred_groups} row(s); review T/S or other codes before analysis.")
    if inferred_pools:
        warnings.append(f"Assigned {inferred_pools} combined-panel libraries to Target Species (T) or 16S (S) from their sample labels.")
    if ignored:
        warnings.append("Unrecognized columns were left unchanged: " + ", ".join(ignored[:10]))
    metadata = list(metadata_by_id.values())
    field_counts = {
        field: sum(bool(str(row.get(field, "")).strip()) for row in metadata)
        for field in ("group", "subject_id", "timepoint", "control_type", "notes")
    }
    if metadata and field_counts["group"] == 0:
        warnings.append(
            "Group is blank for every matched biological sample. T/S identifies assay branches, not comparison groups; "
            "add the real cohort labels only when comparative statistics are required."
        )
    ion_pairing = {"complete_samples": 0, "incomplete_samples": []}
    if analysis_mode == COMBINED_PANEL_MODE:
        markers_by_sample: dict[str, set[str]] = {}
        for index in matched_files:
            item = updated[index]
            sample = str(item.get("sample_id", "")).strip()
            marker = marker_value(str(item.get("marker_type", "")))
            if sample and marker:
                markers_by_sample.setdefault(sample, set()).add(marker)
        required = {"16s", "target_species"}
        ion_pairing["complete_samples"] = sum(markers == required for markers in markers_by_sample.values())
        ion_pairing["incomplete_samples"] = [
            {"sample_id": sample, "present": sorted(markers), "missing": sorted(required - markers)}
            for sample, markers in sorted(markers_by_sample.items()) if markers != required
        ]
        if ion_pairing["incomplete_samples"]:
            labels = ", ".join(item["sample_id"] for item in ion_pairing["incomplete_samples"])
            warnings.append(f"Incomplete combined-panel T/S library pair for biological sample(s): {labels}.")
    return {
        "metadata": metadata,
        "sequence_files": updated,
        "matched_files": len(matched_files),
        "total_files": len(updated),
        "matched_samples": len(metadata_by_id),
        "columns": columns,
        "field_counts": field_counts,
        "ion_pairing": ion_pairing,
        "warnings": warnings,
    }
