#!/usr/bin/env python3
"""Create machine-readable provenance and a human-readable pipeline report."""

from __future__ import annotations

import argparse
import base64
import csv
import html
import json
import mimetypes
import re
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

from gmp_modes import (
    COMBINED_PANEL_MODE,
    LEGACY_COMBINED_PANEL_MODE,
    canonical_analysis_mode,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ION_PANEL_CONTEXT = PROJECT_ROOT / "references" / "ion_target_species" / "panel_species_context.tsv"
ION_PANEL_REFERENCES = PROJECT_ROOT / "references" / "ion_target_species" / "panel_species_references.tsv"


def _canonicalize_report_payload(value):
    """Remove retired public assay names from copied report/provenance fields."""
    if isinstance(value, dict):
        return {key: _canonicalize_report_payload(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_canonicalize_report_payload(item) for item in value]
    if isinstance(value, str):
        return (
            value.replace(LEGACY_COMBINED_PANEL_MODE, COMBINED_PANEL_MODE)
            .replace("Ion " + "AmpliSeq Microbiome Health", "Combined 16S Community and Target Panel")
            .replace("Ion " + "AmpliSeq", "Combined 16S Community and Target Panel")
        )
    return value


def _portable_mime(path: Path) -> str:
    """Return a browser-safe media type for an embedded report asset."""
    overrides = {
        ".html": "text/html;charset=utf-8",
        ".json": "application/json;charset=utf-8",
        ".tsv": "text/tab-separated-values;charset=utf-8",
        ".csv": "text/csv;charset=utf-8",
        ".txt": "text/plain;charset=utf-8",
    }
    return overrides.get(path.suffix.lower(), mimetypes.guess_type(path.name)[0] or "application/octet-stream")


def render_portable_html(document: str, results_dir: Path) -> str:
    """Embed report dashboards and linked result tables in one portable HTML.

    The standard report intentionally uses relative files so a complete results
    directory remains inspectable.  This companion representation embeds every
    available iframe as ``srcdoc`` and makes linked local evidence downloadable
    from in-memory blobs.  External literature links remain ordinary URLs.
    """
    root = results_dir.resolve()

    def safe_asset(relative: str) -> Path | None:
        if not relative or relative.startswith(("#", "data:", "http:", "https:", "mailto:", "javascript:")):
            return None
        candidate = (root / urllib.parse.unquote(relative.split("#", 1)[0].split("?", 1)[0])).resolve()
        try:
            candidate.relative_to(root)
        except ValueError:
            return None
        return candidate if candidate.is_file() else None

    iframe_pattern = re.compile(
        r'<iframe(?P<before>[^>]*?)\s+src="(?P<src>[^"]+)"(?P<after>[^>]*)></iframe>',
        flags=re.IGNORECASE,
    )

    def embed_iframe(match: re.Match[str]) -> str:
        source = match.group("src")
        asset = safe_asset(source)
        if asset is None:
            return match.group(0)
        child = asset.read_text(encoding="utf-8", errors="replace")
        # Child dashboards are generated as self-contained HTML.  A base tag
        # retains useful relative-link semantics when the portable report is
        # opened beside a full results folder.
        base = str(Path(source).parent).replace("\\", "/").rstrip("/") + "/"
        child = re.sub(
            r"(<head(?:\s[^>]*)?>)",
            lambda item: item.group(1) + f'<base href="{html.escape(base, quote=True)}">',
            child,
            count=1,
            flags=re.IGNORECASE,
        )
        attrs = f'{match.group("before")} data-embedded-source="{html.escape(source, quote=True)}" srcdoc="{html.escape(child, quote=True)}"{match.group("after")}'
        return f"<iframe{attrs}></iframe>"

    portable = iframe_pattern.sub(embed_iframe, document)
    embedded_assets: dict[str, dict[str, str]] = {}
    href_pattern = re.compile(r'href="(?P<href>[^"]+)"', flags=re.IGNORECASE)

    def embed_link(match: re.Match[str]) -> str:
        source = match.group("href")
        asset = safe_asset(source)
        if asset is None:
            return match.group(0)
        embedded_assets.setdefault(source, {
            "name": asset.name,
            "mime": _portable_mime(asset),
            "base64": base64.b64encode(asset.read_bytes()).decode("ascii"),
        })
        return f'href="#" data-portable-asset="{html.escape(source, quote=True)}"'

    portable = href_pattern.sub(embed_link, portable)
    portable = portable.replace(
        "Open complete MultiQC report", "Download embedded MultiQC report"
    )
    asset_json = json.dumps(embedded_assets, separators=(",", ":")).replace("</", "<\\/")
    portable_runtime = f"""<script>
window.ANTRADRISHTI_PORTABLE_ASSETS={asset_json};
document.addEventListener('click',event=>{{
  const link=event.target.closest('[data-portable-asset]'); if(!link)return;
  event.preventDefault(); const key=link.dataset.portableAsset,asset=window.ANTRADRISHTI_PORTABLE_ASSETS[key]; if(!asset)return;
  const binary=atob(asset.base64),bytes=new Uint8Array(binary.length); for(let i=0;i<binary.length;i++)bytes[i]=binary.charCodeAt(i);
  const url=URL.createObjectURL(new Blob([bytes],{{type:asset.mime}}));
  const download=document.createElement('a'); download.href=url; download.download=asset.name;
  document.body.append(download); download.click(); download.remove();
  setTimeout(()=>URL.revokeObjectURL(url),60000);
}});
</script>"""
    portable = portable.replace(
        "<body>",
        '<body><div class="portable-notice"><strong>Portable AntraDrishti report</strong><span>Interactive dashboards and supporting result tables are embedded in this file. External literature links require internet access.</span></div>',
        1,
    )
    portable = portable.replace(
        "</style>",
        ".portable-notice{display:flex;justify-content:center;gap:.75rem;flex-wrap:wrap;padding:.65rem 1rem;background:#fff3cf;border-bottom:1px solid #e3c56b;color:#563b00;font-size:.82rem}.portable-notice span{opacity:.85}</style>",
        1,
    )
    return portable.replace("</body>", portable_runtime + "</body>", 1)


SUMMARY_PATTERNS = (
    "validation_summary*.json", "routing_summary*.json",
    "taxonomy_consensus_summary*.json", "target_species_import_summary*.json",
    "*statistics_summary*.json", "*contaminant_summary*.json",
    "*functional_summary*.json", "*diversity_summary*.json", "phylogeny_view_summary*.json",
    "mock_quality_summary*.json", "ancombc2_summary*.json", "run_provenance*.json", "database_manifest_validation*.json",
    "panel_detection_summary*.json",
    "target_species_mapping_summary*.json", "ion_target_reference_validation*.json",
    "taxonomy_abundance_summary*.json", "orientation_summary*.json",
    "group_summary*.json", "*longitudinal_summary*.json",
)


def _number(value: object) -> float:
    try:
        return float(value or 0)
    except (TypeError, ValueError):
        return 0.0


def _collect_fastq_qc(outdir: Path) -> dict:
    # FINAL_PROVENANCE_REPORT receives MultiQC's data directory as a staged
    # process input, where it appears at the work-directory root. Direct report
    # regeneration instead sees the published multiqc/ hierarchy. Discover the
    # table in either layout so report generation is not coupled to staging.
    candidates = sorted(outdir.rglob("multiqc_fastqc.txt"))
    if not candidates:
        return {}
    fastqc = candidates[0]
    with fastqc.open(newline="", encoding="utf-8-sig") as handle:
        source_rows = list(csv.DictReader(handle, delimiter="\t"))
    module_names = [
        "basic_statistics", "per_base_sequence_quality", "per_sequence_quality_scores",
        "per_base_sequence_content", "per_sequence_gc_content", "per_base_n_content",
        "sequence_length_distribution", "sequence_duplication_levels",
        "overrepresented_sequences", "adapter_content",
    ]
    rows = []
    for source in source_rows:
        statuses = [str(source.get(name, "")).lower() for name in module_names]
        records = _number(source.get("Total Sequences"))
        length = _number(source.get("avg_sequence_length") or source.get("Sequence length"))
        deduplicated = _number(source.get("total_deduplicated_percentage"))
        rows.append({
            "sample": source.get("Sample", ""),
            "filename": source.get("Filename", ""),
            "records": int(records),
            "read_length": length,
            "gc_percent": _number(source.get("%GC")),
            "duplicate_percent": max(0.0, 100.0 - deduplicated),
            "pass": statuses.count("pass"),
            "warn": statuses.count("warn"),
            "fail": statuses.count("fail"),
        })
    total_records = sum(row["records"] for row in rows)
    total_bases = sum(row["records"] * row["read_length"] for row in rows)
    weighted = max(total_records, 1)
    return {
        "files": len(rows),
        "total_records": total_records,
        "total_bases": total_bases,
        "mean_gc_percent": sum(row["gc_percent"] * row["records"] for row in rows) / weighted,
        "mean_duplicate_percent": sum(row["duplicate_percent"] * row["records"] for row in rows) / weighted,
        "failed_modules": sum(row["fail"] for row in rows),
        "rows": rows,
    }


def _clean_library_sample(value: str) -> str:
    """Return the biological sample represented by an assay library id."""
    for suffix in ("_TARGET_SPECIES", "_16S", "-TARGET_SPECIES", "-16S"):
        if value.upper().endswith(suffix):
            return value[:-len(suffix)]
    return value


def _read_numeric_matrix(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        samples = list(reader.fieldnames or [])[1:]
        rows = []
        for source in reader:
            feature = str(source.get("feature_id", "")).strip()
            if not feature:
                continue
            rows.append({
                "feature": feature,
                "values": {sample: _number(source.get(sample)) for sample in samples},
            })
    return samples, rows


def _canonical_species(value: object) -> str:
    text = re.sub(r"\([^)]*\)", " ", str(value or ""))
    text = re.sub(r"^(?:s__|species[:=_ -]*)", "", text.strip(), flags=re.I)
    return re.sub(r"\s+", " ", text).strip().lower()


def _load_ion_panel_context() -> list[dict]:
    """Load the frozen, non-diagnostic MHRA organism-context catalogue."""
    if not ION_PANEL_CONTEXT.exists():
        return []
    with ION_PANEL_CONTEXT.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        row["panel_order"] = int(_number(row.get("panel_order")))
    return rows


def _load_ion_panel_references() -> dict[str, list[dict]]:
    """Load direct, manually verified organism-role citations keyed by species."""
    references: dict[str, list[dict]] = {}
    if not ION_PANEL_REFERENCES.exists():
        return references
    with ION_PANEL_REFERENCES.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            species = _canonical_species(row.get("species"))
            pmid = str(row.get("pmid", "")).strip()
            citation = str(row.get("citation", "")).strip()
            if not species or not citation or not pmid.isdigit():
                continue
            references.setdefault(species, []).append({
                "citation": citation,
                "pmid": pmid,
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                "supported_statement": str(row.get("supported_statement", "")).strip(),
            })
    return references


def _ion_role_evidence_url(row: dict) -> str:
    """Build a reproducible PubMed search tied to the displayed role statement."""
    species = str(row.get("species", "")).strip()
    evidence_text = f"{row.get('ecological_role', '')} {row.get('reported_research_context', '')}"
    stopwords = {
        "and", "or", "the", "with", "from", "into", "associated", "association",
        "research", "context", "human", "gut", "microbiome", "organism", "bacterium",
        "bacterial", "commensal", "established", "potential", "clinical",
    }
    terms = []
    for token in re.findall(r"[A-Za-z][A-Za-z-]{3,}", evidence_text.lower()):
        if token not in stopwords and token not in terms:
            terms.append(token)
        if len(terms) == 8:
            break
    role_clause = " OR ".join(f'"{term}"' for term in terms) or '"microbiome"'
    query = f'"{species}"[Title/Abstract] AND ({role_clause})'
    return "https://pubmed.ncbi.nlm.nih.gov/?term=" + urllib.parse.quote_plus(query)


def _collect_ion_assay(outdir: Path) -> dict:
    """Collect compact, report-ready evidence for the paired Ion assay."""
    raw_candidates = sorted(outdir.rglob("target_species_raw_counts.tsv"))
    wide_candidates = sorted(outdir.rglob("target_species_wide.tsv"))
    read_candidates = sorted(outdir.rglob("sample_read_totals.tsv"))
    if not raw_candidates:
        return {}

    libraries, raw_rows = _read_numeric_matrix(raw_candidates[0])
    normalized_rows = []
    if wide_candidates:
        _, normalized_rows = _read_numeric_matrix(wide_candidates[0])

    sample_totals = {library: 0.0 for library in libraries}
    sample_detected = {library: 0 for library in libraries}
    species_rows = []
    normalized_by_species = {row["feature"]: row["values"] for row in normalized_rows}
    for row in raw_rows:
        values = row["values"]
        total = sum(values.values())
        detections = sum(1 for value in values.values() if value > 0)
        for library, value in values.items():
            sample_totals[library] += value
            if value > 0:
                sample_detected[library] += 1
        species_rows.append({
            "species": row["feature"],
            "total_reads": int(total),
            "samples_detected": detections,
            "raw": values,
            "normalized": normalized_by_species.get(row["feature"], {}),
        })
    species_rows.sort(key=lambda row: (row["total_reads"], row["samples_detected"]), reverse=True)

    observed = {_canonical_species(row["species"]): row for row in species_rows}
    panel_context = []
    panel_references = _load_ion_panel_references()
    panel_labels_absent_from_matrix = []
    for source in _load_ion_panel_context():
        evidence = observed.get(_canonical_species(source.get("species")), {})
        if not evidence:
            panel_labels_absent_from_matrix.append(str(source.get("species", "")))
        raw_values = evidence.get("raw", {})
        normalized_values = evidence.get("normalized", {})
        panel_context.append({
            **source,
            "total_reads": int(_number(evidence.get("total_reads"))),
            "samples_detected": int(_number(evidence.get("samples_detected"))),
            "detected": _number(evidence.get("total_reads")) > 0,
            "sample_reads": {
                _clean_library_sample(library): int(_number(raw_values.get(library)))
                for library in libraries
            },
            "sample_abundance": {
                _clean_library_sample(library): _number(normalized_values.get(library))
                for library in libraries
            },
            "references": panel_references.get(_canonical_species(source.get("species")), []),
        })
    panel_context.sort(key=lambda row: (not row["detected"], -row["total_reads"], row["panel_order"]))

    reads_16s = {}
    if read_candidates:
        with read_candidates[0].open(newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                sample = _clean_library_sample(str(row.get("sample_id", "")))
                reads_16s[sample] = int(_number(row.get("feature_table_read_count")))

    top_species = species_rows[:12]
    sample_rows = []
    for library in libraries:
        sample = _clean_library_sample(library)
        ranked = sorted(
            ((row["feature"], row["values"].get(library, 0.0)) for row in raw_rows),
            key=lambda item: item[1], reverse=True,
        )
        sample_rows.append({
            "sample": sample,
            "target_library": library,
            "target_mapped_reads": int(sample_totals[library]),
            "target_species_detected": sample_detected[library],
            "leading_target": ranked[0][0] if ranked and ranked[0][1] > 0 else "None",
            "leading_target_reads": int(ranked[0][1]) if ranked else 0,
            "feature_table_reads_16s": reads_16s.get(sample, 0),
        })
    sample_rows.sort(key=lambda row: (int(row["sample"]) if row["sample"].isdigit() else 10**9, row["sample"]))

    return {
        "target_libraries": len(libraries),
        "catalogue_species": len(panel_context) or len(raw_rows),
        "matrix_species": len(raw_rows),
        "manufacturer_panel_claim": 73,
        "species_with_read_support": sum(1 for row in species_rows if row["total_reads"] > 0),
        "target_mapped_reads": int(sum(sample_totals.values())),
        "feature_table_reads_16s": int(sum(reads_16s.values())),
        "samples": sample_rows,
        "top_species": top_species,
        "panel_context": panel_context,
        "panel_labels_absent_from_matrix": panel_labels_absent_from_matrix,
        "heatmap_samples": [_clean_library_sample(value) for value in libraries],
        "heatmap_libraries": libraries,
    }


def _is_backup(path: Path, outdir: Path) -> bool:
    """Saved copies of earlier reports must never feed the current report."""
    return any(part.startswith("report_backup") for part in path.relative_to(outdir).parts[:-1])


def collect(outdir: Path) -> dict:
    files = [p for p in outdir.rglob("*") if p.is_file()]
    summaries = []
    seen = set()
    seen_payloads = set()
    for pattern in SUMMARY_PATTERNS:
        for match in sorted(outdir.rglob(pattern)):
            if _is_backup(match, outdir):
                continue
            resolved = match.resolve()
            if resolved in seen:
                continue
            seen.add(resolved)
            try:
                data = json.loads(match.read_text(encoding="utf-8"))
            except (OSError, UnicodeError, json.JSONDecodeError):
                data = "unreadable"
            fingerprint = json.dumps(data, sort_keys=True) if isinstance(data, (dict, list)) else None
            if fingerprint and fingerprint in seen_payloads:
                continue
            if fingerprint:
                seen_payloads.add(fingerprint)
            summaries.append({"file": str(match.relative_to(outdir)), "data": data})
    return {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "output_directory": str(outdir.resolve()),
        "file_count": len(files),
        "summaries": summaries,
        "fastq_qc": _collect_fastq_qc(outdir),
        "ion_assay": _collect_ion_assay(outdir),
    }


def _esc(value: object) -> str:
    return html.escape("—" if value is None or value == "" else str(value))


def _fmt(value: object) -> str:
    if isinstance(value, float):
        return f"{value:.4g}"
    if isinstance(value, bool):
        return "Yes" if value else "No"
    return _esc(value)


def _format_group_sizes(value: object) -> str:
    """Render group-size summaries from mapping- or row-shaped JSON."""
    if isinstance(value, dict):
        return ", ".join(f"{key}: {count}" for key, count in value.items()) or "—"
    if isinstance(value, list):
        rendered = []
        for item in value:
            if isinstance(item, dict):
                label = item.get("group") or item.get("name") or item.get("label")
                count = item.get("size") if "size" in item else item.get("count")
                rendered.append(f"{label}: {count}" if label is not None else str(item))
            else:
                rendered.append(str(item))
        return ", ".join(rendered) or "—"
    return str(value) if value not in (None, "") else "—"


SEPP_CITATION = ("Janssen S, et al. Phylogenetic placement of exact amplicon sequences improves associations "
                 "with clinical information. mSystems 2018;3:e00021-18.")
DENOVO_CITATION = ("Katoh K, Standley DM. MAFFT. Mol Biol Evol 2013;30:772-780; Price MN, et al. "
                   "FastTree 2. PLoS One 2010;5:e9490.")


def phylogeny_section(view: dict) -> str:
    """Phylogenetic tree (real tree, QC, methods text) followed by the taxonomy hierarchy views."""
    qc = view.get("tree_qc") or {}
    fig = view.get("tree_figure") or {}
    hierarchy = f"""<section aria-labelledby="taxonomy-hierarchy"><h2 id="taxonomy-hierarchy">Taxonomy hierarchy</h2>
        <div class="panel"><p class="note">Built from the taxonomic names, not from sequence similarity: rank-aligned rectangular and circular dendrograms plus an abundance-weighted Krona view · {_fmt(view.get('named_tips', view.get('tips')))} classified ASVs. Use the phylogenetic tree above for evolutionary relationships.</p>
        <iframe class="tree-view" title="Interactive taxonomy hierarchy" src="16s/phylogeny_view/phylogeny_tree.html" loading="lazy"></iframe>
        <p><a href="16s/phylogeny_view/phylogeny_tree.html">Open the taxonomy hierarchy in a full page</a></p></div></section>"""
    if not qc:
        # Results from before the tree QC existed: the only view is the taxonomy hierarchy.
        return hierarchy
    off = qc.get("offtarget") or {}
    off_asvs, off_reads = off.get("asvs") or {}, off.get("reads") or {}
    ref = qc.get("reference") or {}
    if qc.get("valid_for_publication"):
        status = '<p class="note"><strong>Tree QC passed.</strong></p>'
    else:
        status = ('<div class="warning"><strong>This tree is not suitable for publication.</strong> '
                  + " ".join(_esc(r) for r in qc.get("reasons", [])) + "</div>")
    warnings = "".join(f"<li>{_esc(w)}</li>" for w in qc.get("warnings", []))
    rows = [
        ("Method", qc.get("method_text")),
        ("Reference", f"{ref.get('name')} · sha256 {ref.get('sha256', '')[:16]}…" if ref else "None (de novo)"),
        ("ASVs in the tree", f"{_fmt(qc.get('asvs_in_tree'))} of {_fmt(qc.get('asvs_total'))}"),
        ("On-target reads in the tree", f"{float(qc.get('on_target_reads_in_tree') or 0):.1%}"),
        ("Not placed on the reference", f"{_fmt(qc.get('asvs_unplaced'))} ASVs · {_fmt(qc.get('reads_unplaced'))} reads"),
        ("Removed before the tree" if off.get("excluded", True) else "Flagged (kept in the tree)",
         " · ".join(f"{label} {_fmt(off_asvs.get(key, 0))} ASVs / {_fmt(off_reads.get(key, 0))} reads"
                    for key, label in (("mitochondria", "mitochondria"), ("chloroplast", "chloroplast"),
                                       ("eukaryota", "eukaryote"), ("unassigned", "phylum-unassigned")))),
        ("Very long terminal branches", f"{_fmt(qc.get('long_branch_asvs'))} ASVs (listed in long_branch_asvs.tsv)"),
    ]
    if qc.get("taxonomy_conflict_asvs") is not None:
        share = qc.get("taxonomy_conflict_reads_share") or 0
        rows.append(("Name disagrees with tree position",
                     f"{_fmt(qc.get('taxonomy_conflict_asvs'))} ASVs, {share:.1%} of tree reads "
                     f"({qc.get('taxonomy_conflict_rule', '')}; listed in taxonomy_tree_conflicts.tsv)"))
    table = "".join(f"<tr><th>{_esc(k)}</th><td>{_esc(v)}</td></tr>" for k, v in rows)
    if qc.get("method") == "sepp":
        methods = (f"Amplicon sequence variants were placed into the {ref.get('name', 'SEPP reference')} phylogeny with SEPP "
                   "(q2-fragment-insertion); ASVs that could not be placed were excluded from tree-based analyses. "
                   "Mitochondrial, chloroplast, eukaryotic and phylum-unassigned ASVs were removed before placement. "
                   f"Citation: {SEPP_CITATION}")
    else:
        methods = ("Amplicon sequence variants were aligned with MAFFT and a tree was inferred with FastTree "
                   "(q2-phylogeny align-to-tree-mafft-fasttree), midpoint rooted. "
                   f"Citation: {DENOVO_CITATION}")
    genera = fig.get("genera")
    figure = ("" if not fig else
              f"""<iframe class="tree-view" title="Genus-level phylogenetic tree with abundance rings" src="16s/phylogeny_view/phylogeny_figure.html" loading="lazy"></iframe>
        <p><a href="16s/phylogeny_view/phylogeny_figure.html">Open the tree figure in a full page</a> · {_fmt(genera)} genera · SVG and PNG downloads in the figure · Newick and iTOL files in Downloads.</p>""")
    return f"""<section aria-labelledby="phylogeny"><h2 id="phylogeny">Phylogenetic tree</h2>
        <div class="panel">{status}{figure}
        <table><tbody>{table}</tbody></table>{f'<ul class="note">{warnings}</ul>' if warnings else ''}
        <p class="note"><strong>Methods text:</strong> {_esc(methods)}</p></div></section>""" + hierarchy


def _lookup(report: dict, needle: str) -> list[dict]:
    return [item for item in report["summaries"] if needle in Path(item["file"]).name and isinstance(item["data"], dict)]


def _metric(label: str, value: object, note: str = "") -> str:
    note_html = f'<span class="metric-note">{_esc(note)}</span>' if note else ""
    return f'<div class="metric"><span class="metric-label">{_esc(label)}</span><strong>{_fmt(value)}</strong>{note_html}</div>'


def _status(value: object) -> str:
    text = str(value or "UNKNOWN").upper()
    css = "pass" if text in {"PASS", "COMPLETE"} else "warn" if text in {"WARN", "WARNING", "UNKNOWN", "PARTIAL"} else "fail"
    return f'<span class="badge {css}">{_esc(text)}</span>'


def _rows(mapping: dict, labels: dict[str, str] | None = None) -> str:
    labels = labels or {}
    return "".join(
        f"<tr><th>{_esc(labels.get(key, key.replace('_', ' ').title()))}</th><td>{_fmt(value)}</td></tr>"
        for key, value in mapping.items()
    )


def _warnings(report: dict) -> list[str]:
    found = []
    for item in report["summaries"]:
        data = item["data"]
        if not isinstance(data, dict):
            found.append(f"Could not read {item['file']}")
            continue
        for key in ("warnings", "cohort_warnings"):
            value = data.get(key, [])
            if isinstance(value, list):
                found.extend(str(entry) for entry in value if entry)
        if data.get("status") == "FAIL":
            found.append(f"{item['file']} reported FAIL")
    return list(dict.fromkeys(found))


def _human_bases(value: float) -> str:
    if value >= 1_000_000_000:
        return f"{value / 1_000_000_000:.2f} Gbp"
    if value >= 1_000_000:
        return f"{value / 1_000_000:.1f} Mbp"
    if value >= 1_000:
        return f"{value / 1_000:.1f} kbp"
    return f"{value:.0f} bp"


def _fastq_qc_section(report: dict) -> str:
    qc = report.get("fastq_qc") or {}
    if not qc.get("rows"):
        return """<section aria-labelledby="fastq-qc"><h2 id="fastq-qc">FASTQ input and quality</h2>
        <article class="panel"><p>No FastQC summary was available. Open the supporting files to inspect input validation and QC outputs.</p></article></section>"""
    maximum = max((row["records"] for row in qc["rows"]), default=1)
    rows = []
    for row in qc["rows"]:
        width = max(2.0, row["records"] / maximum * 100)
        review = '<span class="badge warn">REVIEW</span>' if row["fail"] else '<span class="badge pass">PASS</span>'
        rows.append(f"""<tr><td><strong>{_esc(row['filename'] or row['sample'])}</strong><span class="metric-note">{_esc(row['sample'])}</span></td>
        <td class="read-cell"><span>{row['records']:,}</span><span class="qcbar-track" aria-hidden="true"><span style="width:{width:.1f}%"></span></span></td>
        <td>{row['read_length']:.0f} bp</td><td>{row['gc_percent']:.1f}%</td><td>{row['duplicate_percent']:.1f}%</td>
        <td>{review}<span class="metric-note">{row['pass']} pass / {row['warn']} warn / {row['fail']} fail</span></td></tr>""")
    return f"""<section aria-labelledby="fastq-qc"><div class="section-heading"><div><span class="section-kicker">01 &middot; Sequencing evidence</span><h2 id="fastq-qc">FASTQ input and quality</h2></div><a class="text-link" href="multiqc/multiqc_report.html">Open complete MultiQC report &rarr;</a></div>
    <div class="metrics">{_metric('FASTQ files', qc['files'])}{_metric('FASTQ records', f"{qc['total_records']:,}")}{_metric('Sequence yield', _human_bases(qc['total_bases']))}{_metric('Mean GC', f"{qc['mean_gc_percent']:.1f}%")}{_metric('Mean duplication', f"{qc['mean_duplicate_percent']:.1f}%")}{_metric('Failed modules', qc['failed_modules'], 'Review in MultiQC')}</div>
    <div class="table-wrap"><table class="qc-table"><thead><tr><th>Input file</th><th>Records</th><th>Read length</th><th>GC</th><th>Duplication</th><th>FastQC modules</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
    <p class="note">FastQC module failures are review flags, not automatic sample rejection. High duplication can be expected in targeted amplicon libraries; interpret it with read quality, adapter content and assay design.</p></section>"""


def _ion_target_evidence(report: dict, target_mapping_items: list, target_reference_items: list) -> str:
    ion = report.get("ion_assay") or {}
    if not ion:
        return '<article class="panel"><p>Target Species matrices were not available to the report renderer.</p></article>'

    reference = target_reference_items[0]["data"] if target_reference_items else {}
    represented = reference.get("represented_panel_labels", "—")
    missing = list(dict.fromkeys(
        list(reference.get("missing_panel_labels", []))
        + list(ion.get("panel_labels_absent_from_matrix", []))
    ))
    decoy_reads = sum(_number(item["data"].get("competitive_decoy_mapped_reads")) for item in target_mapping_items)
    panel_reads = sum(_number(item["data"].get("panel_mapped_reads")) for item in target_mapping_items)
    competitive = panel_reads + decoy_reads
    specificity = panel_reads / competitive if competitive else 0

    top = ion.get("top_species", [])
    maximum = max((row.get("total_reads", 0) for row in top), default=1)
    bars = "".join(
        f'''<div class="target-bar-row"><div><em>{_esc(row.get('species'))}</em><span>{_fmt(row.get('samples_detected'))} / {_fmt(ion.get('target_libraries'))} libraries</span></div>
        <div class="target-bar-track"><span style="width:{max(1.0, row.get('total_reads', 0) / maximum * 100):.2f}%"></span></div><strong>{int(row.get('total_reads', 0)):,}</strong></div>'''
        for row in top
    )

    libraries = ion.get("heatmap_libraries", [])
    sample_labels = ion.get("heatmap_samples", [])
    heatmap_header = "".join(f"<th>{_esc(sample)}</th>" for sample in sample_labels)
    heatmap_group_row = ""
    pooled_note = ""
    # Pooled group columns: mean within-library abundance per study group, shown before the samples.
    pooled: list[tuple[str, list[str]]] = []
    if ion.get("sample_groups"):
        colors = ion.get("group_colors") or {}
        library_group = {library: ion["sample_groups"].get(sample, "") or "No group"
                         for library, sample in zip(libraries, sample_labels)}
        target_section = (_study_groups(report).get("sections") or {}).get("target_species") or {}
        assessable = set(target_section.get("assessable") or [])
        min_reads = target_section.get("min_panel_reads")
        for group in list(ion.get("group_order") or []) + ["No group"]:
            members = [library for library in libraries if library_group.get(library) == group
                       and (not assessable or library in assessable)]
            if members and group != "No group":
                pooled.append((group, members))
        spans: list[list] = []
        for sample in sample_labels:
            group = ion["sample_groups"].get(sample, "") or "No group"
            if spans and spans[-1][0] == group:
                spans[-1][1] += 1
            else:
                spans.append([group, 1])

        def band(group: str, text: str, span: int = 1) -> str:
            return (f'<th colspan="{span}" class="group-band-cell"><span style="background:'
                    f'{html.escape(str(colors.get(group, "#888888")), quote=True)}">{_esc(text)}</span></th>')
        heatmap_group_row = ("<tr><th>Study group</th>" + "".join(band(group, group) for group, _ in pooled)
                             + "".join(band(group, f"{group} (n={count})", count) for group, count in spans) + "</tr>")
        heatmap_header = "".join(f'<th class="pooled-col{" pooled-last" if index == len(pooled) - 1 else ""}" title="Group mean over {len(members)} libraries">mean, n={len(members)}</th>'
                                 for index, (_, members) in enumerate(pooled)) + heatmap_header
        if pooled:
            pooled_note = (" The first columns pool each study group: the mean within-library abundance over its "
                           + (f"libraries with at least {min_reads:,} panel reads (the same libraries as the group summary), "
                              if assessable and isinstance(min_reads, (int, float)) else "libraries, ")
                           + "so low-depth libraries do not count as absence.")

    def heat_cell(value: float, title: str, extra: str = "") -> str:
        alpha = 0.04 if value <= 0 else min(0.95, 0.16 + (value ** 0.25) * 0.78)
        label = f"{value * 100:.2f}%" if value >= 0.0001 else ("<0.01%" if value > 0 else "—")
        return f'<td{extra} style="background:rgba(13,91,72,{alpha:.3f})" title="{title}: {value * 100:.5f}%">{label}</td>'

    heatmap_rows = []
    for row in top:
        normalized = row.get("normalized", {})
        species = _esc(row.get("species"))
        cells = [heat_cell(sum(_number(normalized.get(library)) for library in members) / len(members),
                           f"{species} · {_esc(group)} group mean of {len(members)} libraries",
                           f' class="pooled-col{" pooled-last" if index == len(pooled) - 1 else ""}"')
                 for index, (group, members) in enumerate(pooled)]
        cells += [heat_cell(_number(normalized.get(library)), f"{species} · {_esc(_clean_library_sample(library))}")
                  for library in libraries]
        heatmap_rows.append(f'<tr><th><em>{species}</em></th>{"".join(cells)}</tr>')
    # Colour key using the same mapping as the cells (alpha grows with the fourth root of abundance).
    heatmap_scale = '<div class="heat-scale"><strong>Colour scale</strong><em>within-library abundance</em>' + "".join(
        f'<span><i style="background:rgba(13,91,72,{(0.04 if value <= 0 else min(0.95, 0.16 + (value ** 0.25) * 0.78)):.3f})"></i>{label}</span>'
        for value, label in ((0, "0"), (0.0001, "0.01%"), (0.001, "0.1%"), (0.01, "1%"), (0.1, "10%"), (0.5, "50%"), (1.0, "100%"))
    ) + "</div>"

    missing_notice = ""
    if missing:
        panel_size = int(_number(ion.get("manufacturer_panel_claim"))) or 73
        missing_notice = (
            '<div class="alert warning"><strong>Reference coverage is incomplete.</strong> '
            f'{_esc(represented)} of {panel_size} manufacturer panel labels have sequence support. The following labels have no '
            f'reportable sequence in this reference and are retained as zero rows: {_esc(", ".join(missing))}.</div>'
        )

    association_rows = []
    for row in ion.get("panel_context", []):
        species = str(row.get("species", ""))
        literature_url = _ion_role_evidence_url(row)
        direct_references = "".join(
            f'''<a class="reference-paper" href="{html.escape(str(reference.get('url', '')), quote=True)}" target="_blank" rel="noopener" title="{html.escape(str(reference.get('supported_statement', '')), quote=True)}"><strong>{_esc(reference.get('citation'))}</strong><span>PMID {_esc(reference.get('pmid'))}</span></a>'''
            for reference in row.get("references", [])
        )
        references_html = direct_references + (
            f'<a class="reference-search" href="{html.escape(literature_url, quote=True)}" target="_blank" rel="noopener">Role-focused PubMed evidence search →</a>'
        )
        detected = bool(row.get("detected"))
        detection = '<span class="badge context-badge pass">READ SUPPORT</span>' if detected else '<span class="badge context-badge neutral">NOT DETECTED</span>'
        cohort_summary = f"{int(_number(row.get('total_reads'))):,} reads · {int(_number(row.get('samples_detected')))} libraries"
        sample_reads = html.escape(json.dumps(row.get("sample_reads", {}), separators=(",", ":")), quote=True)
        sample_abundance = html.escape(json.dumps(row.get("sample_abundance", {}), separators=(",", ":")), quote=True)
        association_rows.append(f'''<tr data-detected="{str(detected).lower()}" data-cohort-detected="{str(detected).lower()}" data-cohort-summary="{html.escape(cohort_summary, quote=True)}" data-sample-reads="{sample_reads}" data-sample-abundance="{sample_abundance}">
        <td>{detection}<span class="metric-note context-evidence-summary">{_esc(cohort_summary)}</span></td>
        <td><em>{_esc(species)}</em></td><td>{_esc(row.get('ecological_role'))}</td>
        <td>{_esc(row.get('reported_research_context'))}</td><td>{_esc(row.get('evidence_scope'))}</td>
        <td>{_esc(row.get('interpretation_note'))}</td>
        <td><div class="reference-stack">{references_html}</div></td></tr>''')
    association_html = "".join(association_rows) or '<tr><td colspan="7">The panel research-context catalogue was unavailable.</td></tr>'
    samples = list(dict.fromkeys(str(sample) for sample in ion.get("heatmap_samples", []) if str(sample)))
    sample_groups = ion.get("sample_groups") or {}
    if sample_groups:
        grouped_options = []
        for group in list(ion.get("group_order") or []) + [""]:
            members = [sample for sample in samples if sample_groups.get(sample, "") == group]
            if members:
                options = "".join(f'<option value="{html.escape(sample, quote=True)}">{_esc(sample)}</option>' for sample in members)
                grouped_options.append(f'<optgroup label="{html.escape(group or "No group", quote=True)}">{options}</optgroup>')
        sample_options = '<option value="__all__">All samples (cohort summary)</option>' + "".join(grouped_options)
    else:
        sample_options = '<option value="__all__">All samples (cohort summary)</option>' + "".join(
            f'<option value="{html.escape(sample, quote=True)}">{_esc(sample)}</option>' for sample in samples
        )

    return f'''{missing_notice}
    <div class="metrics">{_metric('Target libraries', ion.get('target_libraries'))}{_metric('Panel-mapped reads', f"{int(panel_reads):,}")}{_metric('Species with read support', ion.get('species_with_read_support'), f"of {ion.get('catalogue_species', 0)} report rows")}{_metric('Competitive specificity', f"{specificity:.2%}", f"{int(decoy_reads):,} decoy reads")}</div>
    <div class="evidence-note"><strong>Evidence definition</strong><span>Counts are reads aligned to the competitive reference and aggregated across all scaffolds assigned to a panel species. A non-zero count is read support, not a vendor-calibrated clinical detection call.</span></div>
    <section aria-labelledby="target-ranking"><div class="section-heading"><div><span class="section-kicker">Absolute evidence</span><h2 id="target-ranking">Leading target-species read counts</h2></div><a class="text-link" href="ion/target_species/target_species/target_species_raw_counts.tsv">Download raw matrix →</a></div><article class="panel target-bars">{bars}</article></section>
    <section aria-labelledby="target-heatmap"><div class="section-heading"><div><span class="section-kicker">Within-library composition</span><h2 id="target-heatmap">Target Species abundance heatmap</h2></div><a class="text-link" href="ion/target_species/target_species/target_species_wide.tsv">Download normalized matrix →</a></div>
    <div class="table-wrap target-heatmap-wrap"><table class="target-heatmap"><thead>{heatmap_group_row}<tr><th>Species</th>{heatmap_header}</tr></thead><tbody>{''.join(heatmap_rows)}</tbody></table></div>{heatmap_scale}<p class="note">The heatmap shows the twelve targets with the greatest total raw-read support. Values are normalized within reportable panel mappings for each T-pool library.{pooled_note}</p></section>
    <section aria-labelledby="target-associations"><div class="section-heading"><div><span class="section-kicker">Research interpretation</span><h2 id="target-associations">Target-species roles and reported research associations</h2></div><span class="badge warn">RESEARCH USE ONLY</span></div>
    <div class="alert warning"><strong>Detection does not establish a disease or healthy state.</strong> These entries summarize organism roles and reported research contexts. They do not provide diagnosis, causality, treatment selection or individual risk. Strain, anatomical site, abundance, controls, medications and study design must be considered.</div>
    <div class="context-tools"><label for="target-context-sample">Sample</label><select id="target-context-sample">{sample_options}</select><label for="target-context-filter">Search the panel</label><input id="target-context-filter" type="search" placeholder="Species, role, condition or evidence type"><label class="context-check"><input id="target-context-detected" type="checkbox"> Show detected species only</label></div>
    <div class="table-wrap target-context-wrap"><table class="target-context-table" id="target-context-table"><thead><tr><th>Assay evidence</th><th>Panel species</th><th>Ecological/clinical role</th><th>Reported research contexts</th><th>Evidence scope</th><th>Interpretation guardrail</th><th>Supporting references</th></tr></thead><tbody>{association_html}</tbody></table></div>
    <p class="note"><strong>Reference policy:</strong> named citations are manually verified PubMed records supporting the displayed role or research context. Every organism also has a role-focused PubMed evidence search so rare or emerging evidence can be reviewed without presenting a search result as a fixed citation. Choose a sample to display its raw mapped reads, within-library normalized abundance and read-support status. Panel inclusion follows the official Thermo Fisher MHRA materials. The official 2023 flyer lists <em>Cloacibacillus porcorum</em> as the 73rd species, although it is absent from the current webpage table.</p></section>'''


def _ion_paired_evidence(report: dict) -> str:
    ion = report.get("ion_assay") or {}
    rows = ion.get("samples", [])
    if not rows:
        return '<article class="panel"><p>No paired S-pool/T-pool evidence was available.</p></article>'
    has_groups = bool(ion.get("sample_groups"))
    table_rows = "".join(
        f'''<tr><td><strong>{_esc(row.get('sample'))}</strong>{f'<span class="metric-note">{_esc(row.get("group") or "No group")}</span>' if has_groups else ''}</td><td>{int(row.get('feature_table_reads_16s', 0)):,}</td>
        <td>{int(row.get('target_mapped_reads', 0)):,}</td><td>{_fmt(row.get('target_species_detected'))}</td>
        <td><em>{_esc(row.get('leading_target'))}</em><span class="metric-note">{int(row.get('leading_target_reads', 0)):,} reads</span></td></tr>'''
        for row in rows
    )
    return f'''<div class="metrics">{_metric('Paired biological samples', len(rows))}{_metric('16S feature-table reads', f"{int(ion.get('feature_table_reads_16s', 0)):,}")}{_metric('Target panel-mapped reads', f"{int(ion.get('target_mapped_reads', 0)):,}")}{_metric('Assay branches', '2', '16S Gene Pool + Target Species Pool')}</div>
    <div class="evidence-note"><strong>Why the branches stay separate</strong><span>The S-pool estimates community composition from 16S amplicons. The T-pool supplies targeted mapping read support. Counts are not merged because the library designs and abundance scales are different.</span></div>
    <div class="table-wrap"><table class="paired-table"><thead><tr><th>Biological sample</th><th>16S feature reads</th><th>Target mapped reads</th><th>Targets with reads</th><th>Leading target</th></tr></thead><tbody>{table_rows}</tbody></table></div>'''


def _output_links(
    mode: str,
    functional_tables: set[str] | None = None,
    has_ancombc2: bool = False,
) -> list[tuple[str, str, str]]:
    functional_tables = functional_tables or set()
    common = [
        ("Quality-control report", "multiqc/multiqc_report.html", "FastQC and run-level QC"),
        ("Run provenance", "run_provenance.json", "Parameters, versions, and checksums"),
        ("Machine-readable report", "gut_microbiome_report.json", "Complete structured summary"),
    ]
    if has_ancombc2:
        common.insert(1, (
            "ANCOM-BC2 differential abundance",
            "statistics/ancombc2/ancombc2/ancombc2_report.html",
            "Bias-corrected cohort comparison",
        ))
    if mode == "generic_16s":
        mode_links = [
            ("Feature table", "16s/feature_table/feature_table/feature_table.tsv", "ASV abundance matrix"),
            ("Consensus taxonomy", "16s/taxonomy_consensus/taxonomy_consensus/consensus_taxonomy.tsv", "Taxonomic assignments"),
            ("Taxonomy counts and percentages", "16s/phylogeny_view/taxonomy_abundance/taxonomy_rank_abundance.tsv", "Every rank with absolute read counts and relative abundance"),
            ("Target-panel overlay", "16s/panel_overlay/panel_overlay/panel_species_detection.tsv", "Panel organisms supported by broad 16S taxonomy"),
            ("Rooted phylogeny", "16s/phylogeny/phylogeny/rooted_tree.qza", "QIIME 2 tree artifact"),
            ("ASV tree (Newick)", "16s/phylogeny/phylogeny/asv_tree.nwk", "Study ASVs only, true branch lengths"),
            ("Tree QC", "16s/phylogeny/phylogeny/phylogeny_qc.json", "Method, reference checksum, placed and removed ASVs"),
            ("Name-versus-tree conflicts", "16s/phylogeny/phylogeny/taxonomy_tree_conflicts.tsv", "ASVs placed in a clade of another phylum than their taxonomy"),
            ("Genus tree table", "16s/phylogeny_view/phylogeny_genus_table.tsv", "Genera in the tree with abundance, prevalence and group means"),
            ("iTOL genus tree", "16s/phylogeny_view/itol/genus_tree.nwk", "Load in iTOL with the colour-strip, bar and heatmap files in the same folder"),
        ]
        functional_links = {
            "ko": ("Annotated PICRUSt2 KO profile", "16s/function/picrust2/tables/ko_abundance_annotated.tsv", "Predicted KEGG Ortholog abundance with names"),
            "ec": ("Annotated PICRUSt2 EC profile", "16s/function/picrust2/tables/ec_abundance_annotated.tsv", "Predicted enzyme abundance with names"),
            "metacyc_pathway_abundance": ("Annotated MetaCyc pathways", "16s/function/picrust2/tables/metacyc_pathway_abundance_annotated.tsv", "Predicted pathway abundance with descriptions"),
            "metacyc_pathway_coverage": ("MetaCyc coverage", "16s/function/picrust2/tables/metacyc_pathway_coverage.tsv", "Predicted pathway coverage"),
        }
        mode_links += [functional_links[key] for key in functional_links if key in functional_tables]
        return mode_links + common
    if mode == COMBINED_PANEL_MODE:
        mode_links = [
            ("16S feature table", "16s/feature_table/feature_table/feature_table.tsv", "16S Gene Pool ASVs"),
            ("16S consensus taxonomy", "16s/taxonomy_consensus/taxonomy_consensus/consensus_taxonomy.tsv", "Taxonomic assignments"),
            ("16S taxonomy counts and percentages", "16s/phylogeny_view/taxonomy_abundance/taxonomy_rank_abundance.tsv", "Every rank with absolute read counts and relative abundance"),
            ("16S target-panel overlay", "16s/panel_overlay/panel_overlay/panel_species_detection.tsv", "Panel organisms supported by 16S taxonomy"),
                        ("16S rooted phylogeny", "16s/phylogeny/phylogeny/rooted_tree.qza", "QIIME 2 tree artifact"),
            ("ASV tree (Newick)", "16s/phylogeny/phylogeny/asv_tree.nwk", "Study ASVs only, true branch lengths"),
            ("Tree QC", "16s/phylogeny/phylogeny/phylogeny_qc.json", "Method, reference checksum, placed and removed ASVs"),
            ("Name-versus-tree conflicts", "16s/phylogeny/phylogeny/taxonomy_tree_conflicts.tsv", "ASVs placed in a clade of another phylum than their taxonomy"),
            ("Genus tree table", "16s/phylogeny_view/phylogeny_genus_table.tsv", "Genera in the tree with abundance, prevalence and group means"),
            ("iTOL genus tree", "16s/phylogeny_view/itol/genus_tree.nwk", "Load in iTOL with the colour-strip, bar and heatmap files in the same folder"),
            ("Target Species matrix", "ion/target_species/target_species/target_species_wide.tsv", "Cohort-level target abundances"),
            ("Target Species raw counts", "ion/target_species/target_species/target_species_raw_counts.tsv", "Unnormalized supporting read counts"),
        ]
        functional_links = {
            "ko": ("Annotated PICRUSt2 KO profile", "16s/function/picrust2/tables/ko_abundance_annotated.tsv", "Predicted KEGG Ortholog abundance with names"),
            "ec": ("Annotated PICRUSt2 EC profile", "16s/function/picrust2/tables/ec_abundance_annotated.tsv", "Predicted enzyme abundance with names"),
            "metacyc_pathway_abundance": ("Annotated MetaCyc pathways", "16s/function/picrust2/tables/metacyc_pathway_abundance_annotated.tsv", "Predicted pathway abundance with descriptions"),
            "metacyc_pathway_coverage": ("MetaCyc coverage", "16s/function/picrust2/tables/metacyc_pathway_coverage.tsv", "Predicted pathway coverage"),
        }
        mode_links += [functional_links[key] for key in functional_links if key in functional_tables]
        target_function_links = {
            "target_ko": ("Target KO potential", "ion/target_function/target_function/ko_potential.tsv", "Detection-weighted reference potential; not measured genes"),
            "target_ec": ("Target EC potential", "ion/target_function/target_function/ec_potential.tsv", "Detection-weighted reference enzyme potential"),
            "target_metacyc": ("Target MetaCyc potential", "ion/target_function/target_function/metacyc_potential.tsv", "Reference pathway potential; not pathway activity"),
            "target_agora_reaction": ("Target AGORA2 reaction potential", "ion/target_function/target_function/agora_reaction_potential.tsv", "Genome-scale model reaction potential"),
            "target_metabolite": ("Target metabolite potential", "ion/target_function/target_function/metabolite_potential.tsv", "Production/consumption potential; not concentration"),
            "target_trait": ("Target organism traits", "ion/target_function/target_function/trait_potential.tsv", "Curated reference-associated traits"),
        }
        mode_links += [target_function_links[key] for key in target_function_links if key in functional_tables]
        if any(key.startswith("target_") for key in functional_tables):
            mode_links += [
                ("Target functional contributions", "ion/target_function/target_function/target_functional_contributions.tsv", "Species-level contribution audit table"),
                ("Target functional database coverage", "ion/target_function/target_function/target_functional_species_coverage.tsv", "Read-supported species and database matching"),
            ]
        return mode_links + common
    return common


def _phylo_diversity_mode(mode: str) -> str:
    return {"generic_16s": "generic_16s", COMBINED_PANEL_MODE: "ion_16s"}.get(mode, mode)


def _phylo_diversity_links(mode: str, items: list[dict]) -> list[tuple[str, str, str]]:
    if not items or mode not in ("generic_16s", COMBINED_PANEL_MODE):
        return []
    view = _phylo_diversity_mode(mode)
    core = "16s/core_diversity/core_diversity"
    return [
        ("Faith PD and UniFrac view", f"statistics/{view}/phylogenetic_diversity/phylogenetic_diversity.html",
         "Tree-based diversity with group tests"),
        ("Faith PD per library", f"{core}/exported/faith_pd_vector.tsv", "On the rarefied table"),
        ("Weighted UniFrac distances", f"{core}/exported/weighted_unifrac_distance_matrix.tsv", "Library-by-library matrix"),
        ("Unweighted UniFrac distances", f"{core}/exported/unweighted_unifrac_distance_matrix.tsv", "Library-by-library matrix"),
    ]


def _longitudinal_items(report: dict) -> list[dict]:
    items = _lookup(report, "longitudinal_summary")
    for item in items:
        name = Path(item["file"]).name
        item["view"] = name.split(".longitudinal_summary")[0] if ".longitudinal_summary" in name else "generic_16s"
    return items


def _longitudinal_note(items: list[dict]) -> str:
    """One line for the Diversity view: point to the subject-aware tests, or say why they did not run."""
    available = [item for item in items if item["data"].get("status") == "AVAILABLE"]
    if available:
        return ('<div class="evidence-note"><strong>Samples repeat within subjects</strong><span>The group tests '
                'above treat every sample as an independent person. Tests that account for repeat samples, and each '
                'subject\'s change from baseline, are in the Over time view.</span></div>')
    reasons = [str(item["data"].get("reason") or "") for item in items]
    reasons = [r for r in reasons if r and not r.startswith("no sample has both")]
    if reasons:
        return (f'<div class="evidence-note"><strong>Change over time not analysed</strong><span>'
                f'{_esc(reasons[0][0].upper() + reasons[0][1:])}.</span></div>')
    return ""


def _longitudinal_panel(items: list[dict]) -> str:
    sections = []
    for item in items:
        data = item["data"]
        if data.get("status") != "AVAILABLE":
            continue
        src = f"statistics/{item['view']}/longitudinal/longitudinal.html"
        per_group = ", ".join(f"{g} {n}" for g, n in (data.get("subjects_per_group") or {}).items())
        rows = "".join(
            f"<tr><td>{_esc(str(r.get('distance', '')).replace('_', ' '))}</td><td>{_esc(r.get('test'))}</td>"
            f"<td>{_esc(r.get('group'))}</td><td>{_esc(r.get('timepoint'))}</td><td>{_fmt(r.get('subjects'))}</td>"
            f"<td>{_fmt(r.get('r2'))}</td><td>{_fmt(r.get('p_value'))}</td><td>{_fmt(r.get('q_value'))}</td></tr>"
            for r in data.get("permanova") or [] if r.get("timepoint") == "all")
        warnings = "".join(f"<li>{_esc(w)}</li>" for w in data.get("warnings") or [])
        sections.append(f'''<section aria-labelledby="longitudinal-{_esc(item['view'])}"><div class="section-heading"><div><span class="section-kicker">{_esc(str(item['view']).replace('_', ' '))} &middot; each subject against their own {_esc(data.get('baseline'))}</span><h2 id="longitudinal-{_esc(item['view'])}">Change over time</h2></div></div>
<div class="mini-grid">{_metric("Subjects", data.get("subjects"), per_group)}{_metric("Timepoints", len(data.get("timepoints") or []), " → ".join(map(str, data.get("timepoints") or [])))}{_metric("Missing subject-timepoints", len(data.get("missing_subject_timepoints") or []))}{_metric("Paired tests q < 0.05", data.get("paired_tests_q_below_0_05"), f"of {data.get('paired_tests')}")}</div>
{f'<ul class="note">{warnings}</ul>' if warnings else ''}
<div class="table-wrap"><table><thead><tr><th>Distance</th><th>Effect</th><th>Group</th><th>Timepoints</th><th>Subjects</th><th>R²</th><th>p</th><th>q</th></tr></thead><tbody>{rows}</tbody></table></div>
<p class="note">Timepoint effects permute labels only within each subject; group effects permute whole subjects. Associations, not causes; small groups give little power.</p>
<iframe class="diversity-view" title="Change over time" src="{src}" loading="lazy"></iframe>
<p><a class="text-link" href="{src}">Open change over time in a full page &rarr;</a></p></section>''')
    return "".join(sections)


def _phylo_diversity_html(view: str, items: list[dict]) -> str:
    """Faith PD / UniFrac block for the Diversity view, or a note on how to switch it on."""
    if not items:
        return ('<div class="evidence-note"><strong>Faith PD and UniFrac not calculated</strong><span>Tree-based '
                'diversity needs a rarefaction depth: set qiime_sampling_depth (Studio: rarefaction depth) after '
                'reviewing library read counts. Zero, the default, skips it rather than choosing a depth '
                'automatically.</span></div>')
    data = items[0]["data"]
    stats = data.get("statistics") or {}
    unifrac = stats.get("unifrac", {})
    tree = data.get("tree") or {}
    tree_note = " · ".join(str(v) for v in (str(tree.get("method") or "").upper(), tree.get("reference")) if v)
    if stats:
        metrics = (_metric("Faith PD p", stats.get("faith_pd", {}).get("p_value"), "permutation F-test")
                   + _metric("Weighted UniFrac p", unifrac.get("weighted", {}).get("permanova", {}).get("p_value"),
                             "PERMANOVA")
                   + _metric("Unweighted UniFrac p", unifrac.get("unweighted", {}).get("permanova", {}).get("p_value"),
                             "PERMANOVA"))
        note = ("Associations between study groups, not causes. Dispersion tests and pairwise comparisons "
                "(Benjamini-Hochberg adjusted) are in the view.")
    else:
        metrics = ""
        reasons = "; ".join(data.get("not_tested_because") or []) or "no replicated study groups"
        note = f"Descriptive only: group tests were not run ({reasons})."
    src = f"statistics/{view}/phylogenetic_diversity/phylogenetic_diversity.html"
    return f'''<section aria-labelledby="phylo-diversity"><div class="section-heading"><div><span class="section-kicker">Tree-based diversity</span><h2 id="phylo-diversity">Faith PD and UniFrac</h2></div></div>
    <div class="mini-grid">{_metric("Rarefaction depth", data.get("sampling_depth"), "reads per library")}{_metric("Libraries", data.get("libraries_rarefied"), "after rarefaction")}{_metric("Tree", tree_note or "unknown", "valid for publication" if tree.get("valid_for_publication") else "check tree QC")}{metrics}</div>
    <p class="note">{_esc(note)}</p>
    <iframe class="diversity-view" title="Faith PD and UniFrac dashboard" src="{src}" loading="lazy"></iframe>
    <p><a class="text-link" href="{src}">Open Faith PD and UniFrac in a full page &rarr;</a></p></section>'''


SIXTEEN_S_MIN_BACTERIAL_FRACTION = 0.5


def _sixteen_s_identity(taxonomy_abundance_items: list[dict]) -> dict | None:
    """Check that 16S feature-table reads are recognised as bacterial 16S."""
    for item in taxonomy_abundance_items:
        domains = item["data"].get("domain_composition")
        if not domains:
            continue
        pooled = domains.get("pooled", {})
        bacterial = float(pooled.get("bacteria", 0.0))
        low = sorted(
            sample for sample, values in (domains.get("per_sample") or {}).items()
            if float(values.get("bacteria", 0.0)) < SIXTEEN_S_MIN_BACTERIAL_FRACTION
        )
        failed = bacterial < SIXTEEN_S_MIN_BACTERIAL_FRACTION
        message = (
            f"16S identity check failed: only {bacterial:.1%} of 16S feature-table reads were classified as Bacteria "
            f"({float(pooled.get('unassigned', 0)):.1%} unassigned, {float(pooled.get('eukaryota', 0)):.1%} Eukaryota, "
            f"{float(pooled.get('organelle', 0)):.1%} mitochondria/chloroplast). Taxonomy, diversity and PICRUSt2 results "
            "are not biologically interpretable until the 16S library identity and assay chemistry are confirmed."
        )
        if low:
            message += f" Samples below {SIXTEEN_S_MIN_BACTERIAL_FRACTION:.0%} bacterial: {len(low)} of {len(domains.get('per_sample') or {})}."
        return {"failed": failed, "bacterial": bacterial, "pooled": pooled, "low_samples": low, "message": message}
    return None


def _picrust_unavailable_panel(params: dict, summary: dict | None, identity: dict | None, mode: str) -> str:
    """Explain why no 16S functional prediction exists, with the actual cause."""
    requested = bool(params.get("run_picrust2"))
    scope = "S-pool ASVs" if mode == COMBINED_PANEL_MODE else "16S ASVs"
    if not requested:
        badge, css = "NOT ENABLED", "warn"
        lines = [f"PICRUSt2 was not enabled for this execution. Enable run_picrust2 and resume the run to generate predicted KEGG Ortholog, EC and MetaCyc profiles from {scope}."]
    elif summary and summary.get("warnings") and "memory limit" in str(summary["warnings"][0]).lower():
        badge, css = "STOPPED: MEMORY", "fail"
        lines = [
            str(summary["warnings"][0]),
            "Resuming on the same computer with the same memory setting will stop again. This is a computing limit, "
            "not a property of the samples; it does not mean the samples lack functional potential.",
        ]
    elif summary and summary.get("warnings"):
        badge, css = "NOT AVAILABLE", "fail"
        reason = str(summary["warnings"][0])
        lines = [f"PICRUSt2 ran to completion but produced no prediction. Reason reported by PICRUSt2: {reason}"]
        if "alignment" in reason.lower() or "aligned poorly" in reason.lower():
            lines.append("Resuming the run will give the same result: PICRUSt2 can only place sequences that resemble bacterial or archaeal 16S rRNA genes in its reference tree.")
        if identity and identity.get("failed"):
            lines.append(f"The 16S identity check agrees: only {identity['bacterial']:.1%} of 16S feature-table reads were classified as Bacteria. Confirm which barcodes carry the 16S pool and that the run used the expected 16S chemistry before re-running.")
    else:
        badge, css = "INCOMPLETE", "fail"
        lines = [f"PICRUSt2 was enabled, but no output was recorded. The functional task was probably interrupted; resume the run to generate KEGG Ortholog, EC and MetaCyc profiles from {scope}."]
    body = "".join(f"<p>{_esc(line)}</p>" for line in lines)
    title = "16S Gene Pool functional prediction" if mode == COMBINED_PANEL_MODE else "16S functional prediction"
    return f'''<article class="panel functional-branch pending">
          <div class="statusline"><h3>{title}</h3><span class="badge {css}">{badge}</span></div>
          {body}
          <p class="note"><strong>Evidence:</strong> these are marker-gene predictions, not directly measured genes or metabolites.</p>
        </article>'''


def _study_groups(report: dict) -> dict:
    """Return the available study-group summary, or an empty dict."""
    for item in _lookup(report, "group_summary"):
        data = item["data"]
        if data.get("status") == "AVAILABLE" and data.get("groups"):
            return data
    return {}


def _apply_group_order(report: dict, groups: dict) -> None:
    """Order Target Species and paired-sample views group by group, in place."""
    ion = report.get("ion_assay") or {}
    sample_groups = groups.get("sample_groups") or {}
    if not ion or not sample_groups:
        return
    rank = {name: index for index, name in enumerate(groups.get("sample_order") or [])}
    fallback = len(rank)
    pairs = sorted(
        zip(ion.get("heatmap_samples", []), ion.get("heatmap_libraries", [])),
        key=lambda pair: (rank.get(pair[0], fallback), pair[0]),
    )
    ion["heatmap_samples"] = [sample for sample, _ in pairs]
    ion["heatmap_libraries"] = [library for _, library in pairs]
    ion["samples"] = sorted(ion.get("samples", []), key=lambda row: (rank.get(row.get("sample"), fallback), str(row.get("sample"))))
    for row in ion["samples"]:
        row["group"] = sample_groups.get(row.get("sample"), "")
    ion["sample_groups"] = sample_groups
    ion["group_order"] = [group.get("name") for group in groups.get("groups", [])]
    ion["group_colors"] = {group.get("name"): group.get("color", "#888888") for group in groups.get("groups", [])}


GROUP_BLOCK_NOTES = {
    "sixteen_s": "Group means of genus and phylum abundance, rarefied alpha diversity and the genera that differ most between groups. Per-sample composition, ordered by group, is in the Taxonomic composition explorer.",
    "target_species": "Per-group detection (libraries with reads / assessable libraries) and mean within-library abundance, with a heatmap ordered by group.",
    "functions": "Per-group means of predicted (PICRUSt2) and reference-inferred functions. These are not measured gene, pathway or metabolite abundance.",
}


def _group_block(groups: dict, key: str, title: str) -> str:
    """Study-group results for one analysis, embedded in that analysis's tab."""
    page = (groups.get("pages") or {}).get(key) if groups else None
    if not page:
        return ""
    chips = "".join(
        f'<span class="group-chip"><i class="group-dot" style="background:{html.escape(str(group.get("color", "#888")), quote=True)}"></i>{_esc(group.get("name"))} <b>{_fmt(group.get("samples"))}</b></span>'
        for group in groups.get("groups", [])
    )
    sections = groups.get("sections") or {}
    note = ""
    if key in {"sixteen_s", "functions"} and (sections.get("sixteen_s") or {}).get("excluded_low_depth"):
        s16 = sections["sixteen_s"]
        note = (f"16S libraries below {int(_number(s16.get('min_reads'))):,} reads are left out: "
                + ", ".join(_clean_library_sample(str(value)) for value in s16["excluded_low_depth"]) + ".")
    if key == "target_species" and (sections.get("target_species") or {}).get("not_assessable"):
        target = sections["target_species"]
        note = (f"Libraries below {int(_number(target.get('min_panel_reads'))):,} panel reads are not counted, so absence is never called there: "
                + ", ".join(_clean_library_sample(str(value)) for value in target["not_assessable"]) + ".")
    src = html.escape(f"statistics/group_summary/{page}", quote=True)
    anchor = f"group-{key.replace('_', '-')}"
    workbook = groups.get("workbook")
    workbook_link = (f'<a class="text-link" href="{html.escape("statistics/group_summary/" + str(workbook), quote=True)}" download>Download Excel workbook &darr;</a> &middot; '
                     if workbook else "")
    return f'''<section class="group-block" aria-labelledby="{anchor}"><div class="section-heading"><div><span class="section-kicker">Study groups &middot; {_esc(groups.get('group_column'))} column</span><h2 id="{anchor}">{_esc(title)}</h2></div><span>{workbook_link}<a class="text-link" href="{src}">Open in a full page &rarr;</a></span></div>
    <div class="group-chips">{chips}</div>
    <div class="evidence-note"><strong>Descriptive, not inferential</strong><span>{_esc(GROUP_BLOCK_NOTES.get(key, ''))} Formal tests are in the Diversity and Differential abundance views.{(' ' + _esc(note)) if note else ''}</span></div>
    <iframe class="group-view" title="{_esc(title)}" src="{src}" loading="lazy"></iframe></section>'''


def render_html(report: dict) -> str:
    study_groups = _study_groups(report)
    _apply_group_order(report, study_groups)
    validation = (_lookup(report, "validation_summary") or [{"data": {}}])[0]["data"]
    routing = (_lookup(report, "routing_summary") or [{"data": {}}])[0]["data"]
    provenance = (_lookup(report, "run_provenance") or [{"data": {}}])[0]["data"]
    database = (_lookup(report, "database_manifest_validation") or [{"data": {}}])[0]["data"]
    stats_items = _lookup(report, "statistics_summary")
    panel_overlay_items = _lookup(report, "panel_detection_summary")
    taxonomy_abundance_items = _lookup(report, "taxonomy_abundance_summary")
    contaminant_items = _lookup(report, "contaminant_summary")
    functional_items = _lookup(report, "functional_summary")
    phylo_diversity_items = _lookup(report, "phylogenetic_diversity_summary")
    diversity_items = [item for item in _lookup(report, "diversity_summary") if item not in phylo_diversity_items]
    phylogeny_items = _lookup(report, "phylogeny_view_summary")
    mock_items = _lookup(report, "mock_quality_summary")
    ancombc2_items = _lookup(report, "ancombc2_summary")
    target_mapping_items = _lookup(report, "target_species_mapping_summary")
    target_reference_items = _lookup(report, "ion_target_reference_validation")
    longitudinal_items = _longitudinal_items(report)
    longitudinal_html = _longitudinal_panel(longitudinal_items)
    params = provenance.get("parameters", {})
    mode = canonical_analysis_mode(params.get("analysis_mode", "unknown"))
    warnings = _warnings(report)
    generated_raw = str(report["generated_at_utc"])
    try:
        generated = datetime.fromisoformat(generated_raw.replace("Z", "+00:00")).astimezone(timezone.utc).strftime("%d %b %Y · %H:%M UTC")
    except ValueError:
        generated = generated_raw.replace("T", " ").replace("+00:00", " UTC")
    fastq_qc_html = _fastq_qc_section(report)
    valid_stats_items = [
        item for item in stats_items
        if _number(item["data"].get("samples")) > 0
        and len(item["data"].get("group_sizes") or {}) >= 2
    ]
    ancom_result_items = [
        item for item in ancombc2_items
        if str(item["data"].get("status", "")).upper() not in {"", "NOT_RUN", "NOT_ENABLED", "NOT_AVAILABLE"}
        and _number(item["data"].get("samples")) > 0
    ]

    if mock_items:
        mock = mock_items[0]["data"]
        thresholds = mock.get("thresholds", {})
        mock_quality_html = f"""<section aria-labelledby="mock-quality"><div class="section-heading"><div><span class="section-kicker">Positive control</span><h2 id="mock-quality">Mock-community accuracy</h2></div>{_status(mock.get('status'))}</div>
        <div class="mini-grid">{_metric('Expected controls', mock.get('expected_samples'))}{_metric('Matched controls', mock.get('matched_samples'))}{_metric('Required rank', mock.get('required_rank'))}{_metric('Controls passing', mock.get('samples_passing'))}</div>
        <article class="panel"><p>The configured gate requires taxon detection rate &ge; {_fmt(thresholds.get('min_taxon_detection_rate'))} and Bray&ndash;Curtis dissimilarity &le; {_fmt(thresholds.get('max_bray_curtis'))} at {_esc(mock.get('required_rank'))} rank.</p>
        <p><a class="text-link" href="quality/mock_community/mock_quality/mock_quality_report.html">Open rank-wise positive-control report &rarr;</a></p></article></section>"""
    else:
        mock_quality_html = ""

    branch_rows = "".join(
        f"<tr><td>{_esc(str(branch).replace('_', ' '))}</td><td>{_fmt(count)}</td></tr>"
        for branch, count in routing.get("branches", {}).items()
    ) or '<tr><td colspan="2">No routing summary available</td></tr>'

    stats_sections = []
    stats_titles = {
        "ion_16s": ("16S community (Bray-Curtis)", ""),
        "generic_16s": ("16S community (Bray-Curtis)", ""),
        "ion_target_species": (
            "Target profile comparison",
            '<p class="note">Compares which panel targets are present, and how much, between groups. '
            "The panel is a fixed set of selected organisms, not a whole community, so this is not a diversity "
            "measure.</p>"),
    }
    for item in valid_stats_items:
        data = item["data"]
        groups = _format_group_sizes(data.get("group_sizes"))
        permanova = data.get("permanova", {})
        dispersion = data.get("dispersion_test", {})
        key = Path(item['file']).name.replace('.statistics_summary.json', '')
        title, title_note = stats_titles.get(key, (key.replace('_', ' '), ""))
        community = key != "ion_target_species"
        anosim = data.get("anosim") or {}
        anosim_html = (_metric('ANOSIM p', anosim.get('p_value'), f"R { _fmt(anosim.get('r')) }")
                       if community and anosim else "")
        alpha_tests = data.get("alpha_group_tests") or [] if community else []
        alpha_table = ""
        if data.get("repeated_subjects"):
            alpha_table += (
                f'<p class="note"><strong>{_esc(data["repeated_subjects"])} subjects were sampled more than once.</strong> '
                "These tests treat every sample as independent, which overstates the evidence; use the Over time "
                "view, where group effects permute whole subjects.</p>")
        if alpha_tests:
            alpha_table += (
                '<p class="note">Alpha diversity between groups: Kruskal-Wallis across all groups. Pairwise '
                'Wilcoxon rank-sum tests with Benjamini-Hochberg q per metric are in '
                f'<code>statistics/{_esc(key)}/cohort_statistics/alpha_group_tests.tsv</code>.</p>'
                '<table><thead><tr><th>Metric</th><th>H</th><th>n</th><th>p</th></tr></thead><tbody>'
                + "".join(f"<tr><td>{_esc(row.get('metric'))}</td><td>{_fmt(row.get('statistic'))}</td>"
                          f"<td>{_esc(row.get('n'))}</td><td>{_fmt(row.get('p_value'))}</td></tr>" for row in alpha_tests)
                + "</tbody></table>")
        stats_sections.append(f"""
        <article class="panel">
          <h3>{_esc(title)}</h3>{title_note}
          <div class="mini-grid">
            {_metric('Samples', data.get('samples'))}{_metric('Features', data.get('features'))}
            {_metric('PERMANOVA p', permanova.get('p_value'), f"pseudo-F { _fmt(permanova.get('pseudo_f')) }")}
            {_metric('Dispersion p', dispersion.get('p_value'), f"F { _fmt(dispersion.get('f')) }")}
            {anosim_html}
          </div>{alpha_table}
          <table><tbody>{_rows({'group_column': data.get('group_column'), 'group_sizes': groups,
             'permutations': data.get('permutations'), 'feature_tests_allowed': data.get('inferential_feature_tests_allowed')})}</tbody></table>
        </article>""")
    if not stats_sections:
        stats_sections.append('<div class="evidence-note"><strong>Descriptive analysis only</strong><span>No replicated comparison groups were supplied. AntraDrishti therefore shows a cohort boxplot with every sample overlaid, plus descriptive ordination and distance views, but withholds group inference, PERMANOVA and differential abundance.</span></div>')

    if ancom_result_items:
        ancom = ancom_result_items[0]["data"]
        contrast_summary = "; ".join(
            f"{item.get('contrast')}: {item.get('status')}"
            for item in ancom.get("contrast_results", [])
        ) or "Single two-group comparison"
        group_sizes = _format_group_sizes(ancom.get("group_sizes"))
        ancombc2_html = f"""<section aria-labelledby="ancombc2-results"><div class="section-heading"><div><span class="section-kicker">Bias-corrected inference</span><h2 id="ancombc2-results">ANCOM-BC2 differential abundance</h2></div>{_status(ancom.get('status'))}</div>
        <article class="panel"><p>{_esc(ancom.get('message'))}</p><div class="mini-grid">{_metric('Samples', ancom.get('samples'))}{_metric('Features tested', ancom.get('features_tested'))}{_metric('FDR discoveries', ancom.get('significant_results'))}{_metric('Contrasts completed', ancom.get('contrasts_completed', 1))}</div>
        <table><tbody>{_rows({'package_version': ancom.get('version'), 'group_sizes': group_sizes, 'contrasts': contrast_summary, 'prevalence_cutoff': ancom.get('prevalence_cutoff'), 'alpha': ancom.get('alpha'), 'sensitivity_analysis': ancom.get('sensitivity_analysis'), 'p_adjustment': ancom.get('p_adjustment')})}</tbody></table>
        <p><a class="text-link" href="statistics/ancombc2/ancombc2/ancombc2_report.html">Open ANCOM-BC2 results report &rarr;</a></p></article></section>"""
    else:
        ancombc2_html = ""

    contamination = []
    for item in contaminant_items:
        data = item["data"]
        contamination.append(f"<tr><td>{_esc(Path(item['file']).name.split('.')[0].replace('_', ' '))}</td>" +
                             f"<td>{_fmt(data.get('negative_controls'))}</td><td>{_fmt(data.get('biological_samples'))}</td>" +
                             f"<td>{_fmt(data.get('suspected_contaminants'))}</td><td>{_fmt(data.get('removal_enabled'))}</td></tr>")
    contamination_html = "".join(contamination) or '<tr><td colspan="5">No contaminant summary available</td></tr>'

    db_rows = []
    for name, entry in database.get("validated_entries", {}).items():
        db_rows.append(f"<tr><td>{_esc(name)}</td><td>{_esc(entry.get('release'))}</td>" +
                       f"<td><a href=\"{html.escape(str(entry.get('source', '#')), quote=True)}\">Source</a></td></tr>")
    db_html = "".join(db_rows) or '<tr><td colspan="3">No reference database details available</td></tr>'
    names = {"silva": "SILVA", "gtdb_ssu": "GTDB", "greengenes2": "Greengenes2", "ncbi_refseq_16s": "NCBI RefSeq 16S"}
    for item in _lookup(report, "taxonomy_consensus_summary"):
        data = item["data"]
        used = ", ".join(names.get(x, x) for x in data.get("databases", [])) or "—"
        source = data.get("taxonomy_source", "consensus")
        source_text = (f"{names.get(source, source)} (main database)" if source != "consensus"
                       else "consensus across databases" if len(data.get("databases", [])) > 1
                       else f"{used} (only database)")
        db_html += (f'<tr><td>16S taxonomy used in this report</td><td>{_esc(source_text)}</td>'
                    f'<td>Classified with: {_esc(used)}; {_fmt(data.get("conflicts"))} ASVs where databases disagree</td></tr>')
    gm = (study_groups.get("sections") or {}).get("gmrepo") or {}
    if gm.get("status") == "AVAILABLE":
        snap = gm.get("snapshot") or {}
        db_html += (f'<tr><td>GMrepo disease markers ({_esc(gm.get("term1"))} vs {_esc(gm.get("term2"))})</td>'
                    f'<td>Fetched {_esc(snap.get("fetched_at_utc"))}; SHA-256 {_esc(str(snap.get("sha256") or "")[:16])}…</td>'
                    f'<td><a href="{html.escape(str(snap.get("comparison_url") or "#"), quote=True)}">Source</a> · {_esc(snap.get("citation"))}</td></tr>')

    functional_tables = {
        key for item in functional_items
        if item["data"].get("status") != "NOT_AVAILABLE"
        for key in item["data"].get("tables", {})
    }
    has_picrust_function = any(
        item["data"].get("source_branch") == "ion_16s_s_pool"
        and item["data"].get("status") not in {"NOT_AVAILABLE", "NOT_RUN", "NOT_ENABLED"}
        for item in functional_items
    )
    has_target_function = any(
        item["data"].get("source_branch") == "ion_target_species_t_pool"
        and item["data"].get("status") not in {"NOT_AVAILABLE", "NOT_RUN", "NOT_ENABLED"}
        for item in functional_items
    )
    unavailable_picrust = next(
        (
            item["data"] for item in functional_items
            if str(item["data"].get("method", "")).upper() == "PICRUST2"
            and item["data"].get("status") == "NOT_AVAILABLE"
        ),
        None,
    )
    required_analysis_gaps = []
    identity = _sixteen_s_identity(taxonomy_abundance_items)
    if identity and identity["failed"]:
        required_analysis_gaps.append(identity["message"])
    if mode in {"generic_16s", COMBINED_PANEL_MODE} and params.get("run_picrust2") and not has_picrust_function:
        if unavailable_picrust and unavailable_picrust.get("warnings"):
            required_analysis_gaps.append("PICRUSt2 ran but produced no functional prediction: " + str(unavailable_picrust["warnings"][0]))
        else:
            required_analysis_gaps.append("PICRUSt2 16S functional prediction was requested but did not complete")
    if mode == COMBINED_PANEL_MODE and params.get("run_target_function") and not has_target_function:
        required_analysis_gaps.append("Target Species reference-functional inference was requested but did not complete")
    validation_status = str(validation.get("status") or "UNKNOWN").upper()
    run_status = "PARTIAL" if validation_status == "PASS" and required_analysis_gaps else validation_status
    if required_analysis_gaps:
        warnings = list(dict.fromkeys(required_analysis_gaps + warnings))
    warning_html = (
        '<div class="alert warning"><strong>Review before interpretation</strong><ul>' +
        "".join(f"<li>{_esc(w)}</li>" for w in warnings) + "</ul></div>"
        if warnings else '<div class="alert success"><strong>No pipeline warnings were reported.</strong></div>'
    )
    links = "".join(
        f'<a class="output-card" href="{html.escape(path, quote=True)}"><strong>{_esc(label)}</strong><span>{_esc(note)}</span></a>'
        for label, path, note in _output_links(mode, functional_tables, bool(ancom_result_items))
        + _phylo_diversity_links(mode, phylo_diversity_items)
    )
    functional_sections = []
    for item in functional_items:
        data = item["data"]
        evidence = data.get("evidence", "unknown")
        source_branch = data.get("source_branch", "")
        unavailable = data.get("status") in {"NOT_AVAILABLE", "NOT_RUN", "NOT_ENABLED"}
        if unavailable:
            continue
        if source_branch == "ion_16s_s_pool":
            evidence_label = "Predicted from 16S community (S-pool) only"
        elif source_branch == "ion_target_species_t_pool":
            evidence_label = "Reference-inferred from Target Species (T-pool)"
        else:
            evidence_label = "Predicted from 16S" if evidence == "predicted" else "Reference-inferred functional potential"
        evidence_css = "fail" if unavailable else ("warn" if evidence in {"predicted", "reference_inferred"} else "pass")
        table_metrics = "".join(
            _metric(label.replace("_", " "), details.get("features"), f"{_fmt(details.get('samples'))} samples")
            for label, details in data.get("tables", {}).items()
        )
        filter_data = data.get("input_filter") or {}
        filter_metrics = ""
        if filter_data:
            retained_fraction = _number(filter_data.get("retained_read_fraction"))
            filter_metrics = (
                '<div class="evidence-note"><strong>PICRUSt2 input audit</strong><span>'
                f'{int(_number(filter_data.get("features_after"))):,} of {int(_number(filter_data.get("features_before"))):,} ASVs placed; '
                f'{retained_fraction:.2%} of feature-table reads retained. Taxonomy and diversity use the complete unfiltered table.'
                '</span></div>'
            )
        functional_sections.append(f"""<article class="panel">
          <div class="statusline"><h3>{_esc(data.get('method'))}</h3><span class="badge {evidence_css}">{_esc(evidence_label)}</span></div>
          <p>{_esc(data.get('interpretation'))}</p>
          {('<p class="note"><strong>16S scope:</strong> this prediction uses only the 16S rRNA S-pool. Target Species T-pool reads and target-species count tables are excluded.</p>' if source_branch == 'ion_16s_s_pool' else '')}
          {('<p class="note"><strong>Target scope:</strong> scores combine T-pool organism abundance with versioned reference annotations. They are not measured gene, pathway, flux, or metabolite abundance.</p>' if source_branch == 'ion_target_species_t_pool' else '')}
          <div class="mini-grid">{table_metrics}</div>
          {filter_metrics}
        </article>""")
    if mode in {"generic_16s", COMBINED_PANEL_MODE} and not has_picrust_function:
        functional_sections.append(_picrust_unavailable_panel(params, unavailable_picrust, identity, mode))
    if mode == COMBINED_PANEL_MODE and not has_target_function:
        ion = report.get("ion_assay") or {}
        target_top = ion.get("top_species", [])[:8]
        context_rows = "".join(
            f'<tr><td><em>{_esc(row.get("species"))}</em></td><td>{int(row.get("total_reads", 0)):,}</td><td>{_fmt(row.get("samples_detected"))}</td><td>Organism-associated genomic potential only</td></tr>'
            for row in target_top
        ) or '<tr><td colspan="4">No Target Species read-support table was available.</td></tr>'
        functional_sections.append(f'''<article class="panel functional-branch target-context">
          <div class="statusline"><h3>Target Species Pool functional context</h3><span class="badge warn">CONTEXT ONLY</span></div>
          <p>The T-pool is a targeted organism-detection assay. It does not sequence a representative gene catalogue, so AntraDrishti does not calculate KO, EC, pathway or metabolite abundance from these reads. Reference-genome functions associated with a read-supported organism remain biological context—not sample-measured function.</p>
          <div class="mini-grid">{_metric('Target mapped reads', f"{int(ion.get('target_mapped_reads', 0)):,}")}{_metric('Species with read support', ion.get('species_with_read_support'))}{_metric('Functional measurement', 'Not supported', 'by targeted species amplicons')}{_metric('Valid output', 'Organism context', 'not pathway abundance')}</div>
          <div class="table-wrap"><table><thead><tr><th>Leading target</th><th>Mapped reads</th><th>Libraries with reads</th><th>Functional interpretation</th></tr></thead><tbody>{context_rows}</tbody></table></div>
        </article>''')
    functional_visuals = []
    # With study groups, the group-summary step redraws these pages with samples grouped under group bands.
    grouped_views = study_groups.get("function_views") or {}
    picrust_src = (f"statistics/group_summary/{grouped_views['picrust2']}" if grouped_views.get("picrust2")
                   else "16s/function/picrust2/functional_profile.html")
    target_src = (f"statistics/group_summary/{grouped_views['target']}" if grouped_views.get("target")
                  else "ion/target_function/target_function/target_functional_profile.html")
    if mode == "generic_16s" and functional_tables:
        functional_visuals.append(f'<h3>16S predicted functions</h3><iframe class="function-view" title="PICRUSt2 functional profile charts" src="{html.escape(picrust_src, quote=True)}" loading="lazy"></iframe>')
    elif mode == COMBINED_PANEL_MODE:
        if has_picrust_function:
            functional_visuals.append(f'<h3>16S community predicted functions</h3><iframe class="function-view" title="16S community PICRUSt2 functional profile charts" src="{html.escape(picrust_src, quote=True)}" loading="lazy"></iframe>')
        if has_target_function:
            functional_visuals.append(f'<h3>Target Species reference-functional potential</h3><iframe class="function-view" title="Target Species reference functional potential charts" src="{html.escape(target_src, quote=True)}" loading="lazy"></iframe>')
    functional_visual = "".join(functional_visuals)

    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        tree = phylogeny_items[0]["data"] if phylogeny_items else {}
        phylogeny_html = phylogeny_section(tree)
    else:
        phylogeny_html = ""
    provenance_summary = {
        "Platform": provenance.get("platform"), "Python": provenance.get("python"),
        "Pipeline files recorded": provenance.get("pipeline_file_count"),
        "Database manifest status": database.get("status"),
    }
    parameter_rows = _rows({
        "Analysis mode": mode, "Read type": params.get("read_type"),
        "Denoiser": params.get("amplicon_denoiser", "dada2"),
        "Target Species strategy": params.get("ion_target_strategy") if mode == COMBINED_PANEL_MODE else None,
        "Input manifest": params.get("input"), "Metadata": params.get("metadata"),
        "Group column": params.get("statistics_group_column"),
    })
    assay_label = {
        "generic_16s": "16S amplicon",
        COMBINED_PANEL_MODE: "Combined 16S Community and Target Panel",
    }.get(mode, str(mode).replace("_", " "))
    nav_items = [
        ("overview", "Run overview"), ("quality", "Quality control"),
        ("taxonomy", "16S community" if mode == COMBINED_PANEL_MODE else "Taxonomy"),
    ]
    if mode == COMBINED_PANEL_MODE:
        nav_items.append(("targets", "Target Species"))
        nav_items.append(("paired", "Paired evidence"))
    nav_items.append(("diversity", "Diversity"))
    if longitudinal_html:
        nav_items.append(("longitudinal", "Over time"))
    if ancom_result_items:
        nav_items.append(("differential", "Differential abundance"))
    if functional_tables or mode == COMBINED_PANEL_MODE:
        nav_items.append(("function", "Functional profile"))
    nav_items.append(("files", "Files & provenance"))
    nav_html = "".join(
        f'<button type="button" class="suite-nav-button{ " is-active" if index == 0 else "" }" '
        f'data-view="{view}" aria-controls="view-{view}" aria-selected="{str(index == 0).lower()}">'
        f'<span class="nav-lens" aria-hidden="true"></span><span class="nav-label">{_esc(label)}</span></button>'
        for index, (view, label) in enumerate(nav_items)
    )
    diversity_gate = (
        '<div class="availability available"><strong>Group statistics available</strong><span>Metadata was supplied; review group sizes and model warnings below.</span></div>'
        if valid_stats_items else
        '<div class="availability unavailable"><strong>Descriptive diversity only</strong><span>The metadata contains no replicated comparison groups. A cohort alpha-diversity boxplot, individual sample points, ordination, distance distribution and clustered distance heatmap remain available; group inference is intentionally withheld.</span></div>'
    )
    diversity_visual = ""
    if diversity_items:
        diversity_mode = {
            "generic_16s": "generic_16s", COMBINED_PANEL_MODE: "ion_16s",
        }.get(mode, mode)
        diversity_visual = f'<iframe class="diversity-view" title="Interactive alpha and beta diversity dashboard" src="statistics/{diversity_mode}/diversity_view/diversity_profile.html" loading="lazy"></iframe>'
        diversity_visual += _phylo_diversity_html(diversity_mode, phylo_diversity_items)
    differential_panel = ""
    if ancom_result_items:
        differential_panel = f'''<section class="suite-panel" id="view-differential" data-panel="differential" aria-labelledby="differential-title">
        <div class="view-heading"><span class="section-kicker">Bias-corrected cohort inference</span><h2 id="differential-title">Differential abundance</h2><p>ANCOM-BC2 results are separated from exploratory diversity statistics and shown with their eligibility, contrast and multiple-testing context.</p></div>
        {ancombc2_html}
        <iframe class="ancombc2-view" title="ANCOM-BC2 differential abundance report" src="statistics/ancombc2/ancombc2/ancombc2_report.html" loading="lazy"></iframe>
        <p><a class="text-link" href="statistics/ancombc2/ancombc2/ancombc2_report.html">Open ANCOM-BC2 report in a full page &rarr;</a></p></section>'''
    target_panel = ""
    paired_panel = ""
    if mode == COMBINED_PANEL_MODE:
        fallback_target_screen = params.get("ion_target_strategy") == "16s_panel_screen"
        target_heading = "Panel-organism 16S research screen" if fallback_target_screen else "Target Species Pool"
        target_kicker = "16S database fallback · not vendor-equivalent" if fallback_target_screen else "Target assay branch"
        target_description = (
            "Candidate panel organisms are screened from species-level 16S taxonomy and S-pool feature-table counts. "
            "Raw T-pool reads received quality control only and were not mapped to vendor target amplicons."
            if fallback_target_screen else
            "Targeted organism detection is reported separately from the 16S Gene Pool and paired by biological sample."
        )
        target_notice = (
            '<div class="alert warning"><strong>Research-screen limitation:</strong> These results are not Ion Reporter '
            'Target Species detections and must not be interpreted using vendor assay sensitivity, specificity, '
            'amplicon normalization or detection thresholds.</div>'
            if fallback_target_screen else ""
        )
        reference_data = target_reference_items[0]["data"] if target_reference_items else {}
        mapping_data = target_mapping_items[0]["data"] if target_mapping_items else {}
        represented = reference_data.get("represented_panel_labels", mapping_data.get("represented_panel_labels", "—"))
        missing = reference_data.get("missing_panel_labels", mapping_data.get("missing_panel_labels", []))
        mapped_panel_reads = sum(_number(item["data"].get("panel_mapped_reads")) for item in target_mapping_items)
        mapped_decoy_reads = sum(_number(item["data"].get("competitive_decoy_mapped_reads")) for item in target_mapping_items)
        mapping_total = mapped_panel_reads + mapped_decoy_reads
        specificity = mapped_panel_reads / mapping_total if mapping_total else 0
        count_label = "S-pool feature reads" if fallback_target_screen else "Raw mapped reads"
        target_panel = f'''<section class="suite-panel" id="view-targets" data-panel="targets" aria-labelledby="targets-title">
        <div class="view-heading"><span class="section-kicker">{_esc(target_kicker)}</span><h2 id="targets-title">{_esc(target_heading)}</h2><p>{_esc(target_description)}</p></div>
        {target_notice}
        {(_ion_target_evidence(report, target_mapping_items, target_reference_items) if not fallback_target_screen else f'<div class="metrics">{_metric("Advertised panel", "73 targets", "72 public Table 1 labels verified")}{_metric("Evidence", count_label)}</div><article class="panel"><p>Counts and normalized values are derived from the 16S S-pool feature table.</p></article>')}{_group_block(study_groups, "target_species", "Target Species by study group") if not fallback_target_screen else ''}</section>'''
        paired_panel = f'''<section class="suite-panel" id="view-paired" data-panel="paired" aria-labelledby="paired-title"><div class="view-heading"><span class="section-kicker">Dual-pool integration</span><h2 id="paired-title">Paired 16S and Target Species evidence</h2><p>Each biological sample is shown across both assay branches without combining incompatible abundance scales.</p></div>{_ion_paired_evidence(report)}</section>'''
    panel_overlay_html = ""
    if panel_overlay_items:
        overlay = panel_overlay_items[0]["data"]
        panel_overlay_html = f'''<section aria-labelledby="panel-overlay"><h2 id="panel-overlay">Target-panel organisms in the 16S profile</h2>
        <div class="metrics">{_metric('Vendor-advertised targets', overlay.get('vendor_advertised_targets', 73))}{_metric('Verified public labels', overlay.get('verified_public_catalogue_labels', 72))}{_metric('Supported in cohort', overlay.get('panel_labels_supported_in_cohort', 0))}{_metric('Sample detections', overlay.get('sample_panel_detections', 0))}</div>
        <article class="panel"><p>AntraDrishti retained the complete broad-database taxonomy and overlaid the verified target-panel catalogue. These entries are species-level 16S taxonomy support, not confirmation by the separate Target Species Pool.</p><p><a class="text-link" href="16s/panel_overlay/panel_overlay/panel_species_detection.tsv">Open panel-overlay detection table &rarr;</a></p></article></section>'''
    read_count_html = ""
    if taxonomy_abundance_items:
        abundance = taxonomy_abundance_items[0]["data"]
        read_count_html = f'''<section aria-labelledby="read-support"><h2 id="read-support">Absolute read support</h2><div class="metrics">{_metric('Feature-table reads', int(_number(abundance.get('total_feature_table_reads'))))}{_metric('Samples', abundance.get('samples'))}{_metric('Ranks reported', len(abundance.get('ranks', [])))}</div><article class="panel"><p>Every taxonomic rank retains absolute feature-table read counts together with relative abundance.</p><p><a class="text-link" href="16s/phylogeny_view/taxonomy_abundance/taxonomy_rank_abundance.tsv">Open count and relative-abundance table &rarr;</a></p></article></section>'''
    taxonomy_body = '<section aria-labelledby="composition"><h2 id="composition">Taxonomic composition</h2><iframe class="taxonomy-view" title="Interactive multi-rank taxonomic composition" src="16s/phylogeny_view/taxonomy_profile.html" loading="lazy"></iframe></section>' + phylogeny_html
    orientation_items = _lookup(report, "orientation_summary")
    orientation_html = ""
    if orientation_items:
        orient = orientation_items[0]["data"]
        orientation_html = (
            '<section aria-labelledby="asv-orientation"><h2 id="asv-orientation">ASV orientation</h2><div class="metrics">'
            f"{_metric('ASVs from DADA2', orient.get('input_features', 0))}{_metric('ASVs after merging', orient.get('output_features', 0))}"
            f"{_metric('Reverse-complemented reads', format(float(orient.get('reverse_complemented_read_fraction', 0)), '.1%'))}"
            f"{_metric('Duplicate ASVs merged', orient.get('features_merged_away', 0))}</div>"
            '<article class="panel"><p>Ion reads come from both DNA strands, so the same amplicon can appear as two ASVs. '
            'Each ASV was classified in both orientations with the SILVA classifier and kept in the orientation that gave the '
            'better assignment; reverse-complement duplicates were merged by summing their counts. Read totals are unchanged. '
            f"{_esc(format(float(orient.get('unassigned_in_both_orientations_read_fraction', 0)), '.1%'))} of reads belong to ASVs "
            'that were unassigned in both orientations and were left as sequenced.</p>'
            '<p><a class="text-link" href="ion/16s/orientation/oriented/orientation_decisions.tsv">Open per-ASV orientation decisions &rarr;</a></p></article></section>'
        )
    taxonomy_body += read_count_html + orientation_html + panel_overlay_html
    function_heading = (
        "Functional potential and assay scope" if mode == COMBINED_PANEL_MODE
        else "Predicted metabolic pathways"
    )
    ion_overview = ""
    if mode == COMBINED_PANEL_MODE:
        ion = report.get("ion_assay") or {}
        ion_overview = f'''<section aria-labelledby="ion-evidence-map"><div class="section-heading"><div><span class="section-kicker">Dual-pool assay</span><h2 id="ion-evidence-map">Scientific evidence map</h2></div></div>
        <div class="branch-grid"><article class="branch-card branch-16s"><span>16S Gene Pool · S</span><h3>Community profiling</h3><strong>{int(ion.get('feature_table_reads_16s', 0)):,}</strong><p>feature-table reads supporting broad 16S taxonomy, phylogeny and descriptive diversity.</p></article>
        <article class="branch-card branch-target"><span>Target Species Pool · T</span><h3>Competitive target mapping</h3><strong>{int(ion.get('target_mapped_reads', 0)):,}</strong><p>panel-mapped reads reported independently from the 16S abundance scale.</p></article></div>
        <div class="evidence-note"><strong>Interpretation boundary</strong><span>AntraDrishti joins the two branches by biological sample, but does not treat target-mapping counts as 16S relative abundance or as vendor-calibrated clinical calls.</span></div></section>'''
    functional_panel = ""
    if functional_tables or mode == COMBINED_PANEL_MODE:
        functional_panel = f'''<section class="suite-panel" id="view-function" data-panel="function" aria-labelledby="function-title"><div class="view-heading"><span class="section-kicker">Functional evidence</span><h2 id="function-title">{_esc(function_heading)}</h2><p>Marker-gene predictions and target-organism reference potential are kept visually and scientifically distinct.</p></div>{''.join(functional_sections)}{functional_visual}{_group_block(study_groups, "functions", "Functional profile by study group")}
        <p class="note"><strong>Evidence matters:</strong> PICRUSt2 estimates S-pool pathway potential from marker-gene placement and copy-number models. The T-pool module estimates detection-weighted potential from versioned organism references. Neither measures gene expression, pathway activity or metabolite concentration.</p></section>'''

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AntraDrishti analysis report</title><script>document.documentElement.classList.add('js')</script>
<style>
:root{{--ink:#1b2440;--muted:#626c80;--line:#dde3eb;--paper:#fff;--bg:#eef2f5;--brand:#14877e;--brand2:#1c234d;--brand3:#30396f;--rust:#d78324;--saffron:#efae45;--coral:#cf6655;--ok:#167447;--warn:#955900;--bad:#a52b2b;--nav:#171d43;--nav-soft:#252d61}}
*{{box-sizing:border-box}}html{{scroll-behavior:smooth}}body{{margin:0;background:radial-gradient(circle at 0 0,#dcf2ee 0,transparent 30rem),linear-gradient(180deg,#f7f9fb 0,var(--bg) 52rem);color:var(--ink);font:16px/1.6 Arial,Helvetica,sans-serif}}
header.hero{{position:relative;isolation:isolate;overflow:hidden;min-height:332px;background:radial-gradient(circle at 88% 20%,#efae4530,transparent 20rem),linear-gradient(122deg,#151b42 0%,#273064 55%,#126c68 145%);color:white;border-bottom:1px solid #ffffff1f}}
.hero-inner{{position:relative;z-index:2;max-width:1440px;margin:auto;padding:2.45rem 2rem 2.25rem;display:grid;grid-template-columns:minmax(0,1.15fr) minmax(290px,.85fr);align-items:center;gap:2rem}}
.brand-lockup{{max-width:780px}}.journal-line{{display:flex;align-items:center;gap:.7rem;color:#f5c56f;font-size:.73rem;font-weight:800;letter-spacing:.2em;text-transform:uppercase}}.journal-line:before{{content:"";width:34px;height:2px;background:var(--saffron)}}
.report-brand-row{{display:flex;align-items:center;gap:.9rem;margin:.45rem 0 .1rem}}.report-mark{{width:54px;height:54px;flex:0 0 auto;fill:none;stroke:#d9f4ee;stroke-width:1.5}}.report-mark>circle{{stroke:#ffffff45}}.report-mark .mark-eye{{stroke:#72d4c9}}.report-mark .mark-gut{{stroke:#f5c56f;stroke-width:2.4;stroke-linecap:round}}.report-mark .mark-focus{{fill:#f5c56f;stroke:none}}
.wordmark{{margin:0;font:700 clamp(3rem,6.2vw,4.9rem)/.98 Georgia,"Times New Roman",serif;letter-spacing:-.055em;color:white}}header h1{{margin:.55rem 0 .2rem;font:400 clamp(1.45rem,2.6vw,2.1rem)/1.18 Georgia,"Times New Roman",serif;letter-spacing:-.025em}}.work-statement{{margin:.45rem 0 0;color:#f5c56f;font-size:.96rem;font-style:italic;font-weight:600}}
.hero-summary{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1px;margin-top:1.35rem;max-width:720px;overflow:hidden;border:1px solid #ffffff24;border-radius:14px;background:#ffffff18;backdrop-filter:blur(14px)}}.hero-summary-item{{padding:.78rem .9rem;background:#10163436}}.hero-summary-item span,.hero-summary-item strong{{display:block}}.hero-summary-item span{{color:#bdc6df;font-size:.67rem;font-weight:800;letter-spacing:.09em;text-transform:uppercase}}.hero-summary-item strong{{margin-top:.12rem;color:white;font-size:.86rem;overflow-wrap:anywhere}}.hero-summary-item .badge{{display:inline-flex;margin-top:.15rem}}
.hero-art{{position:absolute;z-index:1;inset:-7% -2% -7% 48%;opacity:.86;pointer-events:none}}.hero-art svg{{width:100%;height:100%;overflow:visible}}.insight-orbit{{fill:none;stroke:#ffffff20;stroke-width:1;stroke-dasharray:5 10}}.insight-eye{{fill:#ffffff07;stroke:#72d4c9;stroke-width:2}}.insight-gut{{fill:none;stroke:#f5c56f;stroke-width:5;stroke-linecap:round}}.microbe-symbol{{filter:drop-shadow(0 0 7px #72d4c955)}}.microbe-body{{fill:#72d4c9;stroke:#ffffffb8;stroke-width:1.6}}.microbe-detail{{fill:none;stroke:#17385d;stroke-width:1.15;stroke-linecap:round;opacity:.72}}.microbe-halo{{fill:none;stroke:#ffffff9f;stroke-width:10;stroke-linecap:round;stroke-linejoin:round}}.microbe-branch{{fill:none;stroke:#72d4c9;stroke-width:7;stroke-linecap:round;stroke-linejoin:round}}.insight-orbit.secondary{{transform-box:fill-box;transform-origin:center;animation:insight-orbit 26s linear infinite reverse}}@keyframes insight-orbit{{to{{transform:rotate(360deg)}}}}
main{{max-width:1120px;margin:auto;padding:1.5rem}}.suite-statusbar{{position:sticky;top:0;z-index:30;background:#141a3df2;color:#e9edf9;border-bottom:1px solid #ffffff16;backdrop-filter:blur(12px)}}.suite-statusbar-inner{{max-width:1440px;margin:auto;padding:.72rem 1.5rem;display:flex;align-items:center;gap:1.2rem;flex-wrap:wrap}}.suite-statusbar strong{{font-family:Georgia,"Times New Roman",serif;font-size:1.02rem;color:#f5c56f}}.suite-statusbar span{{font-size:.8rem;color:#cbd2e8}}.suite-statusbar .status-spacer{{margin-left:auto}}
.suite-layout{{max-width:1440px;margin:auto;display:grid;grid-template-columns:270px minmax(0,1fr);align-items:start;background:var(--paper);border-right:1px solid var(--line);box-shadow:0 24px 65px #151b4216}}.suite-nav{{position:sticky;top:50px;align-self:start;min-height:calc(100vh - 50px);max-height:calc(100vh - 50px);overflow:auto;padding:1.65rem 1rem;background:linear-gradient(180deg,var(--nav),#202853 70%,#163f47);color:white;border-right:1px solid #0f1536}}.suite-nav-title{{margin:0 0 1rem;padding:0 .65rem;color:#f5c56f;font-size:.7rem;font-weight:800;letter-spacing:.16em;text-transform:uppercase}}
.suite-nav-button{{width:100%;display:grid;grid-template-columns:1.15rem minmax(0,1fr);align-items:center;gap:.65rem;margin:.22rem 0;padding:.78rem .75rem;border:1px solid transparent;border-radius:11px;background:transparent;color:#e8ebf6;font:600 .9rem/1.22 Arial,Helvetica,sans-serif;text-align:left;cursor:pointer;transition:.16s ease}}.suite-nav-button:hover{{background:#ffffff0d;border-color:#ffffff12}}.suite-nav-button.is-active{{background:linear-gradient(115deg,#14877e,#1c726e);border-color:#83d6cd66;box-shadow:0 10px 25px #090d252f;color:white}}.nav-lens{{position:relative;width:15px;height:10px;border:1.5px solid #8e99b8;border-radius:50% 50% 46% 46%;transform:rotate(-7deg)}}.nav-lens:after{{content:"";position:absolute;inset:2px 4px;border-radius:50%;background:#8e99b8}}.suite-nav-button.is-active .nav-lens{{border-color:#f5c56f}}.suite-nav-button.is-active .nav-lens:after{{background:#f5c56f}}.nav-label{{min-width:0}}.suite-nav-meta{{margin-top:1.5rem;padding:1rem .7rem;border-top:1px solid #ffffff1f}}.suite-nav-meta strong,.suite-nav-meta span{{display:block}}.suite-nav-meta strong{{color:#fff}}.suite-nav-meta span{{color:#aeb7d0;font-size:.79rem;margin-top:.3rem}}
main.suite-main{{max-width:none;width:100%;margin:0;padding:2.4rem 2.65rem 4rem;min-width:0;background:linear-gradient(180deg,#fff,#fbfcfd)}}.suite-panel{{margin:0}}.js .suite-panel{{display:none}}.js .suite-panel.is-active{{display:block}}.view-heading{{position:relative;padding:0 0 1.4rem 1.25rem;border-bottom:1px solid var(--line);margin-bottom:1.6rem}}.view-heading:before{{content:"";position:absolute;left:0;top:.25rem;width:4px;height:calc(100% - 1.9rem);min-height:42px;border-radius:4px;background:linear-gradient(var(--saffron),var(--brand))}}.view-heading h2{{color:var(--brand2);font-size:clamp(2rem,3vw,2.85rem);line-height:1.08;margin:.2rem 0 .5rem}}.view-heading p{{max-width:840px;margin:0;color:var(--muted);font-size:1rem}}
.command-strip{{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:.85rem;margin:1rem 0 1.65rem}}.command-item{{position:relative;min-height:112px;padding:1.1rem 1.15rem 1rem;border:1px solid var(--line);border-radius:15px;background:white;overflow:hidden;box-shadow:0 8px 25px #151b420a}}.command-item:after{{content:"";position:absolute;inset:auto 0 0;height:4px;background:var(--brand)}}.command-item:nth-child(2):after{{background:var(--rust)}}.command-item:nth-child(3):after{{background:#4d9f73}}.command-item:nth-child(4):after{{background:var(--coral)}}.command-item span,.command-item strong{{display:block}}.command-item span{{color:var(--muted);font-size:.72rem;text-transform:uppercase;letter-spacing:.08em}}.command-item strong{{color:var(--brand2);font:700 1.35rem/1.2 Georgia,"Times New Roman",serif;margin-top:.42rem;overflow-wrap:anywhere}}
.branch-grid{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1rem;margin:1rem 0}}.branch-card{{position:relative;overflow:hidden;padding:1.4rem 1.5rem;border:1px solid var(--line);border-radius:18px;background:linear-gradient(145deg,#fff,#f8fbfb);box-shadow:0 10px 28px #151b420c}}.branch-card:before{{content:"";position:absolute;inset:0 auto 0 0;width:6px;background:var(--brand)}}.branch-card.branch-target:before{{background:var(--rust)}}.branch-card>span{{color:var(--muted);font-size:.73rem;font-weight:800;letter-spacing:.1em;text-transform:uppercase}}.branch-card h3{{color:var(--brand2);margin:.4rem 0 .25rem;text-transform:none}}.branch-card strong{{display:block;font:700 2.15rem/1.1 Georgia,"Times New Roman",serif;color:var(--brand2)}}.branch-card p{{margin:.55rem 0 0;color:var(--muted)}}
.availability{{display:flex;align-items:flex-start;gap:1rem;padding:1rem 1.1rem;border-left:5px solid;margin:1rem 0;background:white;border-radius:0 12px 12px 0}}.availability strong,.availability span{{display:block}}.availability span{{color:var(--muted);font-size:.88rem;margin-top:.15rem}}.availability.available{{border-left-color:var(--ok)}}.availability.unavailable{{border-left-color:var(--warn);background:#fffaf0}}
.evidence-note{{display:grid;grid-template-columns:minmax(145px,.28fr) minmax(0,1fr);gap:1rem;margin:1rem 0;padding:1.08rem 1.2rem;border-left:5px solid var(--brand);border-radius:0 13px 13px 0;background:linear-gradient(90deg,#eaf7f5,#f7fbfa)}}.evidence-note strong{{color:var(--brand2)}}.evidence-note span{{color:var(--muted)}}
.statusline{{display:flex;gap:.7rem;align-items:center;flex-wrap:wrap}}.badge{{display:inline-flex;align-items:center;border-radius:999px;padding:.24rem .66rem;font-size:.73rem;font-weight:800;letter-spacing:.045em}}.badge.pass{{background:#d9f4e6;color:#0c6037}}.badge.warn{{background:#fff0c7;color:#754300}}.badge.fail{{background:#ffe0e0;color:#8c1d1d}}.badge.neutral{{background:#e8eeeb;color:#53625d}}
.metrics,.mini-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:.85rem;margin:1.2rem 0}}.metric,.panel,.output-card,.alert{{background:var(--paper);border:1px solid var(--line);border-radius:15px;box-shadow:0 7px 22px #151b4209}}.metric{{position:relative;padding:1.05rem;overflow:hidden}}.metric:before{{content:"";position:absolute;left:0;top:0;bottom:0;width:3px;background:#9bcfc9}}.metric strong{{font:700 1.5rem/1.2 Georgia,"Times New Roman",serif;display:block;overflow-wrap:anywhere;color:var(--brand2)}}.metric-label,.metric-note{{color:var(--muted);display:block;font-size:.82rem}}.metric-note{{margin-top:.25rem}}
section{{margin:2.25rem 0}}h2{{color:var(--brand2);font:600 1.58rem/1.2 Georgia,"Times New Roman",serif;margin:0 0 .85rem;letter-spacing:-.015em}}h3{{margin:.1rem 0 1rem;color:var(--brand2);text-transform:none}}.panel{{padding:1.3rem;margin:1rem 0}}.section-heading{{display:flex;align-items:end;justify-content:space-between;gap:1rem;flex-wrap:wrap;margin-bottom:.75rem}}.section-heading h2{{margin:.18rem 0 0}}.section-kicker{{color:var(--rust);font-size:.72rem;font-weight:800;letter-spacing:.14em;text-transform:uppercase}}.text-link{{font-weight:700;text-decoration:none}}
.qc-table th:nth-child(1){{min-width:185px}}.qc-table th:nth-child(2){{min-width:160px}}.read-cell>span:first-child{{font-variant-numeric:tabular-nums}}.qcbar-track{{display:block;width:100%;height:5px;margin-top:6px;background:#e5ece8;border-radius:5px;overflow:hidden}}.qcbar-track span{{display:block;height:100%;background:var(--brand);border-radius:5px}}
.target-bars{{padding:1rem 1.2rem}}.target-bar-row{{display:grid;grid-template-columns:minmax(210px,1.1fr) minmax(180px,2fr) 95px;align-items:center;gap:1rem;padding:.55rem 0;border-bottom:1px solid #edf0ee}}.target-bar-row:last-child{{border-bottom:0}}.target-bar-row>div:first-child span{{display:block;color:var(--muted);font-size:.72rem}}.target-bar-row>strong{{font-variant-numeric:tabular-nums;text-align:right}}.target-bar-track{{height:10px;border-radius:999px;background:#e7ece9;overflow:hidden}}.target-bar-track span{{display:block;height:100%;border-radius:999px;background:linear-gradient(90deg,var(--brand),#46a181)}}
.target-heatmap-wrap{{max-height:720px}}.target-heatmap{{min-width:1050px;font-size:.72rem}}.target-heatmap th:first-child{{position:sticky;left:0;z-index:2;min-width:190px;background:#edf5f1}}.target-heatmap thead th{{position:sticky;top:0;z-index:3;writing-mode:vertical-rl;transform:rotate(180deg);height:86px;min-width:56px;text-align:left;white-space:nowrap}}.target-heatmap .pooled-col{{font-weight:700;min-width:64px}}.target-heatmap td.pooled-col{{color:#0b2a22}}.target-heatmap .pooled-last{{border-right:3px solid #20302d!important}}.target-heatmap thead th:first-child{{writing-mode:horizontal-tb;transform:none;height:auto}}.target-heatmap td{{padding:.45rem .28rem;text-align:center;font-variant-numeric:tabular-nums;color:#17322b;border:1px solid white}}.paired-table td:nth-child(2),.paired-table td:nth-child(3),.paired-table td:nth-child(4){{font-variant-numeric:tabular-nums}}
.context-tools{{display:flex;gap:.75rem;align-items:center;flex-wrap:wrap;margin:1rem 0}}.context-tools>label{{font-weight:700}}.context-tools input[type=search],.context-tools select{{padding:.72rem .85rem;border:1px solid var(--line);border-radius:8px;background:white;font:inherit}}.context-tools input[type=search]{{flex:1;min-width:260px}}.context-tools select{{min-width:220px}}.context-check{{display:flex;align-items:center;gap:.45rem}}.context-evidence-summary{{font-variant-numeric:tabular-nums}}.target-context-wrap{{max-height:820px}}.target-context-table{{min-width:1800px;font-size:.79rem}}.target-context-table thead th{{position:sticky;top:0;z-index:2}}.target-context-table td:first-child{{min-width:165px}}.target-context-table td:nth-child(2){{min-width:170px}}.target-context-table td:nth-child(3){{min-width:220px}}.target-context-table td:nth-child(4){{min-width:300px}}.target-context-table td:nth-child(5){{min-width:180px}}.target-context-table td:nth-child(6){{min-width:300px}}.target-context-table td:nth-child(7){{min-width:300px}}.target-context-table tr.context-hidden{{display:none}}.reference-stack{{display:grid;gap:.55rem}}.reference-paper{{display:block;padding:.55rem .65rem;border:1px solid var(--line);border-radius:8px;background:#f4faf7;text-decoration:none;line-height:1.35}}.reference-paper strong,.reference-paper span{{display:block}}.reference-paper span{{margin-top:.22rem;color:var(--muted);font-size:.72rem}}.reference-search{{font-weight:700;text-decoration:none}}
.alert{{padding:1.05rem 1.15rem;border-left:5px solid}}.alert ul{{margin:.5rem 0 0;padding-left:1.3rem}}.alert.warning{{border-left-color:#e39a23;background:#fffaf0}}.alert.success{{border-left-color:var(--ok);background:#f1fbf6}}
table{{border-collapse:separate;border-spacing:0;width:100%;background:white}}th,td{{padding:.78rem .9rem;border-bottom:1px solid var(--line);text-align:left;vertical-align:top;overflow-wrap:anywhere}}th{{color:var(--muted);font-weight:700}}thead th{{position:sticky;top:0;z-index:1;background:#e9eef4;color:var(--brand2)}}tbody tr:nth-child(even) td{{background:#fbfcfd}}tbody tr:hover td{{background:#f3f8f7}}
.table-wrap{{border:1px solid var(--line);border-radius:15px;overflow:auto;background:white;box-shadow:0 6px 20px #151b4207}}.output-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:.8rem}}.output-card{{position:relative;padding:1.05rem 1.1rem;text-decoration:none;color:var(--brand2);transition:.16s;overflow:hidden}}.output-card:after{{content:"";position:absolute;inset:auto 0 0;height:3px;background:linear-gradient(90deg,var(--brand),var(--saffron))}}.output-card:hover{{border-color:#9bcfc9;transform:translateY(-2px);box-shadow:0 12px 28px #151b4215}}.output-card span{{display:block;color:var(--muted);font-size:.85rem;margin-top:.25rem}}
iframe{{display:block;width:100%;border:1px solid var(--line);border-radius:12px;background:white;box-shadow:0 8px 26px #151b420b}}iframe.tree-view{{height:1180px}}iframe.taxonomy-view{{height:1120px}}iframe.function-view{{height:1550px}}.target-heatmap thead th[colspan]{{writing-mode:horizontal-tb;transform:none;height:auto;text-align:center;position:static}}.group-band-cell{{padding:2px 1px!important}}.group-band-cell span{{display:block;border-radius:3px;color:#fff;font-weight:700;font-size:11px;padding:2px 4px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}}
iframe.group-view{{width:100%;height:1400px;border:1px solid #dfe6e3;border-radius:8px;background:white}}
.group-block{{margin-top:2rem;padding-top:1.4rem;border-top:2px solid #dfe6e3}}.group-chips{{display:flex;flex-wrap:wrap;gap:.5rem;margin:.2rem 0 .8rem}}
.heat-scale{{display:flex;flex-wrap:wrap;align-items:center;gap:.25rem .6rem;margin:.5rem 0 .2rem;font-size:.78rem;color:var(--muted)}}.heat-scale em{{font-style:normal}}.heat-scale span{{display:inline-flex;align-items:center;gap:.25rem}}.heat-scale i{{display:inline-block;width:1.8rem;height:.8rem;border:1px solid var(--line)}}
.group-chip{{display:inline-flex;align-items:center;gap:.25rem;padding:.25rem .7rem;border:1px solid #dfe6e3;border-radius:999px;background:white;font-size:.88rem}}.group-dot{{display:inline-block;width:.65rem;height:.65rem;border-radius:50%;margin-right:.35rem;vertical-align:0}}
iframe.diversity-view{{height:1180px}}iframe.ancombc2-view{{height:1050px}}
details{{background:white;border:1px solid var(--line);border-radius:13px;padding:1rem 1.1rem}}summary{{cursor:pointer;font-weight:700;color:var(--brand2)}}details table{{margin-top:.8rem}}.note{{color:var(--muted);font-size:.9rem}}footer{{max-width:1440px;margin:auto;padding:1.35rem 2rem 2rem;color:#cbd2e8;background:linear-gradient(90deg,var(--nav),#1b3d49);border-top:3px solid var(--saffron)}}footer strong{{color:#fff}}a{{color:#117b74}}
@media(max-width:900px){{.hero-inner{{grid-template-columns:1fr;padding-right:1.4rem}}.hero-art{{inset:12% -20% -10% 36%;opacity:.28}}.suite-layout{{display:block;border:0}}.suite-nav{{position:sticky;top:47px;z-index:24;min-height:0;max-height:none;display:flex;gap:.35rem;overflow-x:auto;padding:.65rem .8rem;border-right:0;border-bottom:1px solid #ffffff1f;scrollbar-width:none;scroll-snap-type:x proximity}}.suite-nav::-webkit-scrollbar{{display:none}}.suite-nav-title,.suite-nav-meta{{display:none}}.suite-nav-button{{width:auto;min-width:max-content;display:flex;padding:.62rem .72rem;scroll-snap-align:start}}main.suite-main{{padding:1.65rem 1.35rem 3rem}}.command-strip{{grid-template-columns:repeat(2,minmax(0,1fr))}}.branch-grid{{grid-template-columns:1fr}}.target-bar-row{{grid-template-columns:minmax(150px,1fr) minmax(120px,1.5fr) 80px}}}}
@media(max-width:760px){{header.hero{{min-height:0}}.hero-inner{{display:block;padding:1.8rem 1.05rem 1.55rem}}.report-brand-row{{gap:.62rem}}.report-mark{{width:42px;height:42px}}.wordmark{{font-size:clamp(2.55rem,13vw,4rem)}}header h1{{font-size:1.35rem}}.hero-summary{{grid-template-columns:1fr 1fr;margin-top:1rem}}.hero-summary-item{{padding:.65rem .7rem}}.hero-art{{inset:28% -35% -12% 25%;opacity:.2}}.suite-statusbar-inner{{gap:.7rem;padding:.62rem .9rem}}.suite-statusbar-inner>span:not(.status-spacer),.suite-statusbar .status-spacer{{display:none}}main.suite-main{{padding:1.3rem .9rem 2.5rem}}.view-heading{{padding-left:.9rem}}.view-heading h2{{font-size:2rem}}.command-strip{{gap:.6rem}}.command-item{{min-height:98px;padding:.9rem}}.evidence-note{{grid-template-columns:1fr;gap:.35rem}}th,td{{padding:.62rem}}.panel{{overflow-x:auto;padding:1rem}}.hide-mobile{{display:none}}}}
@media(prefers-reduced-motion:reduce){{*{{animation-duration:.01ms!important;animation-iteration-count:1!important;scroll-behavior:auto!important}}}}
@media print{{body{{background:white}}header.hero{{min-height:0;background:white;color:black;border-top:4px solid #222}}.hero-inner{{display:block;padding:1rem 0}}.wordmark{{color:#111}}.report-mark{{stroke:#222}}.work-statement{{color:#7b4c00}}.hero-summary{{border-color:#ccc;background:white}}.hero-summary-item{{background:white}}.hero-summary-item span,.hero-summary-item strong{{color:#222}}.hero-art,.suite-nav,.suite-statusbar{{display:none}}.suite-layout{{display:block;border:0;box-shadow:none}}.js .suite-panel{{display:block;break-before:page}}.js .suite-panel:first-child{{break-before:auto}}main,main.suite-main,footer{{max-width:none;padding:1rem 0;background:white;color:#222}}.panel,.metric,.output-card,.table-wrap,iframe{{box-shadow:none}}}}
</style></head><body>
<header class="hero"><div class="hero-art" aria-hidden="true"><svg viewBox="0 0 600 360" preserveAspectRatio="xMidYMid slice">
<circle class="insight-orbit" cx="390" cy="180" r="145"/><circle class="insight-orbit secondary" cx="390" cy="180" r="108"/>
<path class="insight-eye" d="M205 180c46-72 108-108 185-108s139 36 185 108c-46 72-108 108-185 108S251 252 205 180Z"/>
<path class="insight-gut" d="M338 124c0-35 108-35 108 2 0 34-84 22-84 59 0 36 84 18 84 56 0 21-27 31-54 28"/>
<g class="microbe-symbol microbe-bifidobacterium" transform="translate(246 112) rotate(-18)"><path class="microbe-halo" d="M0 9V-4M0-2-9-12M0-2 9-12"/><path class="microbe-branch" d="M0 9V-4M0-2-9-12M0-2 9-12"/></g>
<g class="microbe-symbol microbe-faecalibacterium" transform="translate(544 126) rotate(20)"><rect class="microbe-body" x="-12" y="-5" width="24" height="10" rx="5"/><path class="microbe-detail" d="M-3-3.7v7.4M4-3.2v6.4"/></g>
<g class="microbe-symbol microbe-akkermansia" transform="translate(390 180) rotate(-12)"><ellipse class="microbe-body" rx="12" ry="9"/><path class="microbe-detail" d="M-7-1c4-5 10-5 15 0M-6 3.5c4-3.5 9-3.5 12 0"/></g>
<g class="microbe-symbol microbe-lactobacillus" transform="translate(520 272) rotate(-28)"><rect class="microbe-body" x="-19" y="-4.5" width="12" height="9" rx="4.5"/><rect class="microbe-body" x="-4.5" y="-4.5" width="12" height="9" rx="4.5"/><rect class="microbe-body" x="10" y="-4.5" width="12" height="9" rx="4.5"/></g>
</svg></div><div class="hero-inner"><div class="brand-lockup"><div class="journal-line">Gut microbiome research platform</div><div class="report-brand-row"><svg class="report-mark" viewBox="0 0 48 48" aria-hidden="true"><circle cx="24" cy="24" r="21"/><path class="mark-eye" d="M8 24c4.6-7 9.9-10.5 16-10.5S35.4 17 40 24c-4.6 7-9.9 10.5-16 10.5S12.6 31 8 24Z"/><path class="mark-gut" d="M18.5 20.2c0-3.6 11-3.6 11 0 0 3.4-8.8 2.2-8.8 5.8 0 3.4 8.8 1.9 8.8 5.4"/><circle class="mark-focus" cx="24" cy="24" r="2.2"/></svg><div class="wordmark">AntraDrishti</div></div><h1>Insight into the intestinal microbiome</h1><p class="work-statement">Integrated community and targeted-species analysis for gut microbiome research</p>
<div class="hero-summary" aria-label="Report identity"><div class="hero-summary-item"><span>Analysis status</span>{_status(run_status)}</div><div class="hero-summary-item"><span>Assay</span><strong>{_esc(assay_label)}</strong></div><div class="hero-summary-item"><span>Study set</span><strong>{_fmt(validation.get('samples'))} samples &middot; {_fmt(validation.get('libraries'))} libraries</strong></div><div class="hero-summary-item"><span>Report generated</span><strong>{_esc(generated)}</strong></div></div></div></div></header>
<div class="suite-statusbar"><div class="suite-statusbar-inner"><strong>AntraDrishti Results Suite</strong><span>{_esc(assay_label)}</span><span>Read type: {_esc(params.get('read_type'))}</span><span class="status-spacer">Run status</span>{_status(run_status)}</div></div>
<div class="suite-layout"><nav class="suite-nav" aria-label="Report views"><p class="suite-nav-title">Analysis views</p>{nav_html}<div class="suite-nav-meta"><strong>{_esc(assay_label)}</strong><span>{_fmt(validation.get('samples'))} samples &middot; {_fmt(validation.get('libraries'))} libraries</span><span>{_fmt(report.get('file_count'))} output files</span></div></nav>
<main class="suite-main" id="suite-main">
<section class="suite-panel is-active" id="view-overview" data-panel="overview" aria-labelledby="overview-title"><div class="view-heading"><span class="section-kicker">Run command center</span><h2 id="overview-title">Run overview</h2><p>Operational status, assay routing and the parameters needed to interpret this analysis.</p></div>
<div class="command-strip"><div class="command-item"><span>Run completeness</span><strong>{_esc(run_status)}</strong></div><div class="command-item"><span>Samples</span><strong>{_fmt(validation.get('samples'))}</strong></div><div class="command-item"><span>Libraries</span><strong>{_fmt(validation.get('libraries'))}</strong></div><div class="command-item"><span>Result files</span><strong>{_fmt(report.get('file_count'))}</strong></div></div>
    {warning_html}{ion_overview}<section aria-labelledby="routing"><h2 id="routing">Assay routing</h2><div class="table-wrap"><table><thead><tr><th>Analysis branch</th><th>Libraries</th></tr></thead><tbody>{branch_rows}</tbody></table></div></section><section aria-labelledby="run-parameters"><h2 id="run-parameters">Run parameters</h2><div class="panel"><table><tbody>{parameter_rows}</tbody></table></div></section></section>

<section class="suite-panel" id="view-quality" data-panel="quality" aria-labelledby="quality-title"><div class="view-heading"><span class="section-kicker">Sequencing and controls</span><h2 id="quality-title">Quality control</h2><p>Input validation, read-level evidence and positive- and negative-control status.</p></div>{fastq_qc_html}{mock_quality_html}
<section aria-labelledby="contamination"><h2 id="contamination">Contamination controls</h2><div class="table-wrap"><table><thead><tr><th>Assay</th><th>Negative controls</th><th>Biological samples</th><th>Flagged features</th><th>Removal enabled</th></tr></thead><tbody>{contamination_html}</tbody></table></div></section></section>

    <section class="suite-panel" id="view-taxonomy" data-panel="taxonomy" aria-labelledby="taxonomy-title"><div class="view-heading"><span class="section-kicker">Organism identification</span><h2 id="taxonomy-title">Taxonomic profile</h2><p>Explore organism abundance and lineage from domain through species, with assay-appropriate evidence.</p></div>{taxonomy_body}{_group_block(study_groups, "sixteen_s", "16S community by study group")}</section>
    {target_panel}
    {paired_panel}
<section class="suite-panel" id="view-diversity" data-panel="diversity" aria-labelledby="diversity-title"><div class="view-heading"><span class="section-kicker">Within- and between-sample ecology</span><h2 id="diversity-title">Alpha and beta diversity</h2><p>Richness, evenness and community separation are shown only at the statistical strength supported by the metadata and cohort size.</p></div>{diversity_gate}{diversity_visual}{''.join(stats_sections)}{_longitudinal_note(longitudinal_items)}
<p class="note">Available interactive views include Observed features, Shannon, Simpson and Pielou as box+jitter, raincloud or point plots; Bray-Curtis and Jaccard as PCoA, within-group distance boxplots or clustered sample-distance heatmaps. Tree-aware Faith PD and UniFrac are reported only when a valid phylogenetic core-diversity result exists. Inferential labels require valid groups, adequate replication, dispersion review and multiple-testing control.</p></section>
{f'<section class="suite-panel" id="view-longitudinal" data-panel="longitudinal" aria-labelledby="longitudinal-title"><div class="view-heading"><span class="section-kicker">Repeated samples</span><h2 id="longitudinal-title">Change over time</h2><p>Each subject is followed across timepoints and compared with their own baseline.</p></div>{longitudinal_html}</section>' if longitudinal_html else ''}
{differential_panel}

    {functional_panel}

<section class="suite-panel" id="view-files" data-panel="files" aria-labelledby="files-title"><div class="view-heading"><span class="section-kicker">Reproducibility and export</span><h2 id="files-title">Files and provenance</h2><p>Reference releases, analysis tables and machine-readable audit information.</p></div>
<section aria-labelledby="databases"><h2 id="databases">Reference databases</h2><div class="table-wrap"><table><thead><tr><th>Database</th><th>Release</th><th>Reference</th></tr></thead><tbody>{db_html}</tbody></table></div></section>
<section aria-labelledby="outputs"><h2 id="outputs">Results and supporting files</h2><div class="output-grid">{links}</div><p class="note">A link may be absent when its optional analysis branch was disabled.</p></section>
<section aria-labelledby="provenance"><h2 id="provenance">Technical provenance</h2><details><summary>Show reproducibility details</summary><table><tbody>{_rows(provenance_summary)}</tbody></table><p><a href="run_provenance.json">Open complete provenance JSON</a></p></details></section></section>
</main></div><footer><strong>AntraDrishti interpretation notice:</strong> Pipeline completion does not establish biological or clinical significance. Review quality control, study metadata and assay controls before drawing conclusions.</footer>
<script>
(()=>{{const buttons=[...document.querySelectorAll('[data-view]')],panels=[...document.querySelectorAll('[data-panel]')];
const activate=id=>{{if(!panels.some(panel=>panel.dataset.panel===id))id='overview';panels.forEach(panel=>panel.classList.toggle('is-active',panel.dataset.panel===id));buttons.forEach(button=>{{const active=button.dataset.view===id;button.classList.toggle('is-active',active);button.setAttribute('aria-selected',String(active));}});}};
buttons.forEach(button=>button.addEventListener('click',()=>{{activate(button.dataset.view);history.replaceState(null,'','#'+button.dataset.view);document.getElementById('suite-main').scrollIntoView({{behavior:'smooth',block:'start'}});}}));window.addEventListener('hashchange',()=>activate(location.hash.slice(1)));activate(location.hash.slice(1)||'overview');}})();
document.querySelectorAll('iframe.group-view').forEach(frame=>frame.addEventListener('load',()=>{{try{{const height=frame.contentDocument.documentElement.scrollHeight;if(height>200)frame.style.height=(height+24)+'px';}}catch(error){{}}}}));
(()=>{{const sample=document.getElementById('target-context-sample'),query=document.getElementById('target-context-filter'),detected=document.getElementById('target-context-detected'),rows=[...document.querySelectorAll('#target-context-table tbody tr')];if(!sample||!query||!detected)return;const filter=()=>{{const term=query.value.trim().toLowerCase();rows.forEach(row=>{{const matchesText=!term||row.textContent.toLowerCase().includes(term),matchesDetection=!detected.checked||row.dataset.detected==='true';row.classList.toggle('context-hidden',!(matchesText&&matchesDetection));}});}};const abundanceLabel=value=>{{const pct=Number(value||0)*100;if(!pct)return'0%';if(pct<.01)return'<0.01%';return pct.toFixed(2)+'%';}};const updateSample=()=>{{const selected=sample.value;rows.forEach(row=>{{const badge=row.querySelector('.context-badge'),summary=row.querySelector('.context-evidence-summary');let supported=false;if(selected==='__all__'){{supported=row.dataset.cohortDetected==='true';summary.textContent=row.dataset.cohortSummary||'';}}else{{let reads={{}},abundance={{}};try{{reads=JSON.parse(row.dataset.sampleReads||'{{}}');abundance=JSON.parse(row.dataset.sampleAbundance||'{{}}');}}catch(error){{}}const count=Number(reads[selected]||0),relative=Number(abundance[selected]||0);supported=count>0;summary.textContent=count.toLocaleString()+' reads · '+abundanceLabel(relative)+' normalized';}}row.dataset.detected=String(supported);if(badge){{badge.classList.toggle('pass',supported);badge.classList.toggle('neutral',!supported);badge.textContent=supported?'READ SUPPORT':'NOT DETECTED';}}}});filter();}};sample.addEventListener('change',updateSample);query.addEventListener('input',filter);detected.addEventListener('change',filter);updateSample();}})();
</script></body></html>"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--html", help="optional standalone HTML report")
    parser.add_argument("--portable-html", help="optional single-file report with embedded dashboards and tables")
    args = parser.parse_args()
    report = _canonicalize_report_payload(collect(Path(args.results)))
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(report, indent=2), encoding="utf-8")
    document = render_html(report)
    if args.html:
        Path(args.html).write_text(document, encoding="utf-8")
    if args.portable_html:
        Path(args.portable_html).write_text(
            render_portable_html(document, Path(args.results)), encoding="utf-8"
        )
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
