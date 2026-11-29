#!/usr/bin/env python3
"""Create a self-contained publication-style functional-profile dashboard."""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import json
import math
from pathlib import Path


COLORS = ["#2B6CB0", "#D97732", "#2F855A", "#B83280", "#6B46C1", "#B7791F", "#2C7A7B", "#9C4221", "#4A6FA5", "#7A9E3A"]


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8-sig") if path.suffix == ".gz" else path.open(encoding="utf-8-sig")


def read_table(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with open_text(path) as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        reader = csv.reader(handle, delimiter="\t")
        header = next(csv.reader([first], delimiter="\t"))
        description_index = next(
            (index for index, name in enumerate(header) if name.strip().lower() in {"description", "name"}),
            None,
        )
        value_indexes = [index for index in range(1, len(header)) if index != description_index]
        samples = [header[index] for index in value_indexes]
        data = {}
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            try:
                feature_id = row[0]
                description = row[description_index].strip() if description_index is not None and description_index < len(row) else ""
                label = feature_id
                if description and description.lower() not in {"not_found", "none", "nan"}:
                    label = f"{description} [{feature_id}]"
                data[label] = [float(row[index] or 0) for index in value_indexes]
            except ValueError:
                continue
    return samples, data


def relative(data: dict[str, list[float]], sample_count: int) -> dict[str, list[float]]:
    totals = [sum(values[index] for values in data.values()) for index in range(sample_count)]
    return {key: [(values[index] / totals[index] * 100) if totals[index] else 0 for index in range(sample_count)] for key, values in data.items()}


def short_name(value: str, limit: int = 34) -> str:
    clean = value.replace("_", " ")
    return clean if len(clean) <= limit else clean[:limit - 1] + "…"


def render(method: str, evidence: str, tables: dict[str, Path], output: Path) -> dict:
    loaded = {label: read_table(path) for label, path in tables.items()}
    pathway_key = next((key for key in loaded if "pathway_abundance" in key), None)
    if not pathway_key:
        pathway_key = next((key for key in loaded if "pathway" in key and "coverage" not in key), None)
    if not pathway_key:
        pathway_key = next(iter(loaded))
    samples, pathways = loaded[pathway_key]
    rel = relative(pathways, len(samples))
    ranked = sorted(rel, key=lambda key: sum(rel[key]) / max(len(samples), 1), reverse=True)
    top = ranked[:18]

    chart_w, chart_h = 960, 510
    margin_left, margin_right, margin_top, row_h = 270, 70, 30, 24
    means = {key: sum(rel[key]) / max(len(samples), 1) for key in top}
    max_mean = max(means.values(), default=1) or 1
    bars = []
    for index, key in enumerate(top):
        y = margin_top + index * row_h
        width = (chart_w - margin_left - margin_right) * means[key] / max_mean
        bars.append(f'<text x="{margin_left-8}" y="{y+15}" text-anchor="end">{html.escape(short_name(key))}</text><rect x="{margin_left}" y="{y}" width="{width:.1f}" height="17" rx="2"><title>{html.escape(key)} · mean {means[key]:.3f}%</title></rect><text class="value" x="{margin_left+width+6:.1f}" y="{y+14}">{means[key]:.2f}%</text>')

    heat_cell_w = max(90, min(150, 600 // max(len(samples), 1))); heat_cell_h = 23
    heat_w = 300 + heat_cell_w * len(samples); heat_h = 55 + heat_cell_h * len(top)
    heat = []
    for row_index, key in enumerate(top):
        values = rel[key]; mean = sum(values) / max(len(values), 1)
        variance = sum((value - mean) ** 2 for value in values) / max(len(values), 1)
        sd = math.sqrt(variance)
        heat.append(f'<text x="292" y="{50+row_index*heat_cell_h+16}" text-anchor="end">{html.escape(short_name(key, 31))}</text>')
        for column, value in enumerate(values):
            z = (value - mean) / sd if sd else 0
            opacity = min(.9, .18 + abs(z) * .25)
            color = "#B33A3A" if z >= 0 else "#2B6CB0"
            x = 300 + column * heat_cell_w; y = 50 + row_index * heat_cell_h
            heat.append(f'<rect x="{x}" y="{y}" width="{heat_cell_w-2}" height="{heat_cell_h-2}" fill="{color}" fill-opacity="{opacity:.2f}"><title>{html.escape(key)} · {html.escape(samples[column])}: {value:.3f}% · row z {z:.2f}</title></rect>')
    for column, sample in enumerate(samples):
        heat.append(f'<text x="{300+column*heat_cell_w+heat_cell_w/2:.1f}" y="42" text-anchor="middle">{html.escape(sample)}</text>')

    composition_keys = ranked[:10]
    comp = []
    comp_w, comp_h = 960, 330; bar_width = min(150, 680 / max(len(samples), 1)); gap = 35
    for sample_index, sample in enumerate(samples):
        x = 120 + sample_index * (bar_width + gap); y_cursor = 250
        selected_total = sum(rel[key][sample_index] for key in composition_keys)
        segments = [
            (key, rel[key][sample_index], (rel[key][sample_index] / selected_total * 100) if selected_total else 0)
            for key in composition_keys
        ]
        for color_index, (key, full_value, displayed_value) in enumerate(segments):
            height = 210 * displayed_value / 100
            y_cursor -= height
            color = COLORS[color_index % len(COLORS)]
            comp.append(f'<rect x="{x:.1f}" y="{y_cursor:.1f}" width="{bar_width:.1f}" height="{height:.1f}" fill="{color}"><title>{html.escape(sample)} · {html.escape(key)}: {full_value:.2f}% of the full profile; {displayed_value:.2f}% of displayed pathways</title></rect>')
        comp.append(f'<text x="{x+bar_width/2:.1f}" y="274" text-anchor="middle">{html.escape(sample)}</text>')
        comp.append(f'<text class="coverage" x="{x+bar_width/2:.1f}" y="294" text-anchor="middle">Top 10 cover {selected_total:.1f}%</text>')
    legend = "".join(f'<span><i style="background:{COLORS[index % len(COLORS)]}"></i>{html.escape(short_name(key, 25))}</span>' for index, key in enumerate(composition_keys))

    table_counts = {label: len(data) for label, (_, data) in loaded.items()}
    metrics = "".join(f'<div><span>{html.escape(label.replace("_", " ").title())}</span><strong>{count:,}</strong></div>' for label, count in table_counts.items())
    evidence_text = "Predicted functional potential from 16S marker-gene profiles"
    metabolite_panel = ""
    if evidence == "predicted":
        metabolite_panel = """<section class="evidence-note"><h2>Predicted metabolites</h2><p><strong>Not generated from this 16S dataset.</strong> PICRUSt2 predicts gene-family and pathway potential; it does not estimate metabolite concentrations or prove pathway activity. Metabolite abundance requires measured metabolomics or a separately validated metabolite-prediction model.</p></section>"""
    document = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{html.escape(method)} functional profile</title><style>
:root{{--ink:#1D2A33;--muted:#62727D;--line:#D8E1E6;--wash:#F5F8FA;--blue:#2B6CB0}}*{{box-sizing:border-box}}body{{margin:0;color:var(--ink);background:white;font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}}header{{padding:1.2rem 1.3rem;border-bottom:1px solid var(--line)}}h1{{margin:0;font-size:1.2rem;font-weight:600}}header p{{margin:.35rem 0 0;color:var(--muted)}}.metrics{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));border-bottom:1px solid var(--line)}}.metrics div{{padding:1rem 1.25rem;border-right:1px solid var(--line)}}.metrics span{{display:block;color:var(--muted);font-size:.78rem;text-transform:uppercase;letter-spacing:.04em}}.metrics strong{{font-size:1.55rem;font-weight:600}}section{{padding:1.1rem 1.2rem;border-bottom:1px solid var(--line)}}h2{{font-size:1rem;font-weight:600;margin:0 0 .25rem}}.caption{{color:var(--muted);font-size:.82rem;margin:0 0 .7rem}}.evidence-note{{background:#FFF8E8;border-left:5px solid #C27B19}}.evidence-note p{{margin:.45rem 0 0;max-width:900px}}.plot{{overflow:auto}}svg{{display:block;max-width:none;margin:auto}}svg text{{font-size:10.5px;fill:var(--ink)}}svg text.coverage{{fill:var(--muted);font-size:10px}}.bars rect{{fill:var(--blue)}}.bars .value{{fill:var(--muted)}}.legend{{display:flex;gap:.65rem 1rem;flex-wrap:wrap;max-width:900px;margin:.6rem auto;color:var(--muted);font-size:.75rem}}.legend span{{display:flex;gap:.3rem;align-items:center}}.legend i{{display:inline-block;width:9px;height:9px;border-radius:2px}}footer{{padding:1rem 1.3rem;color:var(--muted);font-size:.8rem}}@media(max-width:600px){{header,section{{padding:.9rem}}}}
</style></head><body><header><h1>{html.escape(method)} functional profile</h1><p>{html.escape(evidence_text)} &middot; {len(samples)} samples</p></header><div class="metrics">{metrics}</div>{metabolite_panel}
<section><h2>Dominant predicted pathways</h2><p class="caption">Mean relative abundance across samples; hover for the full MetaCyc identifier and value.</p><div class="plot"><svg class="bars" viewBox="0 0 {chart_w} {chart_h}" width="{chart_w}" height="{chart_h}" role="img" aria-label="Top pathway mean abundance bar chart">{''.join(bars)}</svg></div></section>
<section><h2>Pathway pattern by sample</h2><p class="caption">Row-standardized relative abundance. Red indicates above the pathway mean; blue indicates below.</p><div class="plot"><svg viewBox="0 0 {heat_w} {heat_h}" width="{heat_w}" height="{heat_h}" role="img" aria-label="Pathway abundance heatmap">{''.join(heat)}</svg></div></section>
<section><h2>Functional composition</h2><p class="caption">Top 10 pathways renormalized within the displayed set. Coverage beneath each bar reports their combined share of the complete predicted profile; omitted pathways are not visually inflated or hidden inside a dominant “Other” segment.</p><div class="plot"><svg viewBox="0 0 {comp_w} {comp_h}" width="{comp_w}" height="{comp_h}" role="img" aria-label="Top pathway composition normalized within displayed pathways">{''.join(comp)}</svg></div><div class="legend">{legend}</div></section>
<footer>Functional predictions describe potential, not measured expression or metabolite activity. Interpret with NSTI, taxonomic composition, and study design.</footer></body></html>"""
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(document, encoding="utf-8")
    return {"method": method, "evidence": evidence, "samples": len(samples), "tables": table_counts, "viewer": output.name}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", required=True)
    parser.add_argument("--evidence", choices=("predicted", "direct"), required=True)
    parser.add_argument("--table", action="append", required=True, help="LABEL=PATH")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    tables = {label: Path(path) for label, path in (item.split("=", 1) for item in args.table)}
    print(json.dumps(render(args.method, args.evidence, tables, args.output), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
