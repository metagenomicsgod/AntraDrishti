#!/usr/bin/env python3
"""Create a self-contained publication-style functional-profile dashboard.

The same viewer serves two evidence types that must never be confused:
PICRUSt2 predictions from 16S marker genes, and detection-weighted reference
functional potential from Target Species read support. The wording is chosen
from ``--method`` so neither is presented as the other or as measured function.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import json
import math
from pathlib import Path

from gmp_export import EXPORT_CSS, EXPORT_SCRIPT
from gmp_group_bands import load_groups, runs, sample_grouping, svg_bands
from gmp_labels import label_note, short_sample_labels


COLORS = ["#2B6CB0", "#D97732", "#2F855A", "#B83280", "#6B46C1", "#B7791F", "#2C7A7B", "#9C4221", "#4A6FA5", "#7A9E3A"]
INTERACTIVE_FEATURES = 40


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


def read_nsti(path: Path) -> dict[str, float]:
    """Read PICRUSt2 weighted_nsti.tsv (sample, weighted_NSTI)."""
    values: dict[str, float] = {}
    if not path.is_file():
        return values
    with path.open(encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = row.get("sample") or row.get("sample_id") or ""
            raw = row.get("weighted_NSTI") or row.get("weighted_nsti") or ""
            try:
                values[sample] = float(raw)
            except ValueError:
                continue
    return values


def relative(data: dict[str, list[float]], sample_count: int) -> dict[str, list[float]]:
    totals = [sum(values[index] for values in data.values()) for index in range(sample_count)]
    return {key: [(values[index] / totals[index] * 100) if totals[index] else 0 for index in range(sample_count)] for key, values in data.items()}


def short_name(value: str, limit: int = 34) -> str:
    clean = value.replace("_", " ")
    return clean if len(clean) <= limit else clean[:limit - 1] + "…"


def mid_name(value: str, limit: int = 20) -> str:
    """Shorten a sample label in the middle so its distinguishing end survives."""
    if len(value) <= limit:
        return value
    head = max(4, int((limit - 1) * .3))
    return value[:head] + "…" + value[-(limit - 1 - head):]


def evidence_wording(method: str) -> dict[str, str]:
    """Scope-appropriate wording; target-panel output is never called a 16S prediction."""
    if "target" in method.lower():
        return {
            "subtitle": "Detection-weighted reference functional potential from Target Species read support",
            "unit": "detection-weighted reference potential",
            "scope_note": (
                "Scores combine Target Species read support with a versioned species-to-function reference table. "
                "They describe what the detected organisms' reference genomes can encode. They are not measured gene "
                "abundance, pathway activity, flux or metabolite concentration, and they are kept separate from 16S predictions."
            ),
            "footer": "Reference functional potential is organism-level context, not measured function. Interpret with Target Species detection thresholds and mapping QC.",
        }
    return {
        "subtitle": "Predicted functional potential from 16S marker-gene profiles",
        "unit": "predicted relative abundance",
        "scope_note": (
            "PICRUSt2 predicts gene-family and pathway potential from 16S marker genes using reference-genome copy-number "
            "models. It does not estimate metabolite concentrations or prove pathway activity; metabolite abundance requires "
            "measured metabolomics or a separately validated model."
        ),
        "footer": "Functional predictions describe potential, not measured expression or metabolite activity. Interpret with weighted NSTI, taxonomic composition and study design.",
    }


def nsti_section(samples: list[str], labels: dict[str, str], nsti: dict[str, float]) -> str:
    matched = [(sample, nsti[sample]) for sample in samples if sample in nsti]
    if not matched:
        return ""
    matched.sort(key=lambda item: item[1], reverse=True)
    row_h, left, right, top = 24, 190, 90, 26
    width = 960
    height = top + row_h * len(matched) + 40
    high = max(value for _, value in matched) * 1.1 or 1
    scale = (width - left - right) / high
    rows = []
    for index, (sample, value) in enumerate(matched):
        y = top + index * row_h
        bar = value * scale
        rows.append(
            f'<text x="{left-8}" y="{y+15}" text-anchor="end">{html.escape(mid_name(labels[sample], 28))}<title>{html.escape(sample)}</title></text>'
            f'<rect class="nsti" x="{left}" y="{y+2}" width="{bar:.1f}" height="16" rx="2"><title>{html.escape(sample)} · weighted NSTI {value:.4f}</title></rect>'
            f'<text class="value" x="{left+bar+6:.1f}" y="{y+15}">{value:.3f}</text>'
        )
    values = [value for _, value in matched]
    median = sorted(values)[len(values) // 2] if len(values) % 2 else sum(sorted(values)[len(values) // 2 - 1:len(values) // 2 + 1]) / 2
    mx = left + median * scale
    rows.append(f'<line x1="{mx:.1f}" x2="{mx:.1f}" y1="{top-6}" y2="{top+row_h*len(matched)}" stroke="#A94E34" stroke-dasharray="5 4"/><text class="median" x="{mx:.1f}" y="{top-10}" text-anchor="middle">median {median:.3f}</text>')
    return (
        '<section><h2>Prediction reliability by sample (weighted NSTI)</h2>'
        '<p class="caption">Weighted Nearest Sequenced Taxon Index: the read-weighted distance between each sample\'s ASVs and the '
        'closest reference genome. Lower values mean predictions rest on closely related sequenced genomes; samples with clearly '
        'higher values than the rest of the cohort deserve more caution.</p>'
        f'<div class="plot"><svg viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="Weighted NSTI per sample" data-export-name="weighted NSTI per sample">{"".join(rows)}</svg></div></section>'
    )


def render(method: str, evidence: str, tables: dict[str, Path], output: Path, groups=None) -> dict:
    loaded = {label: read_table(path) for label, path in tables.items()}
    pathway_key = next((key for key in loaded if "pathway_abundance" in key), None)
    if not pathway_key:
        pathway_key = next((key for key in loaded if "pathway" in key and "coverage" not in key), None)
    if not pathway_key:
        pathway_key = next(iter(loaded))
    all_samples, pathways = loaded[pathway_key]
    # A sample whose profile sums to zero received no prediction at all (for
    # example, none of its sequences placed into the reference tree). Showing it
    # as zero abundance, or as NSTI 0 ("perfect reliability"), would be wrong,
    # and including it would drag the pooled mean down, so it is listed apart.
    totals = [sum(values[index] for values in pathways.values()) for index in range(len(all_samples))]
    kept = [index for index, total in enumerate(totals) if total > 0] or list(range(len(all_samples)))
    unpredicted = [all_samples[index] for index in range(len(all_samples)) if index not in kept]
    samples = [all_samples[index] for index in kept]
    pathways = {key: [values[index] for index in kept] for key, values in pathways.items()}
    # With study groups, every per-sample chart lists samples group by group under one labelled band per group.
    grouping = sample_grouping(samples, groups)
    sample_groups: list[str] = []
    if grouping:
        order = grouping["order"]
        sample_groups = [grouping["groups"][index] for index in order]
        samples = [samples[index] for index in order]
        pathways = {key: [values[index] for index in order] for key, values in pathways.items()}
    group_runs = runs(sample_groups)
    group_counts = {group: sample_groups.count(group) for group in set(sample_groups)}
    label_map = short_sample_labels(samples)
    labels = [label_map[sample] for sample in samples]
    note = label_note(samples, label_map)
    wording = evidence_wording(method)
    nsti = {sample: value for sample, value in read_nsti(tables[pathway_key].parent / "weighted_nsti.tsv").items() if sample in label_map}

    rel = relative(pathways, len(samples))
    ranked = sorted(rel, key=lambda key: sum(rel[key]) / max(len(samples), 1), reverse=True)
    top = ranked[:18]

    # Interactive pooled / per-sample ranking (top features by cohort mean).
    interactive = ranked[:INTERACTIVE_FEATURES]
    payload = json.dumps({
        "samples": samples,
        "labels": labels,
        "features": interactive,
        "values": [[round(rel[key][index], 5) for key in interactive] for index in range(len(samples))],
        "means": [round(sum(rel[key]) / max(len(samples), 1), 5) for key in interactive],
    }, separators=(",", ":")).replace("</", "<\\/")
    options = '<option value="-1">Pooled cohort (mean of all samples)</option>' + "".join(
        f'<option value="{index}">{html.escape(label)}{" · " + html.escape(sample_groups[index]) if sample_groups else ""}</option>'
        for index, label in enumerate(labels)
    )

    # Row-standardized heatmap with short sample labels and an explicit legend.
    heat_cell_w = max(46, min(110, 640 // max(len(samples), 1))); heat_cell_h = 23
    label_room = 134 if grouping else 110
    label_y = label_room - (30 if grouping else 8)
    heat_w = 300 + heat_cell_w * len(samples) + 20; heat_h = label_room + heat_cell_h * len(top) + 50
    heat = []
    for row_index, key in enumerate(top):
        values = rel[key]; mean = sum(values) / max(len(values), 1)
        variance = sum((value - mean) ** 2 for value in values) / max(len(values), 1)
        sd = math.sqrt(variance)
        y = label_room + row_index * heat_cell_h
        heat.append(f'<text x="292" y="{y+16}" text-anchor="end">{html.escape(short_name(key, 31))}<title>{html.escape(key)}</title></text>')
        for column, value in enumerate(values):
            z = (value - mean) / sd if sd else 0
            opacity = min(.9, .18 + abs(z) * .25)
            color = "#B33A3A" if z >= 0 else "#2B6CB0"
            x = 300 + column * heat_cell_w
            heat.append(f'<rect x="{x}" y="{y}" width="{heat_cell_w-2}" height="{heat_cell_h-2}" fill="{color}" fill-opacity="{opacity:.2f}"><title>{html.escape(key)} · {html.escape(samples[column])}: {value:.3f}% · row z {z:.2f}</title></rect>')
    for column, label in enumerate(labels):
        x = 300 + column * heat_cell_w + heat_cell_w / 2
        heat.append(f'<text x="{x:.1f}" y="{label_y}" transform="rotate(-50 {x:.1f} {label_y})">{html.escape(mid_name(label, 22))}<title>{html.escape(samples[column])}</title></text>')
    if grouping:
        heat.append(svg_bands([(g, 300 + a * heat_cell_w, 300 + (b + 1) * heat_cell_w - 2) for g, a, b in group_runs],
                              grouping["colors"], label_room - 22, counts=group_counts))
    legend_y = label_room + heat_cell_h * len(top) + 14
    heat_w = max(heat_w, 640)
    heat.append(f'<text class="value" x="292" y="{legend_y+10}" text-anchor="end">Colour scale (row z-score) · Below pathway mean</text>')
    for step in range(9):
        z = (step - 4) / 2
        sx = 300 + step * 22
        heat.append(f'<rect x="{sx}" y="{legend_y}" width="21" height="12" fill="{"#B33A3A" if z >= 0 else "#2B6CB0"}" fill-opacity="{min(.9, .18 + abs(z) * .25):.2f}"/>')
        if step % 2 == 0:
            heat.append(f'<text class="value" x="{sx+10.5}" y="{legend_y+25}" text-anchor="middle">{z:+.0f}</text>' if z else f'<text class="value" x="{sx+10.5}" y="{legend_y+25}" text-anchor="middle">0</text>')
    heat.append(f'<text class="value" x="{300+9*22+8}" y="{legend_y+10}">Above pathway mean</text>')

    # Composition: pooled cohort bar first, then one bar per sample.
    composition_keys = ranked[:10]
    columns = [("Cohort mean", "Pooled cohort: mean of all samples", [sum(rel[key]) / max(len(samples), 1) for key in composition_keys])]
    columns += [(labels[i], samples[i], [rel[key][i] for key in composition_keys]) for i in range(len(samples))]
    comp = []
    bar_width = min(70, 760 / max(len(columns), 1) * .7); pitch = 760 / max(len(columns), 1)
    comp_w, comp_h = 960, 378 if grouping else 360
    label_top = 284 if grouping else 266
    for column_index, (label, full, values) in enumerate(columns):
        x = 120 + column_index * pitch + (pitch - bar_width) / 2; y_cursor = 250
        selected_total = sum(values)
        for color_index, (key, full_value) in enumerate(zip(composition_keys, values)):
            displayed_value = (full_value / selected_total * 100) if selected_total else 0
            height = 210 * displayed_value / 100
            y_cursor -= height
            color = COLORS[color_index % len(COLORS)]
            comp.append(f'<rect x="{x:.1f}" y="{y_cursor:.1f}" width="{bar_width:.1f}" height="{height:.1f}" fill="{color}"><title>{html.escape(full)} · {html.escape(key)}: {full_value:.2f}% of the full profile; {displayed_value:.2f}% of displayed pathways</title></rect>')
        if column_index == 0:
            comp.append(f'<rect x="{x:.1f}" y="40" width="{bar_width:.1f}" height="210" fill="none" stroke="#1D2A33" stroke-width="1.4"/>')
            divider = 120 + pitch
            comp.append(f'<line x1="{divider:.1f}" x2="{divider:.1f}" y1="34" y2="262" stroke="#62727D" stroke-dasharray="4 3"/>')
        cx = x + bar_width / 2
        weight = ' font-weight="700"' if column_index == 0 else ""
        comp.append(f'<text x="{cx:.1f}" y="{label_top}" text-anchor="end" transform="rotate(-40 {cx:.1f} {label_top})"{weight}>{html.escape(mid_name(label, 22))}<title>{html.escape(full)}</title></text>')
        comp.append(f'<text class="coverage" x="{cx:.1f}" y="32" text-anchor="middle">{selected_total:.0f}%</text>')
    if grouping:
        left_of = lambda k: 120 + (k + 1) * pitch + (pitch - bar_width) / 2  # noqa: E731 - sample k is column k + 1
        for run_index, (group, a, b) in enumerate(group_runs):
            if run_index:
                divider = 120 + (a + 1) * pitch
                comp.append(f'<line x1="{divider:.1f}" x2="{divider:.1f}" y1="34" y2="252" stroke="#1D2A33" stroke-dasharray="3 3"/>')
        comp.append(svg_bands([(g, left_of(a), left_of(b) + bar_width) for g, a, b in group_runs],
                              grouping["colors"], 254, counts=group_counts))
    legend = "".join(f'<span><i style="background:{COLORS[index % len(COLORS)]}"></i>{html.escape(short_name(key, 25))}</span>' for index, key in enumerate(composition_keys))

    table_counts = {label: len(data) for label, (_, data) in loaded.items()}
    metrics = "".join(f'<div><span>{html.escape(label.replace("_", " ").title())}</span><strong>{count:,}</strong></div>' for label, count in table_counts.items())
    if nsti:
        nsti_values = [nsti[sample] for sample in samples if sample in nsti]
        if nsti_values:
            metrics += f'<div><span>Weighted NSTI (median)</span><strong>{sorted(nsti_values)[len(nsti_values)//2]:.3f}</strong></div>'
    scope_panel = f'<section class="evidence-note"><h2>What these values mean</h2><p>{html.escape(wording["scope_note"])}</p></section>'
    if unpredicted:
        names = "".join(f"<li>{html.escape(sample)}</li>" for sample in unpredicted)
        scope_panel += (
            f'<section class="missing-note"><h2>{len(unpredicted)} of {len(all_samples)} samples have no functional prediction</h2>'
            '<p>Every value in these samples\' profiles is zero, so no sequence contributed a prediction (for example, none passed '
            'reference placement). They are left out of the pooled cohort mean and every chart below; this is missing data, '
            'not zero function. Check their 16S read depth and taxonomic identity before interpreting the cohort.</p>'
            f'<ul>{names}</ul></section>'
        )
    label_caption = f" {html.escape(note)}" if note else ""
    if grouping:
        label_caption += (f" Samples are ordered by study group ({html.escape(grouping['column'])} column); "
                          "the coloured bar under each group spans its samples.")

    document = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{html.escape(method)} functional profile</title><style>
:root{{--ink:#1D2A33;--muted:#62727D;--line:#D8E1E6;--wash:#F5F8FA;--blue:#2B6CB0}}*{{box-sizing:border-box}}body{{margin:0;color:var(--ink);background:white;font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}}header{{padding:1.2rem 1.3rem;border-bottom:1px solid var(--line)}}h1{{margin:0;font-size:1.2rem;font-weight:600}}header p{{margin:.35rem 0 0;color:var(--muted)}}.metrics{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));border-bottom:1px solid var(--line)}}.metrics div{{padding:1rem 1.25rem;border-right:1px solid var(--line)}}.metrics span{{display:block;color:var(--muted);font-size:.78rem;text-transform:uppercase;letter-spacing:.04em}}.metrics strong{{font-size:1.55rem;font-weight:600}}section{{padding:1.1rem 1.2rem;border-bottom:1px solid var(--line)}}h2{{font-size:1rem;font-weight:600;margin:0 0 .25rem}}.caption{{color:var(--muted);font-size:.82rem;margin:0 0 .7rem;max-width:960px}}.evidence-note{{background:#FFF8E8;border-left:5px solid #C27B19}}.evidence-note p{{margin:.45rem 0 0;max-width:900px}}.missing-note{{background:#FDF1EE;border-left:5px solid #B33A3A}}.missing-note p{{margin:.45rem 0 .3rem;max-width:900px}}.missing-note ul{{margin:0;padding-left:1.2rem;columns:2;font-size:.82rem;color:var(--muted)}}.plot{{overflow:auto}}svg{{display:block;max-width:none;margin:auto}}svg text{{font-size:10.5px;fill:var(--ink)}}svg text.coverage,svg text.value{{fill:var(--muted);font-size:10px}}svg text.median{{fill:#A94E34;font-size:10px}}svg rect.nsti{{fill:#6B46C1}}.picker{{display:flex;gap:.6rem;align-items:center;flex-wrap:wrap;margin:.2rem 0 .7rem}}.picker label{{font-size:.8rem;color:var(--muted);text-transform:uppercase;letter-spacing:.04em;font-weight:600}}select{{font:inherit;padding:.35rem .5rem;border:1px solid var(--line);border-radius:6px;background:white;min-width:260px}}.key{{display:flex;gap:1rem;color:var(--muted);font-size:.78rem;margin:.4rem 0 0}}.key i{{display:inline-block;width:12px;height:10px;margin-right:.3rem;vertical-align:-1px;border-radius:2px}}.legend{{display:flex;gap:.65rem 1rem;flex-wrap:wrap;max-width:900px;margin:.6rem auto;color:var(--muted);font-size:.75rem}}.legend span{{display:flex;gap:.3rem;align-items:center}}.legend i{{display:inline-block;width:9px;height:9px;border-radius:2px}}footer{{padding:1rem 1.3rem;color:var(--muted);font-size:.8rem}}@media(max-width:600px){{header,section{{padding:.9rem}}select{{min-width:0;width:100%}}}}
</style></head><body><header><h1>{html.escape(method)} functional profile</h1><p>{html.escape(wording["subtitle"])} &middot; {len(samples)} samples{f" with a prediction ({len(unpredicted)} without)" if unpredicted else ""}</p></header><div class="metrics">{metrics}</div>{scope_panel}
<section><h2 id="rank-title">Leading pathways — pooled cohort</h2><p class="caption">Choose the pooled cohort or one sample. For a sample, bars show its own values and the dark tick marks the pooled cohort mean for comparison. Values are {html.escape(wording["unit"])} (% of the profile).{label_caption}</p>
<div class="picker"><label for="sample-pick">Show</label><select id="sample-pick">{options}</select></div>
<div class="plot"><svg id="rank" viewBox="0 0 960 420" width="960" height="420" role="img" aria-labelledby="rank-title" data-export-name="{html.escape(method)} leading functions"></svg></div>
<div class="key"><span><i style="background:#2B6CB0"></i>Selected values</span><span id="mean-key"><i style="background:#1D2A33;width:3px"></i>Pooled cohort mean</span></div></section>
{nsti_section(samples, label_map, nsti)}
<section><h2>Pathway pattern by sample</h2><p class="caption">Each row is compared with its own mean across samples (row-standardized): red is above that pathway's mean, blue below; stronger colour is further away. Hover for exact values.</p><div class="plot"><svg viewBox="0 0 {heat_w} {heat_h}" width="{heat_w}" height="{heat_h}" role="img" aria-label="Pathway abundance heatmap" data-export-name="{html.escape(method)} pathway heatmap">{''.join(heat)}</svg></div></section>
<section><h2>Functional composition — pooled and per sample</h2><p class="caption">The outlined first bar is the pooled cohort mean; each following bar is one sample. The top 10 pathways are renormalized within the displayed set; the percentage above each bar is their combined share of the complete profile, so omitted pathways are neither hidden nor visually inflated.</p><div class="plot"><svg viewBox="0 0 {comp_w} {comp_h}" width="{comp_w}" height="{comp_h}" role="img" aria-label="Top pathway composition, pooled cohort and per sample" data-export-name="{html.escape(method)} functional composition">{''.join(comp)}</svg></div><div class="legend">{legend}</div></section>
<footer>{html.escape(wording["footer"])}</footer>
<script>
const F={payload},NS='http://www.w3.org/2000/svg';
function el(n,a={{}},t=''){{const x=document.createElementNS(NS,n);Object.entries(a).forEach(([k,v])=>x.setAttribute(k,v));if(t)x.textContent=t;return x}}
function cut(s,n){{s=s.replace(/_/g,' ');return s.length>n?s.slice(0,n-1)+'…':s}}
function draw(index){{const svg=document.getElementById('rank');while(svg.firstChild)svg.removeChild(svg.firstChild);const pooled=index<0,vals=pooled?F.means:F.values[index],order=vals.map((v,i)=>i).sort((a,b)=>vals[b]-vals[a]).slice(0,15),L=330,R=80,T=14,rowH=26,W=960-L-R,hi=Math.max(...order.map(i=>Math.max(vals[i],F.means[i])),1e-9)*1.08;svg.setAttribute('viewBox','0 0 960 '+(T+rowH*order.length+16));svg.setAttribute('height',T+rowH*order.length+16);order.forEach((fi,ri)=>{{const y=T+ri*rowH,w=W*vals[fi]/hi,name=F.features[fi];const t=el('text',{{x:L-8,y:y+15,'text-anchor':'end'}},cut(name,52));t.append(el('title',{{}},name));svg.append(t);const r=el('rect',{{x:L,y:y+2,width:Math.max(w,.5),height:17,rx:2,fill:'#2B6CB0'}});r.append(el('title',{{}},name+' · '+(pooled?'pooled mean ':F.samples[index]+' ')+vals[fi].toFixed(3)+'% · cohort mean '+F.means[fi].toFixed(3)+'%'));svg.append(r);svg.append(el('text',{{x:L+w+6,y:y+15,class:'value'}},vals[fi].toFixed(2)+'%'));if(!pooled){{const mx=L+W*F.means[fi]/hi;svg.append(el('line',{{x1:mx,x2:mx,y1:y,y2:y+21,stroke:'#1D2A33','stroke-width':2.5}}))}}}});document.getElementById('rank-title').textContent='Leading pathways — '+(pooled?'pooled cohort':F.labels[index]);document.getElementById('mean-key').style.visibility=pooled?'hidden':'visible'}}
document.getElementById('sample-pick').addEventListener('change',e=>draw(Number(e.target.value)));draw(-1);
</script><style>{EXPORT_CSS}</style><script>{EXPORT_SCRIPT}</script></body></html>"""
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(document, encoding="utf-8")
    return {"method": method, "evidence": evidence, "samples": len(all_samples), "samples_with_prediction": len(samples), "samples_without_prediction": unpredicted, "tables": table_counts, "weighted_nsti_samples": len(nsti), "viewer": output.name}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", required=True)
    parser.add_argument("--evidence", choices=("predicted", "direct"), required=True)
    parser.add_argument("--table", action="append", required=True, help="LABEL=PATH")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, help="metadata sheet; samples are then ordered and banded by group")
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--group-order", default="", help="comma-separated group order")
    args = parser.parse_args()
    tables = {label: Path(path) for label, path in (item.split("=", 1) for item in args.table)}
    groups = load_groups(args.metadata, args.group_column, args.group_order)
    print(json.dumps(render(args.method, args.evidence, tables, args.output, groups), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
