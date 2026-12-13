#!/usr/bin/env python3
"""Build a dependency-light, self-contained alpha/beta diversity dashboard."""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
from collections import Counter
from pathlib import Path

from gmp_diversity_metrics import (ALPHA_DEFINITIONS, aitchison_matrix, alpha_metrics, is_counts,
                                   jensen_shannon, nmds)
from gmp_labels import label_note, short_sample_labels


COLORS =["#176B87", "#C95D3A", "#578A55", "#7C5AA6", "#C89223", "#3F8F88"]
# [key in each alpha row, button label, axis/title name, decimals in the table]
ALPHA_METRICS = [definition[:4] for definition in ALPHA_DEFINITIONS]
CLR_PSEUDOCOUNT = 1.0  # added to every count before the centred log-ratio (Aitchison distance)
NMDS_MAX_SAMPLES = 150  # NMDS is iterative and pure Python; larger cohorts keep PCoA only


def read_table(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        header = next(csv.reader([first], delimiter=delimiter))
        samples = [value.strip() for value in header[1:]]
        features: dict[str, list[float]] = {}
        for row in csv.reader(handle, delimiter=delimiter):
            if not row or not row[0].strip() or row[0].startswith("#"):
                continue
            try:
                features[row[0].strip()] = [float(value or 0) for value in row[1:1 + len(samples)]]
            except ValueError:
                continue
    if not samples or not features:
        raise ValueError(f"{path}: no numeric feature table found")
    return samples, features


def read_groups(path: Path | None, samples: list[str], group_column: str) -> tuple[dict[str, str], bool]:
    if not path or not path.exists():
        return {sample: "" for sample in samples}, False
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    sample_key = "sample_id" if rows and "sample_id" in rows[0] else "sample-id"
    mapping = {
        row.get(sample_key, "").strip(): row.get(group_column, "").strip()
        for row in rows if row.get(sample_key) and row.get(group_column)
    }
    complete = bool(mapping) and all(sample in mapping for sample in samples)
    return ({sample: mapping.get(sample, "") for sample in samples}, complete)


def relative(values: list[float]) -> list[float]:
    total = sum(values)
    return [value / total for value in values] if total else [0.0 for value in values]


def bray(a: list[float], b: list[float]) -> float:
    denominator = sum(a) + sum(b)
    return sum(abs(x - y) for x, y in zip(a, b)) / denominator if denominator else 0.0


def jaccard(a: list[float], b: list[float]) -> float:
    union = sum(bool(x) or bool(y) for x, y in zip(a, b))
    shared = sum(bool(x) and bool(y) for x, y in zip(a, b))
    return 1.0 - shared / union if union else 0.0


def distance_matrix(matrix: list[list[float]], metric) -> list[list[float]]:
    result = [[0.0] * len(matrix) for _ in matrix]
    for i in range(len(matrix)):
        for j in range(i):
            result[i][j] = result[j][i] = metric(matrix[i], matrix[j])
    return result


def cluster_order(distances: list[list[float]]) -> list[int]:
    """Return a deterministic average-linkage leaf order for the distance heatmap."""
    if len(distances) < 2:
        return list(range(len(distances)))
    clusters = [[index] for index in range(len(distances))]
    while len(clusters) > 1:
        best: tuple[float, int, int] | None = None
        for left in range(len(clusters)):
            for right in range(left + 1, len(clusters)):
                values = [distances[a][b] for a in clusters[left] for b in clusters[right]]
                candidate = (sum(values) / len(values), left, right)
                if best is None or candidate < best:
                    best = candidate
        assert best is not None
        _, left, right = best
        first, second = clusters[left], clusters[right]
        forward = distances[first[-1]][second[0]]
        reverse = distances[first[-1]][second[-1]]
        merged = first + (second if forward <= reverse else list(reversed(second)))
        clusters = [cluster for index, cluster in enumerate(clusters) if index not in (left, right)] + [merged]
    return clusters[0]


def jacobi(matrix: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    n = len(matrix)
    a = [row[:] for row in matrix]
    vectors = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max(12, 80 * n * n)):
        p, q, largest = 0, 0, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(a[i][j]) > largest:
                    p, q, largest = i, j, abs(a[i][j])
        if largest < 1e-12:
            break
        angle = 0.5 * math.atan2(2 * a[p][q], a[q][q] - a[p][p])
        c, s = math.cos(angle), math.sin(angle)
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        for k in range(n):
            if k in (p, q):
                continue
            akp, akq = a[k][p], a[k][q]
            a[k][p] = a[p][k] = c * akp - s * akq
            a[k][q] = a[q][k] = s * akp + c * akq
        for k in range(n):
            vkp, vkq = vectors[k][p], vectors[k][q]
            vectors[k][p] = c * vkp - s * vkq
            vectors[k][q] = s * vkp + c * vkq
    return [a[i][i] for i in range(n)], vectors


def pcoa(distances: list[list[float]]) -> tuple[list[list[float]], list[float]]:
    n = len(distances)
    if n < 2:
        return [[0.0, 0.0] for _ in range(n)], [0.0, 0.0]
    squared = [[value * value for value in row] for row in distances]
    row_means = [sum(row) / n for row in squared]
    grand = sum(row_means) / n
    centered = [[-0.5 * (squared[i][j] - row_means[i] - row_means[j] + grand) for j in range(n)] for i in range(n)]
    values, vectors = jacobi(centered)
    order = sorted(range(n), key=lambda index: values[index], reverse=True)
    positive_total = sum(value for value in values if value > 0) or 1.0
    axes = order[:2]
    coordinates = []
    for sample_index in range(n):
        point = [vectors[sample_index][axis] * math.sqrt(max(values[axis], 0.0)) for axis in axes]
        coordinates.append((point + [0.0, 0.0])[:2])
    explained = [max(values[axis], 0.0) / positive_total * 100 for axis in axes]
    return coordinates, (explained + [0.0, 0.0])[:2]


def beta_entry(distances: list[list[float]], samples: list[str], labels: dict[str, str],
               display_groups: dict[str, str], original_groups: dict[str, str], seed: int = 17) -> dict:
    coordinates, explained = pcoa(distances)
    entry = {
        "explained": explained,
        "samples": samples,
        "labels": [labels[sample] for sample in samples],
        "distances": distances,
        "cluster_order": cluster_order(distances),
        "points": [
            {"sample_id": sample, "label": labels[sample], "group": display_groups[sample],
             "metadata_group": original_groups[sample], "x": point[0], "y": point[1]}
            for sample, point in zip(samples, coordinates)
        ],
    }
    if 3 <= len(samples) <= NMDS_MAX_SAMPLES:
        points, stress = nmds(distances, start=coordinates, seed=seed)
        entry["nmds"] = {"points": points, "stress": stress}
    return entry


def calculate(table: Path, metadata: Path | None, group_column: str) -> dict:
    samples, features = read_table(table)
    original_groups, metadata_complete = read_groups(metadata, samples, group_column)
    original_sizes = Counter(group for group in original_groups.values() if group)
    has_replicated_group = any(size >= 2 for size in original_sizes.values())
    if metadata_complete and has_replicated_group:
        display_groups = original_groups
        group_display_mode = "metadata"
        group_warning = ""
    else:
        display_groups = {sample: "All samples" for sample in samples}
        group_display_mode = "cohort"
        if metadata_complete and original_sizes:
            group_warning = (
                "Every metadata group contains one sample. Group boxplots cannot estimate a distribution, "
                "so AntraDrishti shows one descriptive cohort distribution. Correct the group column for comparisons."
            )
        else:
            group_warning = (
                "No complete comparison-group metadata was supplied. AntraDrishti shows one descriptive cohort "
                "distribution; add replicated groups to compare cohorts."
            )
    matrix = [[features[feature][index] for feature in features] for index in range(len(samples))]
    labels = short_sample_labels(samples)
    counts = all(is_counts(values) for values in matrix if sum(values) > 0)
    metrics = [definition[:4] for definition in ALPHA_DEFINITIONS if counts or not definition[4]]
    alpha = []
    for sample, values in zip(samples, matrix):
        alpha.append({
            "sample_id": sample,
            "label": labels[sample],
            "group": display_groups[sample],
            "metadata_group": original_groups[sample],
            "depth": sum(values),
            **{key: value for key, value in alpha_metrics(values).items() if key in {m[0] for m in metrics}},
        })
    beta = {}
    distance_sets = [("Bray-Curtis", distance_matrix(matrix, bray)),
                     ("Jaccard", distance_matrix(matrix, jaccard)),
                     ("Jensen-Shannon", distance_matrix(matrix, jensen_shannon)),
                     ("Aitchison", aitchison_matrix(matrix, CLR_PSEUDOCOUNT))]
    for name, distances in distance_sets:
        beta[name] = beta_entry(distances, samples, labels, display_groups, original_groups)
    display_sizes = Counter(display_groups.values())
    return {
        "samples": len(samples),
        "features": len(features),
        "metadata_complete": metadata_complete,
        "group_column": group_column if metadata_complete else None,
        "group_sizes": dict(original_sizes),
        "display_group_sizes": dict(display_sizes),
        "group_display_mode": group_display_mode,
        "group_warning": group_warning,
        "inferential_allowed": (
            metadata_complete and len(original_sizes) >= 2 and min(original_sizes.values()) >= 3
        ),
        "label_note": label_note(samples, labels),
        "alpha_metrics": metrics,
        "count_based_metrics": counts,
        "clr_pseudocount": CLR_PSEUDOCOUNT,
        "nmds_stress": {name: entry["nmds"]["stress"] for name, entry in beta.items() if entry.get("nmds")},
        "alpha": alpha,
        "beta": beta,
    }


DASHBOARD_TEMPLATE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AntraDrishti diversity profile</title><style>
:root{--ink:#21312d;--muted:#64736e;--line:#d8e1dd;--wash:#f5f8f6;--brand:#0d5b48;--rust:#a94e34;--amber:#a76d00}
*{box-sizing:border-box}body{margin:0;color:var(--ink);background:white;font:14px/1.45 Arial,Helvetica,sans-serif}
header{padding:1.1rem 1.25rem;border-bottom:1px solid var(--line)}h1{margin:0;font:600 1.35rem/1.2 Georgia,"Times New Roman",serif}
header p{margin:.35rem 0 0;color:var(--muted)}.toolbar{display:flex;align-items:center;gap:.45rem;flex-wrap:wrap;padding:.75rem 1.2rem;border-bottom:1px solid var(--line)}
.toolbar strong{font-size:.75rem;text-transform:uppercase;letter-spacing:.06em;color:var(--muted);margin-left:.25rem}
button{border:1px solid var(--line);border-radius:6px;background:white;padding:.42rem .68rem;color:var(--ink);cursor:pointer}
button.active{background:var(--brand);border-color:var(--brand);color:white}button:disabled{opacity:.55;cursor:wait}
main{display:grid;grid-template-columns:1fr 1fr;gap:1.1rem;padding:1rem 1.2rem}section{min-width:0}
h2{font-size:1.05rem;margin:0 0 .25rem}.caption{color:var(--muted);font-size:.82rem;margin:0 0 .55rem;min-height:2.4em}
.exportbar{display:flex;align-items:center;gap:.3rem;flex-wrap:wrap;margin:0 0 .55rem}.exportbar span{color:var(--muted);font-size:.72rem;font-weight:700;text-transform:uppercase;letter-spacing:.05em}
.exportbar button{padding:.28rem .48rem;font-size:.7rem}svg{display:block;width:100%;height:auto;border:1px solid var(--line);background:var(--wash)}
.axis{stroke:#7e8a86;stroke-width:1}.grid{stroke:#dfe6e3;stroke-width:1}text{fill:var(--ink);font-size:11px}.muted{fill:var(--muted)}.point{stroke:white;stroke-width:1.3}.pt-label{font-size:10.5px}.median{fill:#a94e34}.point:hover{stroke:var(--ink);stroke-width:2}
.sample-table{grid-column:1/-1;border-collapse:collapse;width:100%}.sample-table td{overflow-wrap:anywhere}th,td{padding:.48rem .6rem;border-bottom:1px solid var(--line);text-align:left}th{color:var(--muted)}
.notice{grid-column:1/-1;padding:.75rem .9rem;border-left:4px solid var(--amber);background:#fff9ed}.notice strong{display:block;margin-bottom:.15rem}.method{grid-column:1/-1;color:var(--muted);font-size:.8rem}
@media(max-width:820px){main{grid-template-columns:1fr}.sample-table,.notice,.method{grid-column:1}}
</style></head><body>
<header><h1>__TITLE__</h1><p>__EVIDENCE__ &middot; __SAMPLES__ samples &middot; __FEATURES__</p></header>__STATS__
<div class="toolbar"><strong>Alpha metric</strong>__ALPHA_BUTTONS__<strong>Alpha graph</strong><button data-alpha-view="sample">Per sample</button><button data-alpha-view="box">Box + points</button><button data-alpha-view="raincloud">Raincloud</button><button data-alpha-view="points">Points</button></div>
<div class="toolbar"><strong>Beta metric</strong>__BETA_BUTTONS__<strong>Beta graph</strong><button data-beta-view="pcoa">PCoA</button><button data-beta-view="nmds">NMDS</button><button data-beta-view="distance">Distance boxes</button><button data-beta-view="heatmap">Clustered heatmap</button></div>
<main>
<section><h2 id="alpha-title">Observed features</h2><p id="alpha-caption" class="caption"></p><div class="exportbar"><span>Download</span><button data-export="alpha" data-format="svg">SVG</button><button data-export="alpha" data-format="png">PNG</button><button data-export="alpha" data-format="jpeg">JPEG</button><button data-export="alpha" data-format="tiff">TIFF</button><button data-export="alpha" data-format="pdf">PDF</button></div><svg id="alpha" viewBox="0 0 660 430" role="img" aria-labelledby="alpha-title"></svg></section>
<section><h2 id="beta-title">Bray-Curtis PCoA</h2><p id="beta-caption" class="caption"></p><div class="exportbar"><span>Download</span><button data-export="beta" data-format="svg">SVG</button><button data-export="beta" data-format="png">PNG</button><button data-export="beta" data-format="jpeg">JPEG</button><button data-export="beta" data-format="tiff">TIFF</button><button data-export="beta" data-format="pdf">PDF</button></div><svg id="beta" viewBox="0 0 660 430" role="img" aria-labelledby="beta-title"></svg></section>
<div class="notice"><strong>Design-aware display</strong>__GROUP_WARNING__</div>
<p class="method">__METHOD__Alpha: boxes show Q1, median, Q3 and 1.5&times;IQR whiskers; points are individual libraries; rainclouds add a kernel-density shape when n&ge;3. Beta: PCoA displays ordination; distance boxes summarize within-group pairwise dissimilarity; the heatmap shows the complete sample distance matrix ordered by average-linkage clustering. These plots are descriptive unless the separate statistical eligibility checks pass.</p>
<table class="sample-table"><thead><tr><th>Label</th><th>Sample</th><th>Displayed group</th><th>Metadata group</th><th>__DEPTH_HEAD__</th>__ALPHA_HEADS__</tr></thead><tbody>__TABLE_ROWS__</tbody></table>
</main><script>
const D=__PAYLOAD__, C=__COLORS__, NS='http://www.w3.org/2000/svg';
let alphaMetric=D.alpha_metrics[0][0],alphaView='__ALPHA_VIEW__',betaMetric=Object.keys(D.beta)[0],betaView='__BETA_VIEW__';
function el(n,a={},t=''){const x=document.createElementNS(NS,n);Object.entries(a).forEach(([k,v])=>x.setAttribute(k,v));if(t)x.textContent=t;return x}
function clear(x){while(x.firstChild)x.removeChild(x.firstChild)}
function mid(s,n){if(s.length<=n)return s;const head=Math.max(4,Math.floor((n-1)*.3)),tail=n-1-head;return s.slice(0,head)+'…'+s.slice(-tail)}
function extent(v){let a=Math.min(...v),b=Math.max(...v);if(a===b){a-=.5;b+=.5}const p=(b-a)*.12;return[a-p,b+p]}
function groups(rows){return [...new Set(rows.map(r=>r.group))]}
function quantile(values,p){const v=[...values].sort((a,b)=>a-b),h=(v.length-1)*p,i=Math.floor(h),f=h-i;return v[i]+(v[Math.min(i+1,v.length-1)]-v[i])*f}
function boxStats(values){const sorted=[...values].sort((a,b)=>a-b),q1=quantile(sorted,.25),median=quantile(sorted,.5),q3=quantile(sorted,.75),iqr=q3-q1,lowerFence=q1-1.5*iqr,upperFence=q3+1.5*iqr,inside=sorted.filter(v=>v>=lowerFence&&v<=upperFence);return{q1,median,q3,low:inside[0]??sorted[0],high:inside[inside.length-1]??sorted[sorted.length-1]}}
function jitter(id,index,span=34){let h=0;for(const c of id)h=(h*31+c.charCodeAt(0))>>>0;return(((h%1000)/999)-.5)*span+((index%3)-1)*1.5}
function axes(s,lo,hi,L,T,W,H,digits=2){for(let i=0;i<5;i++){const y=T+H*i/4,v=hi-(hi-lo)*i/4;s.append(el('line',{x1:L,x2:L+W,y1:y,y2:y,class:'grid'}));s.append(el('text',{x:L-9,y:y+4,'text-anchor':'end',class:'muted'},v.toFixed(digits)))}s.append(el('line',{x1:L,x2:L,y1:T,y2:T+H,class:'axis'}));s.append(el('line',{x1:L,x2:L+W,y1:T+H,y2:T+H,class:'axis'}))}
const UNIT=['simpson','pielou','evar','gini_dominance','low_abundance_rarity','goods_coverage'];
function dec(m){const d=D.alpha_metrics.find(x=>x[0]===m);return d?d[3]:3}
function effectiveRange(values,metric){const range=extent(values),lo=Math.max(0,range[0]),hi=UNIT.includes(metric)?Math.min(1,range[1]):range[1];return hi<=lo?[lo,lo+1]:[lo,hi]}
function densityPath(values,x,yOf,width){if(values.length<3)return'';const [lo,hi]=extent(values),steps=28,sd=Math.sqrt(values.reduce((s,v)=>s+(v-values.reduce((a,b)=>a+b,0)/values.length)**2,0)/Math.max(1,values.length-1)),band=Math.max(sd*.65,(hi-lo)/12,1e-6),dens=[];for(let i=0;i<=steps;i++){const v=lo+(hi-lo)*i/steps,d=values.reduce((sum,p)=>sum+Math.exp(-.5*((v-p)/band)**2),0);dens.push([v,d])}const max=Math.max(...dens.map(d=>d[1]))||1;const right=dens.map(([v,d])=>`${x+d/max*width},${yOf(v)}`).join(' L '),left=[...dens].reverse().map(([v])=>`${x},${yOf(v)}`).join(' L ');return`M ${right} L ${left} Z`}
function drawDistribution(svg,series,options={}){clear(svg);svg.setAttribute('viewBox','0 0 660 430');const all=series.flatMap(g=>g.rows.map(r=>r.value)),[lo,hi]=effectiveRange(all,options.metric||''),L=72,R=20,T=24,B=86,W=660-L-R,H=430-T-B,yOf=v=>T+H-(v-lo)/(hi-lo)*H;axes(svg,lo,hi,L,T,W,H,options.metric==='distance'?2:dec(options.metric));if(options.yLabel)svg.append(el('text',{x:16,y:T+H/2,transform:`rotate(-90 16 ${T+H/2})`,'text-anchor':'middle',class:'muted'},options.yLabel));series.forEach((item,gi)=>{const x=L+W*(gi+.5)/series.length,color=C[gi%C.length],boxWidth=Math.min(58,W/series.length*.46),values=item.rows.map(r=>r.value);svg.append(el('text',{x,y:T+H+24,'text-anchor':'middle'},item.group.length>18?item.group.slice(0,17)+'…':item.group));svg.append(el('text',{x,y:T+H+42,'text-anchor':'middle',class:'muted'},'n = '+values.length));if(options.violin&&values.length>=3){svg.append(el('path',{d:densityPath(values,x,yOf,Math.min(42,W/series.length*.34)),fill:color,'fill-opacity':.17,stroke:color,'stroke-width':1.2}))}if(options.box&&values.length>=2){const b=boxStats(values),yQ1=yOf(b.q1),yQ3=yOf(b.q3),yMed=yOf(b.median),yLow=yOf(b.low),yHigh=yOf(b.high);svg.append(el('line',{x1:x,x2:x,y1:yHigh,y2:yQ3,stroke:color,'stroke-width':1.5}));svg.append(el('line',{x1:x,x2:x,y1:yQ1,y2:yLow,stroke:color,'stroke-width':1.5}));svg.append(el('line',{x1:x-boxWidth*.28,x2:x+boxWidth*.28,y1:yHigh,y2:yHigh,stroke:color,'stroke-width':1.5}));svg.append(el('line',{x1:x-boxWidth*.28,x2:x+boxWidth*.28,y1:yLow,y2:yLow,stroke:color,'stroke-width':1.5}));svg.append(el('rect',{x:x-boxWidth/2,y:Math.min(yQ3,yQ1),width:boxWidth,height:Math.max(1,Math.abs(yQ1-yQ3)),fill:'white','fill-opacity':.82,stroke:color,'stroke-width':2,rx:2}));svg.append(el('line',{x1:x-boxWidth/2,x2:x+boxWidth/2,y1:yMed,y2:yMed,stroke:color,'stroke-width':3}));svg.append(el('title',{},item.group+' · median '+b.median.toFixed(3)+' · IQR '+b.q1.toFixed(3)+'–'+b.q3.toFixed(3)))}const digits=options.metric==='distance'?3:dec(options.metric),placed=[];item.rows.forEach((r,ri)=>{const y=yOf(r.value),j=jitter(r.id,ri,Math.min(40,W/series.length*.38)),c=el('circle',{cx:x+j,cy:y,r:4.6,fill:color,class:'point'});c.append(el('title',{},(r.full||r.id)+': '+r.value.toFixed(digits)+(r.depth!=null?' · '+Math.round(r.depth).toLocaleString()+' reads':'')));svg.append(c);placed.push({px:x+j,py:y,label:r.label||r.id})});if(options.labels&&placed.length<=20&&series.length<=4){const lx=x+Math.max(boxWidth/2,22)+16;placed.sort((a,b)=>a.py-b.py);let last=-1e9;placed.forEach(p=>{p.ly=Math.max(p.py+3.5,last+12.5);last=p.ly});const over=last-(T+H);if(over>0)placed.forEach(p=>p.ly-=over);placed.forEach(p=>{svg.append(el('line',{x1:p.px+5,y1:p.py,x2:lx-3,y2:p.ly-3.5,stroke:'#a9b4b0','stroke-width':.8}));svg.append(el('text',{x:lx,y:p.ly,class:'pt-label'},mid(p.label,24)))})}})}
function drawSampleBars(svg,rows,metric,name){clear(svg);const sorted=[...rows].sort((a,b)=>b.value-a.value),n=sorted.length,L=150,R=80,T=40,B=46,rowH=Math.max(22,Math.min(46,(430-T-B)/Math.max(n,1))),H=rowH*n,W=660-L-R,total=Math.max(430,T+H+B);svg.setAttribute('viewBox','0 0 660 '+total);const vals=sorted.map(r=>r.value),top=Math.max(...vals,0),hi=UNIT.includes(metric)?Math.min(1,top*1.08)||1:top*1.08||1,xOf=v=>L+v/hi*W,gs=groups(D.alpha),med=quantile(vals,.5),digits=dec(metric);for(let i=0;i<=4;i++){const x=L+W*i/4;svg.append(el('line',{x1:x,x2:x,y1:T,y2:T+H,class:'grid'}));svg.append(el('text',{x,y:T+H+16,'text-anchor':'middle',class:'muted'},(hi*i/4).toFixed(digits)))}sorted.forEach((r,i)=>{const y=T+i*rowH+rowH/2,color=C[gs.indexOf(r.group)%C.length];svg.append(el('text',{x:L-8,y:y+4,'text-anchor':'end'},mid(r.label,24)));svg.append(el('line',{x1:L,x2:xOf(r.value),y1:y,y2:y,stroke:color,'stroke-width':2.4}));const c=el('circle',{cx:xOf(r.value),cy:y,r:5.5,fill:color,class:'point'});c.append(el('title',{},r.full+' · '+r.group+' · '+name+' '+r.value.toFixed(digits)+' · '+Math.round(r.depth).toLocaleString()+' reads'));svg.append(c);svg.append(el('text',{x:xOf(r.value)+9,y:y+4,class:'muted'},r.value.toFixed(digits)))});svg.append(el('line',{x1:xOf(med),x2:xOf(med),y1:T-10,y2:T+H,stroke:'#a94e34','stroke-dasharray':'5 4','stroke-width':1.4}));svg.append(el('text',{x:xOf(med),y:T-15,'text-anchor':'middle',class:'median'},'cohort median '+med.toFixed(digits)));svg.append(el('text',{x:L+W/2,y:T+H+36,'text-anchor':'middle',class:'muted'},name))}
function drawAlpha(){const names=Object.fromEntries(D.alpha_metrics.map(m=>[m[0],m[2]])),views={sample:'per sample',box:'box + individual samples',raincloud:'raincloud (density + box + samples)',points:'individual samples'},svg=document.getElementById('alpha'),rows=D.alpha.filter(r=>r[alphaMetric]!=null).map(r=>({id:r.sample_id,full:r.sample_id,label:r.label||r.sample_id,group:r.group,depth:r.depth,value:r[alphaMetric]}));if(alphaView==='sample'){drawSampleBars(svg,rows,alphaMetric,names[alphaMetric])}else{const series=groups(rows).map(group=>({group,rows:rows.filter(r=>r.group===group)}));drawDistribution(svg,series,{metric:alphaMetric,box:alphaView!=='points',violin:alphaView==='raincloud',labels:true,yLabel:names[alphaMetric]})}document.getElementById('alpha-title').textContent=names[alphaMetric]+' — '+views[alphaView];const pooled=D.group_display_mode==='cohort';document.getElementById('alpha-caption').textContent=(alphaView==='sample'?'One row per sample, sorted by value; the dashed line is the pooled cohort median'+(pooled?'.':'; colour shows '+D.group_column+'.'):pooled?(D.alpha.length<=20?'The box summarises the pooled cohort; each labelled point is one sample.':'The box summarises the pooled cohort; each point is one sample (hover for its ID). Choose “Per sample” to see every sample labelled.'):'Samples are grouped by '+D.group_column+'; singleton groups remain points without a box.')+(D.label_note?' '+D.label_note:'')+(D.depth_note||' Values depend on sequencing depth; compare samples with similar read counts.')}
function ellipse(svg,rows,xOf,yOf,color){if(rows.length<3)return;const mx=rows.reduce((s,p)=>s+p.x,0)/rows.length,my=rows.reduce((s,p)=>s+p.y,0)/rows.length,vx=rows.reduce((s,p)=>s+(p.x-mx)**2,0)/(rows.length-1),vy=rows.reduce((s,p)=>s+(p.y-my)**2,0)/(rows.length-1),cv=rows.reduce((s,p)=>s+(p.x-mx)*(p.y-my),0)/(rows.length-1),term=Math.sqrt(Math.max(0,(vx-vy)**2+4*cv*cv)),l1=(vx+vy+term)/2,l2=Math.max(0,(vx+vy-term)/2),angle=.5*Math.atan2(2*cv,vx-vy)*180/Math.PI,rx=Math.abs(xOf(mx+1.5*Math.sqrt(l1))-xOf(mx)),ry=Math.abs(yOf(my+1.5*Math.sqrt(l2))-yOf(my));svg.append(el('ellipse',{cx:xOf(mx),cy:yOf(my),rx,ry,fill:color,'fill-opacity':.045,stroke:color,'stroke-width':1.4,'stroke-dasharray':'5 3','clip-path':'url(#pcoa-clip)',transform:`rotate(${-angle} ${xOf(mx)} ${yOf(my)})`}))}
function drawPcoa(metric,nm=false){const s=document.getElementById('beta');clear(s);s.setAttribute('viewBox','0 0 660 430');const b=D.beta[metric],pts=nm?b.points.map((p,i)=>({...p,x:b.nmds.points[i][0],y:b.nmds.points[i][1]})):b.points,gs=groups(pts),[xmin,xmax]=extent(pts.map(p=>p.x)),[ymin,ymax]=extent(pts.map(p=>p.y)),L=72,R=24,T=46,B=64,W=660-L-R,H=430-T-B,xOf=v=>L+(v-xmin)/(xmax-xmin)*W,yOf=v=>T+H-(v-ymin)/(ymax-ymin)*H,defs=el('defs'),clip=el('clipPath',{id:'pcoa-clip'});clip.append(el('rect',{x:L,y:T,width:W,height:H}));defs.append(clip);s.append(defs);for(let i=0;i<5;i++){const x=L+W*i/4,y=T+H*i/4;s.append(el('line',{x1:x,x2:x,y1:T,y2:T+H,class:'grid'}));s.append(el('line',{x1:L,x2:L+W,y1:y,y2:y,class:'grid'}))}s.append(el('line',{x1:L,x2:L,y1:T,y2:T+H,class:'axis'}));s.append(el('line',{x1:L,x2:L+W,y1:T+H,y2:T+H,class:'axis'}));gs.forEach((g,gi)=>{const color=C[gi%C.length],lx=L+gi*(W/Math.max(1,gs.length));s.append(el('circle',{cx:lx+5,cy:18,r:5,fill:color}));s.append(el('text',{x:lx+15,y:22},g.length>18?g.slice(0,17)+'…':g));if(gs.length>=2)ellipse(s,pts.filter(p=>p.group===g),xOf,yOf,color)});pts.forEach(p=>{const color=C[gs.indexOf(p.group)%C.length],x=xOf(p.x),y=yOf(p.y);const dot=el('circle',{cx:x,cy:y,r:6,fill:color,class:'point'});dot.append(el('title',{},p.sample_id+' · '+p.group));s.append(dot);const lab=p.label||p.sample_id;const nearRight=x>L+W-95;if(pts.length<=24)s.append(el('text',{x:nearRight?x-8:x+8,y:y-7,class:'pt-label','text-anchor':nearRight?'end':'start'},mid(lab,22)))});s.append(el('text',{x:L+W/2,y:416,'text-anchor':'middle'},nm?'NMDS 1':'PCoA 1 ('+b.explained[0].toFixed(1)+'%)'));s.append(el('text',{x:16,y:T+H/2,transform:'rotate(-90 16 '+(T+H/2)+')','text-anchor':'middle'},nm?'NMDS 2':'PCoA 2 ('+b.explained[1].toFixed(1)+'%)'))}
function distanceSeries(metric){const b=D.beta[metric],pts=b.points,gs=groups(pts),series=[];gs.forEach(group=>{const indices=pts.map((p,i)=>p.group===group?i:-1).filter(i=>i>=0),rows=[];for(let a=0;a<indices.length;a++)for(let c=0;c<a;c++)rows.push({id:pts[indices[a]].sample_id+' ↔ '+pts[indices[c]].sample_id,value:b.distances[indices[a]][indices[c]]});if(rows.length)series.push({group:group+' within',rows})});if(series.length===0){const rows=[];for(let i=0;i<pts.length;i++)for(let j=0;j<i;j++)rows.push({id:pts[i].sample_id+' ↔ '+pts[j].sample_id,value:b.distances[i][j]});series.push({group:'All pairwise',rows})}return series}
function drawDistance(metric){drawDistribution(document.getElementById('beta'),distanceSeries(metric),{metric:'distance',box:true,violin:true})}
function heatColor(value,max){const t=max?value/max:0,r=Math.round(242+(182-242)*t),g=Math.round(247+(74-247)*t),b=Math.round(244+(55-244)*t);return`rgb(${r},${g},${b})`}
function drawHeatmap(metric){const s=document.getElementById('beta');clear(s);s.setAttribute('viewBox','0 0 660 430');const b=D.beta[metric],lab=b.labels||b.samples,order=b.cluster_order,n=order.length,L=115,T=75,cell=Math.max(.6,Math.min(24,300/n)),max=Math.max(...b.distances.flat())||1;order.forEach((row,ri)=>{order.forEach((col,ci)=>{const v=b.distances[row][col],rect=el('rect',{x:L+ci*cell,y:T+ri*cell,width:cell+.2,height:cell+.2,fill:heatColor(v,max)});rect.append(el('title',{},b.samples[row]+' ↔ '+b.samples[col]+': '+v.toFixed(4)));s.append(rect)});if(n<=24)s.append(el('text',{x:L-6,y:T+(ri+.72)*cell,'text-anchor':'end'},mid(lab[row],18)))});if(n<=24)order.forEach((col,ci)=>s.append(el('text',{x:L+(ci+.55)*cell,y:T-6,transform:`rotate(-55 ${L+(ci+.55)*cell} ${T-6})`},mid(lab[col],16))));const sy=T+n*cell+17;s.append(el('text',{x:L,y:sy+11,class:'muted'},'Colour scale: '+metric+' distance'));const sx=L+225;for(let i=0;i<100;i++)s.append(el('rect',{x:sx+i*2,y:sy,width:2.2,height:12,fill:heatColor(i/99,1)}));[0,.25,.5,.75,1].forEach(f=>{s.append(el('line',{x1:sx+f*198,x2:sx+f*198,y1:sy+12,y2:sy+16,class:'axis'}));s.append(el('text',{x:sx+f*198,y:sy+26,'text-anchor':'middle',class:'muted'},(f*max).toFixed(2)))});s.append(el('text',{x:sx+212,y:sy+11,class:'muted'},'0 = identical'))}
function drawBeta(){const b=D.beta[betaMetric],hasNmds=!!(b.nmds&&b.nmds.points),nm=betaView==='nmds'&&hasNmds;if(betaView==='pcoa'||betaView==='nmds')drawPcoa(betaMetric,nm);else if(betaView==='distance')drawDistance(betaMetric);else drawHeatmap(betaMetric);const labels={pcoa:'PCoA ordination',nmds:nm?'NMDS ordination (stress '+b.nmds.stress.toFixed(3)+')':'PCoA ordination (NMDS not computed)',distance:'within-group distance distribution',heatmap:'clustered distance heatmap'};document.getElementById('beta-title').textContent=betaMetric+' — '+labels[betaView];document.getElementById('beta-caption').textContent=betaView==='nmds'?(nm?'Non-metric MDS keeps the rank order of the distances; axes have no units. Kruskal stress-1 below 0.1 is a good fit, above 0.2 a poor one.':'NMDS was not computed for this distance (fewer than 3 or more than '+150+' samples, or a tree-based view); PCoA is shown instead.'):betaView==='pcoa'?(D.group_display_mode==='cohort'?'Points are samples. No comparison groups were supplied, so no group ellipses are drawn.':'Points are samples; dashed ellipses show 1.5 standard deviations for groups with n ≥ 3.')+' Labels are printed for up to 24 samples; hover a point for its complete ID.':betaView==='distance'?'Boxes and rainclouds summarize within-group pairwise dissimilarities.':'Every sample-to-sample distance is shown; ordering uses average-linkage clustering.'}
const EXPORT_STYLE='.axis{stroke:#7e8a86;stroke-width:1}.grid{stroke:#dfe6e3;stroke-width:1}text{fill:#21312d;font:11px Arial,sans-serif}.muted{fill:#64736e}.point{stroke:white;stroke-width:1.3}.pt-label{font-size:10.5px}.median{fill:#a94e34}';
function svgSize(svg){const v=svg.viewBox.baseVal;return{w:Math.round((v&&v.width||660)*3),h:Math.round((v&&v.height||430)*3)}}
function chartName(id){const title=document.getElementById(id+'-title').textContent.trim().toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'');return'antradrishti-'+title}
function serializedSvg(svg){const clone=svg.cloneNode(true),style=document.createElementNS(NS,'style');style.textContent=EXPORT_STYLE;clone.insertBefore(style,clone.firstChild);clone.setAttribute('xmlns',NS);const size=svgSize(svg);clone.setAttribute('width',String(size.w));clone.setAttribute('height',String(size.h));return new XMLSerializer().serializeToString(clone)}
function saveBlob(blob,name){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000)}
async function rasterize(svg){const source=serializedSvg(svg),url=URL.createObjectURL(new Blob([source],{type:'image/svg+xml;charset=utf-8'})),image=new Image();await new Promise((resolve,reject)=>{image.onload=resolve;image.onerror=reject;image.src=url});const canvas=document.createElement('canvas'),size=svgSize(svg);canvas.width=size.w;canvas.height=size.h;const ctx=canvas.getContext('2d');ctx.fillStyle='white';ctx.fillRect(0,0,canvas.width,canvas.height);ctx.drawImage(image,0,0,canvas.width,canvas.height);URL.revokeObjectURL(url);return canvas}
function canvasBlob(canvas,type,quality){return new Promise((resolve,reject)=>canvas.toBlob(blob=>blob?resolve(blob):reject(new Error('Image conversion failed')),type,quality))}
function tiffBlob(canvas){const w=canvas.width,h=canvas.height,rgba=canvas.getContext('2d').getImageData(0,0,w,h).data,entries=12,ifd=8,ifdSize=2+entries*12+4,bits=ifd+ifdSize,xres=bits+6,yres=xres+8,pixels=yres+8,byteCount=w*h*3,buffer=new ArrayBuffer(pixels+byteCount),v=new DataView(buffer);v.setUint16(0,0x4949,true);v.setUint16(2,42,true);v.setUint32(4,ifd,true);v.setUint16(ifd,entries,true);let o=ifd+2;const entry=(tag,type,count,value,short=false)=>{v.setUint16(o,tag,true);v.setUint16(o+2,type,true);v.setUint32(o+4,count,true);if(short)v.setUint16(o+8,value,true);else v.setUint32(o+8,value,true);o+=12};entry(256,4,1,w);entry(257,4,1,h);entry(258,3,3,bits);entry(259,3,1,1,true);entry(262,3,1,2,true);entry(273,4,1,pixels);entry(277,3,1,3,true);entry(278,4,1,h);entry(279,4,1,byteCount);entry(282,5,1,xres);entry(283,5,1,yres);entry(296,3,1,2,true);v.setUint32(o,0,true);v.setUint16(bits,8,true);v.setUint16(bits+2,8,true);v.setUint16(bits+4,8,true);v.setUint32(xres,300,true);v.setUint32(xres+4,1,true);v.setUint32(yres,300,true);v.setUint32(yres+4,1,true);const rgb=new Uint8Array(buffer,pixels,byteCount);for(let i=0,j=0;i<rgba.length;i+=4){rgb[j++]=rgba[i];rgb[j++]=rgba[i+1];rgb[j++]=rgba[i+2]}return new Blob([buffer],{type:'image/tiff'})}
function concatBytes(parts){const size=parts.reduce((n,p)=>n+p.length,0),out=new Uint8Array(size);let at=0;for(const p of parts){out.set(p,at);at+=p.length}return out}
function asciiBytes(text){const bytes=new Uint8Array(text.length);for(let i=0;i<text.length;i++)bytes[i]=text.charCodeAt(i)&255;return bytes}
async function pdfBlob(canvas){const jpeg=new Uint8Array(await(await canvasBlob(canvas,'image/jpeg',.96)).arrayBuffer()),parts=[],offsets=[0];let length=0;const add=x=>{const b=typeof x==='string'?asciiBytes(x):x;parts.push(b);length+=b.length},object=(n,body)=>{offsets[n]=length;add(n+' 0 obj\n'+body+'\nendobj\n')};add('%PDF-1.4\n');object(1,'<< /Type /Catalog /Pages 2 0 R >>');object(2,'<< /Type /Pages /Kids [3 0 R] /Count 1 >>');const pageW=842,pageH=595,scale=Math.min((pageW-40)/canvas.width,(pageH-40)/canvas.height),drawW=canvas.width*scale,drawH=canvas.height*scale,x=(pageW-drawW)/2,y=(pageH-drawH)/2,content='q '+drawW.toFixed(2)+' 0 0 '+drawH.toFixed(2)+' '+x.toFixed(2)+' '+y.toFixed(2)+' cm /Im0 Do Q';object(3,'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 '+pageW+' '+pageH+'] /Resources << /XObject << /Im0 4 0 R >> >> /Contents 5 0 R >>');offsets[4]=length;add('4 0 obj\n<< /Type /XObject /Subtype /Image /Width '+canvas.width+' /Height '+canvas.height+' /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode /Length '+jpeg.length+' >>\nstream\n');add(jpeg);add('\nendstream\nendobj\n');object(5,'<< /Length '+content.length+' >>\nstream\n'+content+'\nendstream');const xref=length;add('xref\n0 6\n0000000000 65535 f \n');for(let i=1;i<=5;i++)add(String(offsets[i]).padStart(10,'0')+' 00000 n \n');add('trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n'+xref+'\n%%EOF');return new Blob([concatBytes(parts)],{type:'application/pdf'})}
async function downloadChart(id,format,button){const svg=document.getElementById(id),name=chartName(id),label=button.textContent;button.disabled=true;button.textContent='Preparing…';try{if(format==='svg')saveBlob(new Blob([serializedSvg(svg)],{type:'image/svg+xml;charset=utf-8'}),name+'.svg');else{const canvas=await rasterize(svg);if(format==='png')saveBlob(await canvasBlob(canvas,'image/png'),name+'.png');else if(format==='jpeg')saveBlob(await canvasBlob(canvas,'image/jpeg',.96),name+'.jpg');else if(format==='tiff')saveBlob(tiffBlob(canvas),name+'.tiff');else if(format==='pdf')saveBlob(await pdfBlob(canvas),name+'.pdf')}}catch(error){console.error(error);alert('Could not export this chart: '+error.message)}finally{button.disabled=false;button.textContent=label}}
function active(selector,value){document.querySelectorAll(selector).forEach(button=>button.classList.toggle('active',button.dataset.alphaMetric===value||button.dataset.alphaView===value||button.dataset.betaMetric===value||button.dataset.betaView===value))}
document.querySelectorAll('[data-export]').forEach(b=>b.onclick=()=>downloadChart(b.dataset.export,b.dataset.format,b));
document.querySelectorAll('[data-alpha-metric]').forEach(b=>b.onclick=()=>{alphaMetric=b.dataset.alphaMetric;active('[data-alpha-metric]',alphaMetric);drawAlpha()});
document.querySelectorAll('[data-alpha-view]').forEach(b=>b.onclick=()=>{alphaView=b.dataset.alphaView;active('[data-alpha-view]',alphaView);drawAlpha()});
document.querySelectorAll('[data-beta-metric]').forEach(b=>b.onclick=()=>{betaMetric=b.dataset.betaMetric;active('[data-beta-metric]',betaMetric);drawBeta()});
document.querySelectorAll('[data-beta-view]').forEach(b=>b.onclick=()=>{betaView=b.dataset.betaView;active('[data-beta-view]',betaView);drawBeta()});
active('[data-alpha-view]',alphaView);active('[data-beta-view]',betaView);drawAlpha();drawBeta();
</script></body></html>'''


ACTIVE = ' class="active"'


def _cell(value, decimals: int) -> str:
    if value is None:
        return '<td class="muted">&ndash;</td>'
    return f"<td>{value:.{decimals}f}</td>"


def render(data: dict, output: Path, alpha_view: str = "box", beta_view: str = "pcoa", *,
           title: str = "Alpha and beta diversity", features_label: str = "",
           depth_head: str = "Reads", method: str = "", stats_html: str = "") -> None:
    """Draw the dashboard. Other views (e.g. Faith PD/UniFrac) pass their own metrics in data."""
    evidence = (
        f"Group-aware display using {data['group_column']}"
        if data["group_display_mode"] == "metadata"
        else "Descriptive cohort display"
    )
    metrics = data.get("alpha_metrics") or ALPHA_METRICS
    data = {**data, "alpha_metrics": metrics}
    rows = "".join(
        "<tr>"
        f"<td><strong>{html.escape(row['label'])}</strong></td>"
        f"<td>{html.escape(row['sample_id'])}</td>"
        f"<td>{html.escape(row['group'])}</td>"
        f"<td>{html.escape(row['metadata_group'] or 'Not provided')}</td>"
        f"{_cell(row.get('depth'), 0)}"
        + "".join(_cell(row.get(key), decimals) for key, _, _, decimals in metrics)
        + "</tr>"
        for row in data["alpha"]
    )
    warning = html.escape(data["group_warning"] or (
        "Replicated groups are available. Boxes summarize groups with n≥2; inferential statistics remain "
        "separate and require at least two groups with n≥3."
    ))
    alpha_buttons = "".join(
        f'<button data-alpha-metric="{html.escape(key)}"{ACTIVE if i == 0 else ""}>{html.escape(label)}</button>'
        for i, (key, label, _, _) in enumerate(metrics)
    )
    beta_buttons = "".join(
        f'<button data-beta-metric="{html.escape(name)}"{ACTIVE if i == 0 else ""}>{html.escape(name)}</button>'
        for i, name in enumerate(data["beta"])
    )
    replacements = {
        "__TITLE__": html.escape(title),
        "__STATS__": stats_html,
        "__ALPHA_BUTTONS__": alpha_buttons,
        "__BETA_BUTTONS__": beta_buttons,
        "__METHOD__": html.escape(method) + (" " if method else ""),
        "__DEPTH_HEAD__": html.escape(depth_head),
        "__ALPHA_HEADS__": "".join(f"<th>{html.escape(label)}</th>" for _, label, _, _ in metrics),
        "__EVIDENCE__": html.escape(evidence),
        "__SAMPLES__": str(data["samples"]),
        "__FEATURES__": html.escape(features_label or f"{data['features']} features"),
        "__GROUP_WARNING__": warning,
        "__TABLE_ROWS__": rows,
        "__PAYLOAD__": json.dumps(data, separators=(",", ":")).replace("</", "<\\/"),
        "__COLORS__": json.dumps(COLORS),
        "__ALPHA_VIEW__": alpha_view,
        "__BETA_VIEW__": beta_view,
    }
    document = DASHBOARD_TEMPLATE
    for marker, value in replacements.items():
        document = document.replace(marker, value)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(document, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-table", type=Path, required=True)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--alpha-view", choices=("sample", "box", "raincloud", "points"), default="box")
    parser.add_argument("--beta-view", choices=("pcoa", "nmds", "distance", "heatmap"), default="pcoa")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    data = calculate(args.feature_table, args.metadata, args.group_column)
    render(data, args.output, args.alpha_view, args.beta_view,
           method=("Alpha metrics are computed on each library's unrarefied read counts; Chao1, ACE, Fisher's alpha "
                   "and Good's coverage use singleton and doubleton counts and are left out when the table is not "
                   "integer counts. Gini dominance is taken over every feature in the table. Jensen-Shannon is the "
                   "square root of the base-2 divergence; Aitchison is the Euclidean distance after a centred "
                   f"log-ratio transform with a pseudocount of {CLR_PSEUDOCOUNT:g}."))
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    summary = {key: value for key, value in data.items() if key not in {"alpha", "beta"}}
    summary["available_alpha_graphs"] = ["sample", "box", "raincloud", "points"]
    summary["available_beta_graphs"] = ["pcoa", "nmds", "distance", "heatmap"]
    summary["default_alpha_graph"] = args.alpha_view
    summary["default_beta_graph"] = args.beta_view
    args.summary.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({"samples": data["samples"], "features": data["features"], "viewer": args.output.name}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
