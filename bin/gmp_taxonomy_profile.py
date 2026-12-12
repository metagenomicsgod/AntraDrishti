#!/usr/bin/env python3
"""Create an interactive multi-rank taxonomic composition dashboard."""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
from pathlib import Path

from gmp_group_bands import JS_BANDS, load_groups, sample_grouping
from gmp_labels import label_note, short_sample_labels
from gmp_tree_view import RANKS, load_taxonomy, missing_rank_name


def read_table(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open(encoding="utf-8-sig") as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        rows = csv.reader([first, *handle], delimiter="\t")
        header = next(rows)
        samples = header[1:]
        features = {}
        for row in rows:
            if not row or row[0].startswith("#"):
                continue
            try:
                features[row[0]] = [float(value or 0) for value in row[1:1 + len(samples)]]
            except ValueError:
                continue
    return samples, features


def aggregate(samples: list[str], features: dict[str, list[float]], taxonomy: dict[str, dict[str, str]]) -> dict:
    result = {}
    for rank, _ in RANKS[1:]:
        taxa: dict[str, list[float]] = {}
        for feature, values in features.items():
            lineage = taxonomy.get(feature, {})
            name = lineage.get(rank) or missing_rank_name(rank, lineage or {key: "" for key, _ in RANKS})
            target = taxa.setdefault(name, [0.0] * len(samples))
            for index, value in enumerate(values):
                target[index] += value
        totals = [sum(values[index] for values in taxa.values()) for index in range(len(samples))]
        relative = {
            name: [(values[index] / totals[index] * 100) if totals[index] else 0.0 for index in range(len(samples))]
            for name, values in taxa.items()
        }
        ranked = sorted(relative, key=lambda name: sum(relative[name]) / max(len(samples), 1), reverse=True)
        result[rank] = {"taxa": relative, "counts": taxa, "order": ranked}
    return result


DOMAIN_CLASSES = ("bacteria", "archaea", "eukaryota", "organelle", "unassigned")


def domain_class(lineage: dict[str, str]) -> str:
    """Classify one ASV lineage for the 16S identity check."""
    if lineage.get("family", "").lower() == "mitochondria" or lineage.get("order", "").lower() == "chloroplast":
        return "organelle"
    domain = lineage.get("domain", "").lower()
    if domain in {"bacteria", "archaea", "eukaryota"}:
        return domain
    return "unassigned"


def domain_composition(samples: list[str], features: dict[str, list[float]], taxonomy: dict[str, dict[str, str]]) -> dict:
    """Share of feature-table reads per domain class, pooled and per sample.

    A bacterial 16S amplicon dataset should be dominated by Bacteria. A low
    bacterial share means the S-pool reads were not recognised as bacterial
    16S rRNA and downstream taxonomy, diversity and PICRUSt2 cannot be
    interpreted biologically.
    """
    counts = {sample: {name: 0.0 for name in DOMAIN_CLASSES} for sample in samples}
    for feature, values in features.items():
        name = domain_class(taxonomy.get(feature, {}))
        for sample, value in zip(samples, values):
            counts[sample][name] += value
    pooled = {name: sum(counts[sample][name] for sample in samples) for name in DOMAIN_CLASSES}

    def fractions(block: dict[str, float]) -> dict[str, float]:
        total = sum(block.values())
        return {name: (block[name] / total if total else 0.0) for name in DOMAIN_CLASSES}

    return {
        "pooled": fractions(pooled),
        "per_sample": {sample: fractions(counts[sample]) for sample in samples},
        "definition": "Fraction of feature-table reads; organelle = mitochondria or chloroplast.",
    }


def write_abundance_tables(samples: list[str], data: dict, output_dir: Path, domains: dict | None = None) -> dict:
    """Write absolute counts and relative abundance together for every rank."""
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    sample_totals = {sample: 0.0 for sample in samples}
    species = data.get("species", {})
    for index, sample in enumerate(samples):
        sample_totals[sample] = sum(values[index] for values in species.get("counts", {}).values())
    for rank, block in data.items():
        for taxon in block["order"]:
            for index, sample in enumerate(samples):
                rows.append({
                    "sample_id": sample,
                    "rank": rank,
                    "taxon": taxon,
                    "read_count": f"{block['counts'][taxon][index]:.8g}",
                    "relative_abundance_percent": f"{block['taxa'][taxon][index]:.8f}",
                })
    with (output_dir / "taxonomy_rank_abundance.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["sample_id", "rank", "taxon", "read_count", "relative_abundance_percent"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)
    with (output_dir / "sample_read_totals.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "feature_table_read_count"])
        for sample in samples:
            writer.writerow([sample, f"{sample_totals[sample]:.8g}"])
    summary = {
        "samples": len(samples),
        "ranks": list(data),
        "sample_read_totals": sample_totals,
        "total_feature_table_reads": sum(sample_totals.values()),
        "count_unit": "feature-table reads",
        "relative_abundance_unit": "percent",
    }
    if domains:
        summary["domain_composition"] = domains
    (output_dir / "taxonomy_abundance_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def render(samples: list[str], data: dict, output: Path, groups=None) -> None:
    label_map = short_sample_labels(samples)
    labels = [label_map[sample] for sample in samples]
    note = label_note(samples, label_map)
    layout = sample_grouping(samples, groups)
    group_note = (f" Samples are ordered by study group (<code>{html.escape(layout['column'])}</code> column); the coloured bar "
                  "under each group spans its samples." if layout else "")
    payload = json.dumps({"samples": samples, "labels": labels, "ranks": data, "grouping": layout},
                         separators=(",", ":")).replace("</", "<\\/")
    top_genus = data.get("genus", {}).get("order", [])[:8]
    summary_rows = "".join(
        f"<tr><td>{html.escape(name)}</td><td>{sum(data['genus']['taxa'][name]) / max(len(samples), 1):.2f}%</td>"
        f"<td>{max(data['genus']['taxa'][name]):.2f}%</td></tr>" for name in top_genus
    )
    document = f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>AntraDrishti taxonomic profile</title><style>
:root{{--ink:#20302d;--muted:#65736f;--line:#d8e1dd;--wash:#f6f8f7;--brand:#0d5b48}}*{{box-sizing:border-box}}body{{margin:0;color:var(--ink);background:white;font:14px/1.45 Arial,Helvetica,sans-serif}}header{{padding:1rem 1.2rem;border-bottom:1px solid var(--line)}}h1{{margin:0;font:600 1.25rem/1.2 Georgia,"Times New Roman",serif}}header p{{margin:.3rem 0 0;color:var(--muted)}}.controls{{display:flex;gap:.4rem;flex-wrap:wrap;padding:.75rem 1.2rem;border-bottom:1px solid var(--line)}}button{{border:1px solid var(--line);border-radius:5px;background:white;padding:.42rem .65rem;cursor:pointer}}button.active{{background:var(--brand);border-color:var(--brand);color:white}}main{{display:grid;grid-template-columns:minmax(0,1.35fr) minmax(320px,.65fr);gap:1rem;padding:1rem 1.2rem}}section{{min-width:0}}h2{{font-size:1rem;margin:0 0 .25rem}}.caption{{font-size:.8rem;color:var(--muted);margin:0 0 .55rem}}svg{{display:block;width:100%;height:auto;border:1px solid var(--line);background:var(--wash)}}text{{font-size:10px;fill:var(--ink)}}.grid{{stroke:#e0e6e3;stroke-width:1}}.axis{{stroke:#7c8984;stroke-width:1}}.legend{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:.25rem .7rem;margin:.55rem 0;font-size:.75rem}}.legend span{{display:flex;align-items:center;gap:.35rem;min-width:0}}.legend i{{width:10px;height:10px;flex:0 0 auto}}.legend b{{font-weight:400;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}}table{{border-collapse:collapse;width:100%;margin-top:1rem}}th,td{{padding:.48rem .55rem;border-bottom:1px solid var(--line);text-align:left}}th{{color:var(--muted)}}.group-legend{{grid-template-columns:repeat(auto-fill,minmax(120px,max-content));border-bottom:1px solid var(--line);padding-bottom:.45rem}}.group-legend:empty{{display:none}}.group-legend em{{font-style:normal;color:var(--muted)}}@media(max-width:800px){{main{{grid-template-columns:1fr}}}}
</style></head><body><header><h1>Taxonomic composition</h1><p>{len(samples)} samples &middot; domain-to-species abundance explorer</p></header><div class="controls">{''.join(f'<button data-rank="{rank}" class="{"active" if rank == "phylum" else ""}">{rank.title()}</button>' for rank, _ in RANKS[1:])}</div><main><section><h2 id="composition-title">Phylum relative abundance</h2><p class="caption">The first bar is the pooled cohort (mean of per-sample relative abundances); each following bar is one sample. Top taxa are shown separately; remaining taxa are combined as Other.{group_note} {html.escape(note)}</p><svg id="composition" viewBox="0 0 820 470" role="img" aria-labelledby="composition-title"></svg><div id="group-legend" class="legend group-legend"></div><div id="legend" class="legend"></div></section><section><h2 id="heat-title">Top phyla by sample</h2><p class="caption">Colour compares each taxon with its own mean across samples (row z-score): red is above that taxon's mean, blue below, stronger colour is further away. Hover a cell for its relative abundance.</p><svg id="heat" viewBox="0 0 520 460" role="img" aria-labelledby="heat-title"></svg><table><thead><tr><th>Leading genus</th><th>Mean</th><th>Peak</th></tr></thead><tbody>{summary_rows}</tbody></table></section></main>
<script>{JS_BANDS}
const D={payload},C=['#315f86','#d17a42','#3e806b','#a44f61','#6d5a9b','#aa8732','#4b8091','#7a8745','#b65c86','#5b6f7a','#cf9b65','#8b6e57'];const NS='http://www.w3.org/2000/svg';function el(n,a={{}},t=''){{const x=document.createElementNS(NS,n);Object.entries(a).forEach(([k,v])=>x.setAttribute(k,v));if(t)x.textContent=t;return x}}function clear(x){{while(x.firstChild)x.removeChild(x.firstChild)}}function short(s,n=24){{return s.length>n?s.slice(0,n-1)+'…':s}}function mid(s,n){{if(s.length<=n)return s;const head=Math.max(4,Math.floor((n-1)*.3)),tail=n-1-head;return s.slice(0,head)+'…'+s.slice(-tail)}}function render(rank){{const block=D.ranks[rank],top=block.order.slice(0,11),series=[...top,'Other'],values={{}};top.forEach(k=>values[k]=block.taxa[k]);values.Other=D.samples.map((_,i)=>Math.max(0,100-top.reduce((s,k)=>s+block.taxa[k][i],0)));const svg=document.getElementById('composition');clear(svg);const G=D.grouping,ord=G?G.order:D.samples.map((_,i)=>i),L=55,R=18,T=20,B=G?104:92,W=820-L-R,H=470-T-B,LY=T+H+(G?30:18),n=D.samples.length+1,bw=Math.min(78,W/n*.68);for(let i=0;i<=4;i++){{const y=T+H*i/4;svg.append(el('line',{{x1:L,x2:L+W,y1:y,y2:y,class:'grid'}}));svg.append(el('text',{{x:L-8,y:y+4,'text-anchor':'end'}},(100-i*25)+'%'))}}const cols=[{{name:'Cohort mean',full:'Pooled cohort: mean of '+D.samples.length+' samples',i:-1}},...ord.map(i=>({{name:(D.labels||D.samples)[i],full:D.samples[i]+(G?' · '+G.groups[i]:''),i}}))],val=(taxon,i)=>i<0?values[taxon].reduce((a,b)=>a+b,0)/Math.max(values[taxon].length,1):values[taxon][i];cols.forEach((c,ci)=>{{const cx=L+W*(ci+.5)/n,x=cx-bw/2,pooled=c.i<0;let y=T+H;series.forEach((taxon,ti)=>{{const v=val(taxon,c.i),h=H*v/100;y-=h;const r=el('rect',{{x,y,width:bw,height:Math.max(h,0),fill:ti===series.length-1?'#cbd4d0':C[ti%C.length]}});r.append(el('title',{{}},c.full+' · '+taxon+': '+v.toFixed(2)+'%'));svg.append(r)}});if(pooled)svg.append(el('rect',{{x,y:T,width:bw,height:H,fill:'none',stroke:'#20302d','stroke-width':1.4}}));svg.append(el('text',{{x:cx,y:LY,'text-anchor':'end','font-weight':pooled?'700':'400',transform:`rotate(-42 ${{cx}} ${{LY}})`}},mid(c.name,22)))}});if(n>1)svg.append(el('line',{{x1:L+W/n,x2:L+W/n,y1:T-6,y2:T+H+6,stroke:'#7c8984','stroke-dasharray':'4 3'}}));if(G){{const og=ord.map(i=>G.groups[i]),cnt={{}};og.forEach(g=>cnt[g]=(cnt[g]||0)+1);const xs=k=>L+W*(k+1.5)/n;groupRuns(og).forEach(([g,a,b],ri)=>{{if(ri)svg.append(el('line',{{x1:L+W*(a+1)/n,x2:L+W*(a+1)/n,y1:T-6,y2:T+H+4,stroke:'#20302d','stroke-dasharray':'3 3'}}))}});groupBands(svg,el,groupRuns(og).map(([g,a,b])=>[g,xs(a)-bw/2,xs(b)+bw/2]),G.colors,T+H+5,cnt)}}const gl=document.getElementById('group-legend');gl.textContent='';if(G){{const head=document.createElement('span');head.innerHTML='<em>Group</em>';gl.append(head);G.group_order.forEach(g=>{{const s=document.createElement('span'),sw=document.createElement('i'),b=document.createElement('b');sw.style.background=G.colors[g];b.textContent=g+' ('+G.groups.filter(x=>x===g).length+')';s.append(sw,b);gl.append(s)}})}}const legend=document.getElementById('legend');legend.textContent='';series.forEach((taxon,i)=>{{const s=document.createElement('span'),sw=document.createElement('i'),b=document.createElement('b');sw.style.background=i===series.length-1?'#cbd4d0':C[i%C.length];b.textContent=taxon;s.append(sw,b);legend.append(s)}});document.getElementById('composition-title').textContent=rank[0].toUpperCase()+rank.slice(1)+' relative abundance';renderHeat(rank,top.slice(0,15))}}
function renderHeat(rank,taxa){{const svg=document.getElementById('heat');clear(svg);const L=190,R=18,B=18,W=520-L-R,H=366,cw=W/Math.max(D.samples.length,1),LB=(D.labels||D.samples).map(s=>mid(s,18)),up=cw<15,fs=up?Math.max(6,Math.min(10,cw*.85)):10,tl=Math.max(0,...LB.map(s=>s.length))*fs*.58,T=Math.ceil((up?tl:tl*.71)+(D.grouping?34:16)),ch=H/Math.max(taxa.length,1),block=D.ranks[rank],G=D.grouping,P={{}};(G?G.order:D.samples.map((_,i)=>i)).forEach((s,k)=>P[s]=k);svg.setAttribute('viewBox','0 0 520 '+(T+H+B));const ly=G?T-26:T-10;D.samples.forEach((s,i)=>{{const hx=L+(P[i]+.5)*cw+(up?fs*.35:0),t=el('text',{{x:hx,y:ly,'text-anchor':'start',style:'font-size:'+fs.toFixed(1)+'px',transform:`rotate(${{up?-90:-45}} ${{hx}} ${{ly}})`}},LB[i]);t.append(el('title',{{}},D.samples[i]));svg.append(t)}});if(G){{const og=G.order.map(i=>G.groups[i]),cnt={{}};og.forEach(g=>cnt[g]=(cnt[g]||0)+1);groupBands(svg,el,groupRuns(og).map(([g,a,b])=>[g,L+a*cw,L+(b+1)*cw-1]),G.colors,T-20,cnt)}}taxa.forEach((taxon,ri)=>{{svg.append(el('text',{{x:L-7,y:T+(ri+.68)*ch,'text-anchor':'end'}},short(taxon,27)));const vals=block.taxa[taxon],mean=vals.reduce((a,b)=>a+b,0)/vals.length,sd=Math.sqrt(vals.reduce((a,b)=>a+(b-mean)**2,0)/vals.length)||1;vals.forEach((v,ci)=>{{const z=(v-mean)/sd,op=Math.min(.9,.18+Math.abs(z)*.27),fill=z>=0?'#b2473f':'#356da5',r=el('rect',{{x:L+P[ci]*cw,y:T+ri*ch,width:Math.max(cw-1,1),height:Math.max(ch-1,1),fill,'fill-opacity':op}});r.append(el('title',{{}},taxon+' · '+D.samples[ci]+': '+v.toFixed(2)+'%'));svg.append(r)}})}});document.getElementById('heat-title').textContent='Top '+rank+' taxa by sample'}}document.querySelectorAll('[data-rank]').forEach(b=>b.onclick=()=>{{document.querySelectorAll('[data-rank]').forEach(x=>x.classList.toggle('active',x===b));render(b.dataset.rank)}});render('phylum');</script></body></html>'''
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(document, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxonomy", type=Path, required=True)
    parser.add_argument("--feature-table", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--abundance-output-dir", type=Path)
    parser.add_argument("--metadata", type=Path, help="metadata sheet; samples are then ordered and colour-coded by group")
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--group-order", default="", help="comma-separated group order")
    args = parser.parse_args()
    samples, features = read_table(args.feature_table)
    taxonomy = load_taxonomy(args.taxonomy)
    data = aggregate(samples, features, taxonomy)
    render(samples, data, args.output, load_groups(args.metadata, args.group_column, args.group_order))
    if args.abundance_output_dir:
        write_abundance_tables(samples, data, args.abundance_output_dir, domain_composition(samples, features, taxonomy))
    print(json.dumps({"samples": len(samples), "features": len(features), "viewer": args.output.name}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
