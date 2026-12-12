#!/usr/bin/env python3
"""Render publication-style rectangular, circular, and Krona taxonomy trees."""

from __future__ import annotations

import argparse
import csv
import html
import itertools
import json
from pathlib import Path


RANKS = [
    ("domain", "d__"), ("phylum", "p__"), ("class", "c__"),
    ("order", "o__"), ("family", "f__"), ("genus", "g__"), ("species", "s__"),
]


def newick_tip_names(text: str) -> set[str]:
    tips, token, quoted, is_tip = set(), "", None, True
    for char in text.strip().rstrip(";"):
        if char in "'\"":
            quoted = None if quoted == char else (char if quoted is None else quoted)
        elif quoted is None and char in "(),":
            if token and is_tip:
                tips.add(token.split(":", 1)[0].strip())
            token, is_tip = "", char in "(,"
        else:
            token += char
    if token and is_tip:
        tips.add(token.split(":", 1)[0].strip())
    return {tip for tip in tips if tip}


def load_taxonomy(path: Path) -> dict[str, dict[str, str]]:
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feature = row.get("feature_id") or row.get("Feature ID") or ""
            raw = row.get("consensus_taxonomy") or row.get("Taxon") or ""
            values = {rank: "" for rank, _ in RANKS}
            for part in raw.split(";"):
                clean = part.strip()
                for rank, prefix in RANKS:
                    if clean.startswith(prefix):
                        values[rank] = clean[len(prefix):].strip()
                        break
            result[feature] = values
    return result


def load_abundance(path: Path) -> dict[str, float]:
    with path.open(encoding="utf-8-sig") as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        reader = csv.reader(itertools.chain([first], handle), delimiter="\t")
        next(reader, None)
        totals = {}
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            try:
                totals[row[0]] = sum(float(value or 0) for value in row[1:])
            except ValueError:
                continue
    return totals


def missing_rank_name(rank: str, values: dict[str, str]) -> str:
    if rank == "species" and values.get("genus"):
        return f"{values['genus']} sp."
    parents = [name for name, _ in RANKS[:next(i for i, item in enumerate(RANKS) if item[0] == rank)] if values.get(name)]
    return f"Unclassified {rank}" + (f" ({values[parents[-1]]})" if parents else "")


def build_hierarchy(taxonomy: dict[str, dict[str, str]], abundance: dict[str, float], tips: set[str]) -> dict:
    root = {"name": "Microbiome", "rank": "root", "weight": 0.0, "features": 0, "children": {}}
    for feature in sorted(tips):
        values = taxonomy.get(feature)
        if not values:
            continue
        weight = max(abundance.get(feature, 1.0), 0.0001)
        root["weight"] += weight; root["features"] += 1
        current = root
        for rank, _ in RANKS:
            name = values.get(rank) or missing_rank_name(rank, values)
            child = current["children"].setdefault(name, {"name": name, "rank": rank, "weight": 0.0, "features": 0, "children": {}})
            child["weight"] += weight; child["features"] += 1
            current = child

    def finalize(node: dict) -> dict:
        children = sorted(node["children"].values(), key=lambda child: (-child["weight"], child["name"]))
        node["children"] = [finalize(child) for child in children]
        return node
    return finalize(root)


def rank_counts(root: dict) -> dict[str, int]:
    counts = {rank: 0 for rank, _ in RANKS}
    def walk(node: dict) -> None:
        if node["rank"] in counts:
            counts[node["rank"]] += 1
        for child in node["children"]:
            walk(child)
    walk(root)
    return counts


def render(newick: Path, output: Path, summary: Path | None = None,
           taxonomy_path: Path | None = None, feature_table: Path | None = None) -> dict:
    tips = newick_tip_names(newick.read_text(encoding="utf-8"))
    taxonomy = load_taxonomy(taxonomy_path) if taxonomy_path else {}
    abundance = load_abundance(feature_table) if feature_table else {}
    hierarchy = build_hierarchy(taxonomy, abundance, tips)
    counts = rank_counts(hierarchy)
    named_tips = sum(tip in taxonomy for tip in tips)
    data_json = json.dumps(hierarchy, separators=(",", ":")).replace("</", "<\\/")
    count_text = " · ".join(f"{rank.title()} {counts[rank]}" for rank, _ in RANKS[1:])
    document = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AntraDrishti taxonomy dendrograms</title><style>
:root{{--ink:#182831;--muted:#65747D;--line:#D7E0E5;--wash:#F5F7F8;--paper:#FFF;--blue:#315F86;--red:#A63D40}}*{{box-sizing:border-box}}body{{margin:0;background:var(--paper);color:var(--ink);font:14px/1.4 Arial,"Helvetica Neue",sans-serif}}header{{padding:1rem 1.2rem .85rem;border-bottom:1px solid var(--line)}}h1{{font:600 18px/1.2 Georgia,serif;margin:0 0 .7rem}}.meta{{font:400 12px Arial,sans-serif;color:var(--muted)}}.controls{{display:flex;gap:.5rem;align-items:center;flex-wrap:wrap}}button,input{{font:inherit;border:1px solid var(--line);background:white;color:var(--ink);border-radius:3px;padding:.42rem .65rem}}button{{cursor:pointer}}button.active{{background:var(--ink);border-color:var(--ink);color:white}}button:disabled{{opacity:.45;cursor:default}}input{{min-width:230px;margin-left:auto}}.counts{{padding:.5rem 1.2rem;color:var(--muted);font-size:12px;border-bottom:1px solid var(--line)}}.breadcrumb{{display:flex;gap:.25rem;align-items:center;flex-wrap:wrap;padding:.5rem 1.2rem;border-bottom:1px solid var(--line);min-height:39px}}.breadcrumb button{{border:0;padding:.15rem .3rem;color:var(--blue)}}.breadcrumb span{{color:var(--muted)}}.detail{{padding:.55rem 1.2rem;background:var(--wash);border-bottom:1px solid var(--line);min-height:38px}}.detail strong{{font-weight:600}}.view{{display:none;padding:1rem}}.view.active{{display:block}}.caption{{max-width:900px;margin:0 auto .8rem;color:var(--muted);font-size:12px;text-align:center}}.canvas{{overflow:auto;max-height:900px}}svg{{display:block;margin:auto;min-width:760px}}svg text{{font-size:10px;fill:var(--ink);pointer-events:none}}.rank{{font-size:10px;fill:var(--muted);letter-spacing:.06em}}.guide{{stroke:#E7ECEF;stroke-width:1}}.edge{{fill:none;stroke:#9AAAB3;stroke-width:1}}.node{{cursor:pointer}}.node:hover{{stroke:var(--red);stroke-width:2}}.selected{{stroke:var(--red)!important;stroke-width:3!important}}.match{{stroke:#D38B2C!important;stroke-width:3!important}}.leaf-label{{font-size:10.5px}}.internal-label{{font-size:10px;fill:#42545E;paint-order:stroke;stroke:#fff;stroke-width:3px;stroke-linejoin:round}}.ring{{fill:none;stroke:#E3E9EC;stroke-width:1;stroke-dasharray:2 3}}@media(max-width:650px){{input{{min-width:100%;margin-left:0}}.view{{padding:.5rem}}}}
</style></head><body><header><h1>AntraDrishti taxonomy dendrograms <span class="meta">{named_tips}/{len(tips)} ASVs classified</span></h1><div class="controls"><button class="tab active" data-view="dendrogram">Rectangular dendrogram</button><button class="tab" data-view="circular">Circular dendrogram</button><button class="tab" data-view="krona">Krona view</button><button id="back">Back</button><button id="root">Root</button><button id="focus" disabled>Focus selected</button><input id="search" type="search" placeholder="Search any taxonomic rank"></div></header><div class="counts">{html.escape(count_text)}</div><nav id="breadcrumb" class="breadcrumb" aria-label="Taxonomic lineage"></nav><div id="detail" class="detail">Select a node to inspect it. Use “Focus selected” to isolate an internal lineage.</div>
<section id="dendrogram" class="view active"><p class="caption">True rank-aligned dendrogram. Columns progress from domain to species; terminal labels show the most specific supported assignment.</p><div class="canvas"><svg id="rectSvg" viewBox="0 0 1400 800" role="img" aria-label="Rectangular taxonomy dendrogram"></svg></div></section>
<section id="circular" class="view"><p class="caption">Balanced circular dendrogram. Radius encodes taxonomic rank; terminal labels are evenly spaced to prevent branch distortion.</p><div class="canvas"><svg id="circleSvg" viewBox="0 0 1100 1100" width="1100" height="1100" role="img" aria-label="Circular taxonomy dendrogram"></svg></div></section>
<section id="krona" class="view"><p class="caption">Abundance-weighted taxonomic composition. Click a sector, then use “Focus selected” to zoom into that lineage.</p><div class="canvas"><svg id="kronaSvg" viewBox="0 0 900 900" width="900" height="900" role="img" aria-label="Krona-style taxonomy sunburst"></svg></div></section>
<script>
const tree={data_json};const ranks=['root','domain','phylum','class','order','family','genus','species'];const palette=['#326891','#D07C40','#3B806C','#A84D63','#6C5A9A','#A88732','#477D90'];let focus=tree,selected=null,query='';
function assign(n,p=null,path='Microbiome'){{n.parent=p;n.path=path;n.children.forEach(c=>assign(c,n,path+' / '+c.name));}}assign(tree);
function nodes(root){{const a=[];(function w(n,d){{n.depth=d;a.push(n);n.children.forEach(c=>w(c,d+1));}})(root,0);return a;}}function leaves(root){{return nodes(root).filter(n=>!n.children.length);}}
function color(n){{let p=n;while(p&&p.rank!=='phylum')p=p.parent;const s=p?p.name:'root';let h=0;for(const c of s)h=(h*31+c.charCodeAt(0))>>>0;return palette[h%palette.length];}}
function fmt(v){{return v>=1000?(v/1000).toFixed(1)+'k':Math.round(v).toString();}}function el(name,attrs={{}}){{const e=document.createElementNS('http://www.w3.org/2000/svg',name);Object.entries(attrs).forEach(([k,v])=>e.setAttribute(k,v));return e;}}
function detail(n){{const d=document.getElementById('detail');d.textContent='';const b=document.createElement('strong');b.textContent=n.name;d.appendChild(b);d.append(' · '+n.rank+' · '+fmt(n.weight)+' reads · '+n.features+' ASVs');}}
function hit(n){{return query&&n.path.toLowerCase().includes(query);}}function bind(mark,n){{mark.classList.add('node');if(n===selected)mark.classList.add('selected');if(hit(n))mark.classList.add('match');mark.addEventListener('mouseenter',()=>detail(n));mark.addEventListener('click',()=>{{selected=n;detail(n);document.getElementById('focus').disabled=!n.children.length;renderAll();}});const t=el('title');t.textContent=n.path+' · '+fmt(n.weight)+' reads · '+n.features+' ASVs';mark.appendChild(t);}}
function breadcrumb(){{const nav=document.getElementById('breadcrumb');nav.textContent='';const a=[];for(let n=focus;n;n=n.parent)a.unshift(n);a.forEach((n,i)=>{{if(i){{const s=document.createElement('span');s.textContent='›';nav.appendChild(s);}}const b=document.createElement('button');b.textContent=n.name;b.onclick=()=>{{focus=n;selected=null;renderAll();}};nav.appendChild(b);}});}}
function treeLayout(root){{const ns=nodes(root),ls=leaves(root),gap=24,top=42;ls.forEach((n,i)=>n.y=top+i*gap);[...ns].reverse().forEach(n=>{{if(n.children.length)n.y=n.children.reduce((s,c)=>s+c.y,0)/n.children.length;}});ns.forEach(n=>n.x=95+n.depth*165);return{{ns,ls,height:Math.max(620,top*2+Math.max(1,ls.length-1)*gap)}};}}
function short(s,n=22){{return s.length>n?s.slice(0,n-1)+'…':s;}}
function renderRect(){{const svg=document.getElementById('rectSvg');svg.textContent='';const L=treeLayout(focus),W=1400;svg.setAttribute('viewBox',`0 0 ${{W}} ${{L.height}}`);ranks.slice(ranks.indexOf(focus.rank)+1).forEach((rank,i)=>{{const x=95+(i+1)*165;svg.appendChild(el('line',{{x1:x,y1:28,x2:x,y2:L.height-20,class:'guide'}}));const t=el('text',{{x,y:18,'text-anchor':'middle',class:'rank'}});t.textContent=rank.toUpperCase();svg.appendChild(t);}});L.ns.filter(n=>n!==focus).forEach(n=>{{const p=n.parent;svg.appendChild(el('path',{{d:`M${{p.x}},${{p.y}} V${{n.y}} H${{n.x}}`,class:'edge'}}));}});L.ns.forEach(n=>{{const c=el('circle',{{cx:n.x,cy:n.y,r:n===focus?5:3.2,fill:n===focus?'#182831':color(n)}});bind(c,n);svg.appendChild(c);if(n!==focus){{/* internal labels sit above their outgoing edge so the line never strikes through them */const t=el('text',{{x:n.x+6,y:n.children.length?n.y-5:n.y+3,class:n.children.length?'internal-label':'leaf-label'}});t.textContent=short(n.name,n.children.length?19:28);svg.appendChild(t);}}}});}}
function angleMean(children){{return children.reduce((s,c)=>s+c.angle,0)/children.length;}}function radialLayout(root){{const ns=nodes(root),ls=leaves(root);ls.forEach((n,i)=>n.angle=-Math.PI/2+2*Math.PI*i/Math.max(ls.length,1));[...ns].reverse().forEach(n=>{{if(n.children.length)n.angle=angleMean(n.children);}});ns.forEach(n=>n.radius=n.depth*(390/Math.max(1,Math.max(...ns.map(x=>x.depth)))));return{{ns,ls}};}}function point(r,a){{return[550+Math.cos(a)*r,550+Math.sin(a)*r];}}
function renderCircular(){{const svg=document.getElementById('circleSvg');svg.textContent='';const L=radialLayout(focus),maxD=Math.max(...L.ns.map(n=>n.depth),1);for(let d=1;d<=maxD;d++){{const r=d*390/maxD;svg.appendChild(el('circle',{{cx:550,cy:550,r,class:'ring'}}));const t=el('text',{{x:550,y:550-r-5,'text-anchor':'middle',class:'rank'}});t.textContent=(ranks[ranks.indexOf(focus.rank)+d]||'').toUpperCase();svg.appendChild(t);}}L.ns.filter(n=>n!==focus).forEach(n=>{{const p=n.parent,A=point(p.radius,p.angle),B=point((p.radius+n.radius)/2,p.angle),C=point((p.radius+n.radius)/2,n.angle),D=point(n.radius,n.angle);svg.appendChild(el('path',{{d:`M${{A}} C${{B}} ${{C}} ${{D}}`,class:'edge'}}));}});L.ns.forEach(n=>{{const [x,y]=point(n.radius,n.angle);const c=el('circle',{{cx:x,cy:y,r:n===focus?5:2.8,fill:n===focus?'#182831':color(n)}});bind(c,n);svg.appendChild(c);if(!n.children.length){{const flip=Math.cos(n.angle)<0,rot=n.angle*180/Math.PI+(flip?180:0),t=el('text',{{x:x+(flip?-7:7),y:y+3,'text-anchor':flip?'end':'start',transform:`rotate(${{rot}} ${{x}} ${{y}})`,class:'leaf-label'}});t.textContent=short(n.name,26);svg.appendChild(t);}}}});}}
function partition(n,a0,a1){{n.a0=a0;n.a1=a1;let c=a0;n.children.forEach(x=>{{const span=(a1-a0)*x.weight/n.weight;partition(x,c,c+span);c+=span;}});}}function arc(r0,r1,a0,a1){{if(a1-a0>Math.PI*2-.0001)a1=a0+Math.PI*2-.0001;const p=(r,a)=>[450+Math.cos(a)*r,450+Math.sin(a)*r],A=p(r1,a0),B=p(r1,a1),C=p(r0,a1),D=p(r0,a0),large=a1-a0>Math.PI?1:0;return`M${{A}} A${{r1}},${{r1}} 0 ${{large}} 1 ${{B}} L${{C}} A${{r0}},${{r0}} 0 ${{large}} 0 ${{D}} Z`;}}
function renderKrona(){{const svg=document.getElementById('kronaSvg');svg.textContent='';const ns=nodes(focus),maxD=Math.max(...ns.map(n=>n.depth),1),ring=370/maxD;partition(focus,-Math.PI/2,Math.PI*1.5);ns.filter(n=>n!==focus).forEach(n=>{{const p=el('path',{{d:arc(35+(n.depth-1)*ring,30+n.depth*ring,n.a0,n.a1),fill:color(n),'fill-opacity':Math.max(.4,.9-n.depth*.06),stroke:'#fff','stroke-width':.8}});bind(p,n);svg.appendChild(p);if((n.a1-n.a0)*(30+n.depth*ring)>80&&n.depth<5){{const a=(n.a0+n.a1)/2,r=33+(n.depth-.5)*ring,[x,y]=[450+Math.cos(a)*r,450+Math.sin(a)*r],t=el('text',{{x,y,'text-anchor':'middle',transform:`rotate(${{a*180/Math.PI+90}} ${{x}} ${{y}})`}});t.textContent=short(n.name,18);svg.appendChild(t);}}}});const c=el('circle',{{cx:450,cy:450,r:30,fill:'#182831'}});bind(c,focus);svg.appendChild(c);}}
function renderAll(){{breadcrumb();renderRect();renderCircular();renderKrona();detail(selected||focus);document.getElementById('back').disabled=!focus.parent;}}renderAll();
document.querySelectorAll('.tab').forEach(b=>b.onclick=()=>{{document.querySelectorAll('.tab').forEach(x=>x.classList.toggle('active',x===b));document.querySelectorAll('.view').forEach(v=>v.classList.toggle('active',v.id===b.dataset.view));}});document.getElementById('root').onclick=()=>{{focus=tree;selected=null;renderAll();}};document.getElementById('back').onclick=()=>{{if(focus.parent){{focus=focus.parent;selected=null;renderAll();}}}};document.getElementById('focus').onclick=()=>{{if(selected&&selected.children.length){{focus=selected;selected=null;document.getElementById('focus').disabled=true;renderAll();}}}};document.getElementById('search').oninput=e=>{{query=e.target.value.trim().toLowerCase();renderAll();}};
</script></body></html>"""
    output.parent.mkdir(parents=True, exist_ok=True); output.write_text(document, encoding="utf-8")
    result = {"tips": len(tips), "named_tips": named_tips, "rank_counts": counts, "viewer": output.name, "formats": ["rectangular_dendrogram", "circular_dendrogram", "krona_sunburst"]}
    if summary:
        summary.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--newick", type=Path, required=True); parser.add_argument("--taxonomy", type=Path, required=True); parser.add_argument("--feature-table", type=Path, required=True); parser.add_argument("--output", type=Path, required=True); parser.add_argument("--summary", type=Path)
    args = parser.parse_args(); print(json.dumps(render(args.newick, args.output, args.summary, args.taxonomy, args.feature_table), indent=2)); return 0


if __name__ == "__main__": raise SystemExit(main())
