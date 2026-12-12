"""Study-group bands for per-sample charts.

Every chart with one column per sample orders the samples group by group and draws, under (or
above) the columns, ONE bar per group spanning all of its samples, in the group's colour, with the
group name and sample count written on it. The group order and colours are the same as in the
study-group summary (gmp_group_summary.Groups), so a group looks the same everywhere in a report.
"""

from __future__ import annotations

import html
from pathlib import Path

NO_GROUP = "No group"
NO_GROUP_COLOR = "#9c9c9c"


def load_groups(metadata: Path | None, column: str, order: str | list[str] | None = None):
    """Study groups from the metadata sheet, or None when there is no usable group column."""
    if not metadata or not Path(metadata).is_file():
        return None
    from gmp_group_summary import Groups
    wanted = [item for item in (order.split(",") if isinstance(order, str) else (order or [])) if item.strip()]
    try:
        groups = Groups(Path(metadata), column, wanted or None)
    except ValueError:
        return None
    return groups if groups.order else None


def sample_grouping(samples: list[str], groups) -> dict | None:
    """Sample order (group by group), each sample's group, the groups present and their colours."""
    if groups is None:
        return None
    from gmp_group_summary import clean_library, natural_key
    labels = [groups.of(sample) for sample in samples]
    if not any(labels):
        return None
    rank = {group: index for index, group in enumerate(groups.order)}
    order = sorted(range(len(samples)), key=lambda i: (rank.get(labels[i], len(rank)), natural_key(clean_library(samples[i]))))
    present = [g for g in groups.order if g in labels] + ([NO_GROUP] if not all(labels) else [])
    return {
        "column": groups.column,
        "order": order,
        "groups": [label or NO_GROUP for label in labels],
        "group_order": present,
        "colors": {g: (groups.color(g) if g != NO_GROUP else NO_GROUP_COLOR) for g in present},
    }


def runs(ordered_groups: list[str]) -> list[tuple[str, int, int]]:
    """Contiguous (group, first index, last index) runs along the ordered columns."""
    result: list[tuple[str, int, int]] = []
    for index, group in enumerate(ordered_groups):
        if result and result[-1][0] == group:
            result[-1] = (group, result[-1][1], index)
        else:
            result.append((group, index, index))
    return result


def svg_bands(spans: list[tuple[str, float, float]], colors: dict[str, str], y: float, height: float = 16,
              counts: dict[str, int] | None = None) -> str:
    """One labelled bar per group. spans: (group, x_left, x_right) in SVG units."""
    parts = []
    for group, x0, x1 in spans:
        width = max(x1 - x0, 1.0)
        n = (counts or {}).get(group)
        text = f"{group} (n={n})" if n else group
        # Roughly 6 px per character at 10.5 px bold; shorten instead of overflowing the band.
        room = int((width - 4) / 6.0)
        shown = text if len(text) <= room else (group if len(group) <= room else group[:max(room - 1, 1)] + "…")
        parts.append(
            f'<g class="group-band"><rect x="{x0:.1f}" y="{y:.1f}" width="{width:.1f}" height="{height}" rx="3" '
            f'fill="{colors.get(group, NO_GROUP_COLOR)}"><title>{html.escape(text)}</title></rect>'
            + (f'<text x="{x0 + width / 2:.1f}" y="{y + height / 2 + 3.8:.1f}" text-anchor="middle" '
               f'style="fill:#fff;font-weight:700;font-size:10.5px">{html.escape(shown)}</text>' if room >= 2 else "")
            + "</g>")
    return "".join(parts)


# Same drawing for pages that build their charts in the browser. Call
# groupBands(svg, el, [[group, xLeft, xRight], ...], colors, y, counts).
JS_BANDS = (
    "function groupBands(svg,el,spans,colors,y,counts){spans.forEach(([g,x0,x1])=>{const w=Math.max(x1-x0,1),"
    "n=counts&&counts[g],t=n?g+' (n='+n+')':g,room=Math.floor((w-4)/6),s=t.length<=room?t:(g.length<=room?g:"
    "g.slice(0,Math.max(room-1,1))+'…'),r=el('rect',{x:x0,y,width:w,height:16,rx:3,fill:colors[g]||'#9c9c9c'});"
    "r.append(el('title',{},t));svg.append(r);if(room>=2){const tx=el('text',{x:x0+w/2,y:y+11.8,'text-anchor':'middle',"
    "style:'fill:#fff;font-weight:700;font-size:10.5px'});tx.textContent=s;svg.append(tx)}})}"
    "function groupRuns(gs){const r=[];gs.forEach((g,i)=>{if(r.length&&r[r.length-1][0]===g)r[r.length-1][2]=i;"
    "else r.push([g,i,i])});return r}"
)
