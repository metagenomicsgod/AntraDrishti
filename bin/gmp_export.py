#!/usr/bin/env python3
"""Download helpers shared by AntraDrishti HTML views.

``write_xlsx`` writes a plain Excel workbook with the standard library only, so
pipeline containers need no spreadsheet package. ``EXPORT_SCRIPT`` and
``EXPORT_CSS`` add download buttons in the browser:

* every ``<svg data-export-name="...">`` gets SVG, PNG, JPEG, TIFF and PDF
  buttons (images are rendered at 3x the drawn size, about 300 dpi);
* every ``<table data-export-name="...">`` gets a CSV button (UTF-8 with BOM,
  so Excel opens it with the right characters);
* any ``[data-print-page]`` button prints the page, which browsers can save as
  PDF.

Everything runs in the page, so the buttons also work inside the portable
single-file report.
"""

from __future__ import annotations

import math
import re
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

_ILLEGAL_XML = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
_FIXED_TIME = (1980, 1, 1, 0, 0, 0)  # reproducible archives


def _column(index: int) -> str:
    name = ""
    index += 1
    while index:
        index, remainder = divmod(index - 1, 26)
        name = chr(65 + remainder) + name
    return name


def _sheet_name(name: str, used: set[str]) -> str:
    base = re.sub(r"[\[\]:*?/\\]", " ", str(name)).strip()[:31] or "Sheet"
    candidate, counter = base, 2
    while candidate.lower() in used:
        suffix = f" {counter}"
        candidate = base[: 31 - len(suffix)] + suffix
        counter += 1
    used.add(candidate.lower())
    return candidate


def _cell(reference: str, value: object, style: int) -> str:
    style_attr = f' s="{style}"' if style else ""
    if value is None or value == "":
        return ""
    if isinstance(value, bool):
        value = "yes" if value else "no"
    if isinstance(value, (int, float)) and math.isfinite(float(value)):
        return f'<c r="{reference}"{style_attr}><v>{value!r}</v></c>' if isinstance(value, float) else f'<c r="{reference}"{style_attr}><v>{value}</v></c>'
    text = escape(_ILLEGAL_XML.sub("", str(value)))[:32767]
    return f'<c r="{reference}"{style_attr} t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'


def _worksheet(rows: list[list[object]], header_rows: int) -> str:
    widths: dict[int, int] = {}
    body = []
    for row_index, row in enumerate(rows):
        style = 1 if row_index < header_rows else 0
        cells = []
        for column_index, value in enumerate(row):
            cells.append(_cell(f"{_column(column_index)}{row_index + 1}", value, style))
            shown = len(f"{value:.4g}") if isinstance(value, float) else len(str(value if value is not None else ""))
            widths[column_index] = max(widths.get(column_index, 0), min(shown, 60))
        body.append(f'<row r="{row_index + 1}">{"".join(cells)}</row>')
    cols = "".join(f'<col min="{i + 1}" max="{i + 1}" width="{max(8, w + 2)}" customWidth="1"/>' for i, w in sorted(widths.items()))
    pane = (f'<sheetViews><sheetView workbookViewId="0"><pane ySplit="{header_rows}" xSplit="1" topLeftCell="B{header_rows + 1}" '
            'activePane="bottomRight" state="frozen"/></sheetView></sheetViews>') if header_rows and len(rows) > header_rows else ""
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            f'{pane}{f"<cols>{cols}</cols>" if cols else ""}<sheetData>{"".join(body)}</sheetData></worksheet>')


def write_xlsx(path: Path, sheets: list[dict]) -> Path:
    """Write sheets ({"name", "rows", "header_rows"}) to an .xlsx workbook."""
    if not sheets:
        raise ValueError("a workbook needs at least one sheet")
    used: set[str] = set()
    names = [_sheet_name(sheet["name"], used) for sheet in sheets]
    content_types = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                     '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                     '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                     '<Default Extension="xml" ContentType="application/xml"/>'
                     '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                     '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                     + "".join(f'<Override PartName="/xl/worksheets/sheet{i + 1}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(len(sheets)))
                     + '</Types>')
    root_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
                 '</Relationships>')
    workbook = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                + "".join(f'<sheet name="{escape(name, {chr(34): "&quot;"})}" sheetId="{i + 1}" r:id="rId{i + 1}"/>' for i, name in enumerate(names))
                + '</sheets></workbook>')
    workbook_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                     '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                     + "".join(f'<Relationship Id="rId{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i + 1}.xml"/>' for i in range(len(sheets)))
                     + f'<Relationship Id="rId{len(sheets) + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
                     + '</Relationships>')
    styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
              '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
              '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
              '<fill><patternFill patternType="solid"><fgColor rgb="FFE8F0ED"/><bgColor indexed="64"/></patternFill></fill></fills>'
              '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
              '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
              '<cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
              '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"/></cellXfs>'
              '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
    parts = {"[Content_Types].xml": content_types, "_rels/.rels": root_rels, "xl/workbook.xml": workbook,
             "xl/_rels/workbook.xml.rels": workbook_rels, "xl/styles.xml": styles}
    for index, sheet in enumerate(sheets):
        parts[f"xl/worksheets/sheet{index + 1}.xml"] = _worksheet(sheet["rows"], int(sheet.get("header_rows", 1)))
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, text in parts.items():
            info = zipfile.ZipInfo(name, date_time=_FIXED_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, text.encode("utf-8"))
    return path


EXPORT_CSS = """
.exportbar{display:flex;flex-wrap:wrap;align-items:center;gap:.3rem;margin:.35rem 0;font-size:.76rem;color:#5d6b66}
.exportbar span{font-weight:600;margin-right:.15rem}
.exportbar button,.page-tools button,.page-tools a{font:inherit;font-size:.76rem;padding:.18rem .55rem;border:1px solid #cfd9d5;border-radius:5px;background:#fff;color:#17231f;cursor:pointer;text-decoration:none}
.exportbar button:hover,.page-tools button:hover,.page-tools a:hover{border-color:#0d5b48;color:#0d5b48}
.page-tools{display:flex;flex-wrap:wrap;align-items:center;gap:.4rem;font-size:.8rem;color:#5d6b66}
.page-tools strong{margin-right:.2rem}
@media print{.exportbar,.page-tools,nav{display:none!important}.table-wrap{overflow:visible!important}section{break-inside:auto}svg{max-width:100%!important}}
"""

EXPORT_SCRIPT = r"""
(function(){
const NS='http://www.w3.org/2000/svg';
const PROPS=['fill','fill-opacity','stroke','stroke-width','stroke-dasharray','stroke-opacity','opacity','font-family','font-size','font-style','font-weight','text-anchor','dominant-baseline','visibility'];
function slug(text){return 'antradrishti-'+String(text||'figure').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'').slice(0,80)}
function box(svg){const v=svg.viewBox&&svg.viewBox.baseVal;if(v&&v.width&&v.height)return{x:v.x,y:v.y,w:v.width,h:v.height};const r=svg.getBoundingClientRect();return{x:0,y:0,w:r.width||800,h:r.height||600}}
function serialize(svg,scale){const clone=svg.cloneNode(true),from=[svg,...svg.querySelectorAll('*')],to=[clone,...clone.querySelectorAll('*')];from.forEach((node,i)=>{const style=getComputedStyle(node);PROPS.forEach(p=>{const v=style.getPropertyValue(p);if(v)to[i].style.setProperty(p,v)})});const b=box(svg);clone.style.maxWidth='none';clone.style.width='';clone.style.height='';clone.setAttribute('xmlns',NS);clone.setAttribute('viewBox',b.x+' '+b.y+' '+b.w+' '+b.h);clone.setAttribute('width',Math.round(b.w*scale));clone.setAttribute('height',Math.round(b.h*scale));const bg=document.createElementNS(NS,'rect');bg.setAttribute('x',b.x);bg.setAttribute('y',b.y);bg.setAttribute('width',b.w);bg.setAttribute('height',b.h);bg.setAttribute('fill','#ffffff');clone.insertBefore(bg,clone.firstChild);return new XMLSerializer().serializeToString(clone)}
function save(blob,name){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1500)}
async function raster(svg){const b=box(svg),scale=Math.max(1,Math.min(3,9000/Math.max(b.w,b.h))),url=URL.createObjectURL(new Blob([serialize(svg,scale)],{type:'image/svg+xml;charset=utf-8'})),image=new Image();await new Promise((ok,fail)=>{image.onload=ok;image.onerror=fail;image.src=url});const canvas=document.createElement('canvas');canvas.width=Math.round(b.w*scale);canvas.height=Math.round(b.h*scale);const ctx=canvas.getContext('2d');ctx.fillStyle='#fff';ctx.fillRect(0,0,canvas.width,canvas.height);ctx.drawImage(image,0,0,canvas.width,canvas.height);URL.revokeObjectURL(url);return canvas}
function toBlob(canvas,type,quality){return new Promise((ok,fail)=>canvas.toBlob(b=>b?ok(b):fail(new Error('Image conversion failed')),type,quality))}
function tiff(canvas){const w=canvas.width,h=canvas.height,rgba=canvas.getContext('2d').getImageData(0,0,w,h).data,entries=12,ifd=8,ifdSize=2+entries*12+4,bits=ifd+ifdSize,xres=bits+6,yres=xres+8,pixels=yres+8,count=w*h*3,buffer=new ArrayBuffer(pixels+count),v=new DataView(buffer);v.setUint16(0,0x4949,true);v.setUint16(2,42,true);v.setUint32(4,ifd,true);v.setUint16(ifd,entries,true);let o=ifd+2;const entry=(tag,type,n,value,short)=>{v.setUint16(o,tag,true);v.setUint16(o+2,type,true);v.setUint32(o+4,n,true);if(short)v.setUint16(o+8,value,true);else v.setUint32(o+8,value,true);o+=12};entry(256,4,1,w);entry(257,4,1,h);entry(258,3,3,bits);entry(259,3,1,1,true);entry(262,3,1,2,true);entry(273,4,1,pixels);entry(277,3,1,3,true);entry(278,4,1,h);entry(279,4,1,count);entry(282,5,1,xres);entry(283,5,1,yres);entry(296,3,1,2,true);v.setUint32(o,0,true);v.setUint16(bits,8,true);v.setUint16(bits+2,8,true);v.setUint16(bits+4,8,true);v.setUint32(xres,300,true);v.setUint32(xres+4,1,true);v.setUint32(yres,300,true);v.setUint32(yres+4,1,true);const rgb=new Uint8Array(buffer,pixels,count);for(let i=0,j=0;i<rgba.length;i+=4){rgb[j++]=rgba[i];rgb[j++]=rgba[i+1];rgb[j++]=rgba[i+2]}return new Blob([buffer],{type:'image/tiff'})}
function bytes(text){const out=new Uint8Array(text.length);for(let i=0;i<text.length;i++)out[i]=text.charCodeAt(i)&255;return out}
async function pdf(canvas){const jpeg=new Uint8Array(await(await toBlob(canvas,'image/jpeg',.95)).arrayBuffer()),parts=[],offsets=[0];let length=0;const add=x=>{const b=typeof x==='string'?bytes(x):x;parts.push(b);length+=b.length},object=(n,body)=>{offsets[n]=length;add(n+' 0 obj\n'+body+'\nendobj\n')};const landscape=canvas.width>=canvas.height,pw=landscape?842:595,ph=landscape?595:842,scale=Math.min((pw-48)/canvas.width,(ph-48)/canvas.height),dw=canvas.width*scale,dh=canvas.height*scale,x=(pw-dw)/2,y=(ph-dh)/2,content='q '+dw.toFixed(2)+' 0 0 '+dh.toFixed(2)+' '+x.toFixed(2)+' '+y.toFixed(2)+' cm /Im0 Do Q';add('%PDF-1.4\n');object(1,'<< /Type /Catalog /Pages 2 0 R >>');object(2,'<< /Type /Pages /Kids [3 0 R] /Count 1 >>');object(3,'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 '+pw+' '+ph+'] /Resources << /XObject << /Im0 4 0 R >> >> /Contents 5 0 R >>');offsets[4]=length;add('4 0 obj\n<< /Type /XObject /Subtype /Image /Width '+canvas.width+' /Height '+canvas.height+' /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode /Length '+jpeg.length+' >>\nstream\n');add(jpeg);add('\nendstream\nendobj\n');object(5,'<< /Length '+content.length+' >>\nstream\n'+content+'\nendstream');const xref=length;add('xref\n0 6\n0000000000 65535 f \n');for(let i=1;i<=5;i++)add(String(offsets[i]).padStart(10,'0')+' 00000 n \n');add('trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n'+xref+'\n%%EOF');const total=parts.reduce((n,p)=>n+p.length,0),out=new Uint8Array(total);let at=0;parts.forEach(p=>{out.set(p,at);at+=p.length});return new Blob([out],{type:'application/pdf'})}
async function exportFigure(svg,format,button){const name=slug(svg.dataset.exportName),label=button.textContent;button.disabled=true;button.textContent='Preparing…';try{if(format==='svg')save(new Blob([serialize(svg,1)],{type:'image/svg+xml;charset=utf-8'}),name+'.svg');else{const canvas=await raster(svg);if(format==='png')save(await toBlob(canvas,'image/png'),name+'.png');else if(format==='jpeg')save(await toBlob(canvas,'image/jpeg',.95),name+'.jpg');else if(format==='tiff')save(tiff(canvas),name+'.tiff');else save(await pdf(canvas),name+'.pdf')}}catch(error){console.error(error);alert('Could not export this figure: '+error.message)}finally{button.disabled=false;button.textContent=label}}
function cellText(cell){let main='';const extra=[];cell.childNodes.forEach(node=>{if(node.nodeType===1&&node.tagName==='SMALL')extra.push(node.textContent.trim());else main+=node.textContent});main=main.replace(/\s+/g,' ').trim();return extra.length?(main?main+' ':'')+'('+extra.join('; ')+')':main}
function csv(table){const rows=[...table.rows].map(row=>[...row.cells].flatMap(cell=>{const text=cellText(cell),span=Math.max(1,cell.colSpan||1);return[text,...Array(span-1).fill('')]}));return '﻿'+rows.map(row=>row.map(v=>/[",\r\n]/.test(v)?'"'+v.replace(/"/g,'""')+'"':v).join(',')).join('\r\n')}
function bar(label){const div=document.createElement('div');div.className='exportbar';div.innerHTML='<span>'+label+'</span>';return div}
function button(text,handler){const b=document.createElement('button');b.type='button';b.textContent=text;b.addEventListener('click',()=>handler(b));return b}
document.querySelectorAll('svg[data-export-name]').forEach(svg=>{const tools=bar('Download figure');['SVG','PNG','JPEG','TIFF','PDF'].forEach(f=>tools.append(button(f,b=>exportFigure(svg,f.toLowerCase(),b))));const anchor=svg.closest('.plot,.figure')||svg;anchor.parentNode.insertBefore(tools,anchor)});
document.querySelectorAll('table[data-export-name]').forEach(table=>{const tools=bar('Download table');tools.append(button('CSV (opens in Excel)',()=>save(new Blob([csv(table)],{type:'text/csv;charset=utf-8'}),slug(table.dataset.exportName)+'.csv')));const anchor=table.closest('.table-wrap')||table;anchor.parentNode.insertBefore(tools,anchor)});
document.querySelectorAll('[data-print-page]').forEach(b=>b.addEventListener('click',()=>window.print()));
})();
"""
