import json, re, sys
from pathlib import Path
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt

import csv

source = Path(sys.argv[1])
output = source
with (source / "Physaria_geo_all_loci_summary.csv").open(newline="") as stream:
    summary = list(csv.DictReader(stream))
if [int(row["K"]) for row in summary] != list(range(2, 7)):
    raise ValueError("Expected results for K=2 through 6")
headings = [row["Population_groups"] for row in summary]
arp = (source / summary[0]["Run_folder"] / "pg18.arp").read_text()
sizes = re.findall(r"(?m)^SampleSize=(\d+)$", arp)
individuals = sum(map(int, sizes))
labels = ["Among groups", "Among populations within groups",
          "Among individuals within populations", "Within individuals", "Total"]
indices = ["FCT", "FSC", "FIS", "FIT"]
header = ["Source of variation", "df", "SS", "MS", "Est. Var. (%)", "F-statistic"]
title = "Hierarchical AMOVA of SAMOVA 2.0 groups"
subtitle = f"Physaria globosa · {individuals} individuals, {len(sizes)} populations, 18 microsatellite loci"
notes = [
    "df = degrees of freedom. SS = sum of squares. MS = mean square, calculated as SS divided by df. Est. Var. (%) = estimated variance component and its percentage of total variance.",
    "FCT measures differentiation among groups and FSC measures differentiation among populations within groups. FIS and FIT measure heterozygosity deficits relative to the population and the total sample, respectively. FIT is the overall fixation index.",
]
blocks = []
for k, heading in enumerate(headings, 2):
    report = (source / f"Physaria_K{k:02d}_geo_all_loci" /
              "SAMOVA2_finaltruct_geo.res/SAMOVA2_finaltruct_geo.htm").read_text()
    rows = []
    for label, index, match in zip(labels, indices, re.findall(
        r"(?m)^\s*(?:groups|populations|individuals)\s+(\d+)\s+(-?[\d.]+)\s+(-?[\d.]+) V[a-d]\s+(-?[\d.]+)", report
    ), strict=False):
        df, ss, variance, percent = match
        f = float(re.search(rf"(?m)^\s+{index}\s*:\s+(-?[\d.]+)", report)[1])
        rows.append([label, int(df), float(ss), float(variance), float(percent), index, f])
    assert len(rows) == 4 and sum(r[1] for r in rows) == 2 * individuals - 1
    df, ss, variance = re.search(r"(?m)^ Total\s+(\d+)\s+(-?[\d.]+)\s+(-?[\d.]+)", report).groups()
    rows.append(["Total", int(df), float(ss), float(variance), 100, "", None])
    blocks.append([f"K = {k} groups {heading}", rows])
(output / "data.json").write_text(json.dumps(
    dict(title=title, subtitle=subtitle, notes=notes, header=header, blocks=blocks)
), encoding="utf-8")

doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(11)
doc.styles["Title"].font.name = "Times New Roman"
doc.styles["Title"].font.size = Pt(18)
doc.styles["Title"].font.color.rgb = __import__("docx").shared.RGBColor(0, 0, 0)
for border in doc.styles["Title"].element.xpath("./w:pPr/w:pBdr"):
    border.getparent().remove(border)
doc.sections[0].left_margin = Inches(1)
doc.sections[0].right_margin = Inches(1)
t = doc.add_paragraph(style="Title")
t.add_run(title).font.name = "Times New Roman"
p = doc.add_paragraph()
p.add_run("Physaria globosa").italic = True
p.add_run(subtitle.removeprefix("Physaria globosa"))

def cell_text(cell, text, bold=False, numeric=False):
    p = cell.paragraphs[0]
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    p.paragraph_format.line_spacing = 1.0
    if numeric:
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = p.add_run(text)
    r.bold = bold
    r.font.size = Pt(10)
    return p

def shade(cell, fill):
    element = OxmlElement("w:shd")
    element.set(qn("w:fill"), fill)
    cell._tc.get_or_add_tcPr().append(element)

for page, page_blocks in enumerate((blocks[:3], blocks[3:])):
    if page:
        doc.add_page_break()
    table = doc.add_table(rows=1, cols=6)
    table.autofit = False
    widths = [2.14, .43, .75, .69, 1.38, 1.11]
    table_width = table._tbl.tblPr.find(qn("w:tblW"))
    table_width.set(qn("w:type"), "dxa")
    table_width.set(qn("w:w"), str(round(sum(widths) * 1440)))
    for column, width in zip(table.columns, widths):
        column.width = Inches(width)
    for cell, label, width in zip(table.rows[0].cells, header, widths):
        cell.width = Inches(width)
        cell_text(cell, label, bold=True)
        shade(cell, "DEE4E8")
    table.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
    for heading, rows in page_blocks:
        group = table.add_row().cells
        for cell, width in zip(group, widths):
            cell.width = Inches(width)
        band = group[0].merge(group[-1])
        shade(band, "EEF1F3")
        cell_text(band, heading, bold=True).paragraph_format.keep_with_next = True
        for label, df, ss, var, pct, index, f in rows:
            cells = table.add_row().cells
            values = [label, str(df), f"{ss:.3f}", "—" if f is None else f"{ss/df:.3f}",
                      f"{var:.5f} ({pct:.2f}%)" if f is not None else f"{var:.5f} (100%)", ""]
            for i, (cell, width, value) in enumerate(zip(cells, widths, values)):
                cell.width = Inches(width)
                p = cell_text(cell, value, bold=f is None, numeric=1 <= i <= 4)
                if i == 5 and f is not None:
                    p.add_run("F").italic = True
                    p.add_run(index[1:]).font.subscript = True
                    p.add_run(f" = {f:.5f}")
            table.rows[-1]._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
for note in notes:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(5)
    p.paragraph_format.space_after = Pt(0)
    p.add_run(note).font.size = Pt(10)
doc.save(output / "Physaria_SAMOVA_AMOVA.docx")
