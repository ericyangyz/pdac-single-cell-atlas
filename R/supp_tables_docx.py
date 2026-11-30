# GOAL: Supplementary Tables 1-3 as real Word tables in one docx, ready to copy into the Supplementary Information
## run: python -u supp_tables_docx.py   (needs python-docx; reads only, writes manuscript/tables/supplementary_tables.docx)
## Table 1 datasets   <- manuscript/tables/supp_table_datasets.csv (checked against the Fig 1 extract counts)
## Table 2 QC          <- manuscript/tables/supp_table_qc_overview.csv + supp_table_qc_check.csv
## Table 3 master list <- manuscript/tables/supp_table_master_list_top25.csv (checked against Fig 3b / 4b)
## titles and legends  <- manuscript/figures/fig_legends.md ("## Supplementary tables")

import csv
import re
from collections import defaultdict
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor


# Step 1: paths and the 15 dataset names (Fig 1 order, read from fig1.R)
project_dir = "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
table_dir = project_dir + "manuscript/tables/"
fig1_code = open(project_dir + "manuscript/R/fig1.R").read()
def r_vector(name):
    body = re.search(name + r"\s*<-\s*c\((.*?)\)", fig1_code, re.S).group(1)
    return re.findall(r'"([^"]*)"', body)
unit_keys, unit_names = r_vector("ds_order"), r_vector("ds_name")
name_of_key = dict(zip(unit_keys, unit_names))
print("Step 1:", len(unit_names), "datasets:", ", ".join(unit_names))


# Step 2: Table 1 (datasets) from supp_table_datasets.csv, numbers checked against the Fig 1 extract
facts_rows = list(csv.DictReader(open(table_dir + "supp_table_datasets.csv", encoding="utf-8")))
## cells, CAFs, epithelial cells and samples recounted from the Fig 1 extract (CAF and epithelial labels as below)
caf_labels, epi_labels = {"CAF", "CAFs", "Fibroblast", "Fibroblasts"}, {"Epithelial", "Epithelial_cells"}
recount = defaultdict(lambda: {"cells": 0, "caf": 0, "epi": 0, "samples": set()})
for key in unit_keys:
    for row in csv.DictReader(open(project_dir + "manuscript/figures/fig1/extract/" + key + "_counts.csv")):
        unit = recount[name_of_key[key]]
        unit["cells"] += int(row["n_cells"])
        unit["caf"] += int(row["n_cells"]) * (row["label"] in caf_labels)
        unit["epi"] += int(row["n_cells"]) * (row["label"] in epi_labels)
        unit["samples"].add(row["sample_name"])
table1_columns = ["Dataset", "Study", "Accession", "Technology", "Subset used", "Samples", "Cells", "CAFs", "Epithelial cells", "Enrichment"]
table1_rows, n_mismatch = [], 0
for facts in facts_rows:
    name = facts["Dataset"]
    counts = recount[name]
    for column, value in [("Samples", len(counts["samples"])), ("Cells", counts["cells"]), ("CAF", counts["caf"]), ("Epithelial", counts["epi"])]:
        if int(facts[column].replace(",", "")) != value:
            n_mismatch += 1
            print("  mismatch:", name, column, facts[column], "vs extract", value)
    study = re.sub(r"\s*\(PMID[^)]*\)", "", facts["Study"])                 # PMID stays in the csv only
    accession = re.sub(r"\s*\(SRR[^)]*\)", "", facts["Accession"])          # SRA run list stays in the csv only
    table1_rows.append([name, study, accession, facts["Technology"], facts["Subset used"], facts["Samples"],
                        facts["Cells"], facts["CAF"], facts["Epithelial"], facts["Enrichment"]])
assert [row[0] for row in table1_rows] == unit_names, "supp_table_datasets.csv rows are not in Fig 1 order"
print("Step 2: Table 1 rows:", len(table1_rows), "| count mismatches with the Fig 1 extract:", n_mismatch,
      "| cells:", f"{sum(u['cells'] for u in recount.values()):,}", "| samples:", sum(len(u["samples"]) for u in recount.values()))
print("  cells to fill in:", [(row[0], table1_columns[i]) for row in table1_rows for i, value in enumerate(row) if "not recorded" in value])


# Step 3: Table 2 (QC) from the QC overview; ^a marks a median + 3 MAD cutoff
qc_rows = {row["dataset"]: row for row in csv.DictReader(open(table_dir + "supp_table_qc_overview.csv"))}
qc_checks = {row["dataset"]: row for row in csv.DictReader(open(table_dir + "supp_table_qc_check.csv"))}
def clean_bound(value):
    value = value.replace(" (set in 01)", "").replace(" (median + 3 MAD)", "^a")
    return None if value == "none" else value
def join_bounds(lower, upper):
    parts = [part for part in (clean_bound(lower), clean_bound(upper)) if part]
    return "; ".join(parts) if parts else "none"
def other_filters(dataset):
    kept = []
    for item in qc_rows[dataset]["other_filters"].split("; "):
        if item.startswith("genes detected in") or item.startswith("none"):
            continue                                                            # genes in >= 3 (5) cells: in the legend
        if item.startswith("percent_ribo"):
            item = "Ribosomal reads " + item.replace("percent_ribo ", "") + "%"
        if item.startswith("cells with duplicated PCA coordinates"):
            n_removed = int(qc_checks[dataset]["cells_03"]) - int(qc_checks[dataset]["cells_07_fig1"])
            item = f"{n_removed:,} cells with duplicated PCA coordinates removed"
        kept.append(item[0].upper() + item[1:])
    return "; ".join(kept) if kept else "none"
table2_columns = ["Dataset", "Genes per cell", "UMIs per cell", "Mitochondrial reads (%)", "Other filters"]
table2_rows = []
for name in unit_names:
    qc = qc_rows[name]
    table2_rows.append([name, join_bounds(qc["nFeature_min"], qc["nFeature_max"]), join_bounds(qc["nCount_min"], qc["nCount_max"]),
                        clean_bound(qc["percent_MT_max"]) or "none", other_filters(name)])
print("Step 3: Table 2 rows:", len(table2_rows), "| doublets removed in:", [n for n in unit_names if qc_rows[n]["doublets"] != "not removed"])
for row in table2_rows[:6] + table2_rows[11:13]:
    print("  ", " | ".join(row))


# Step 4: Table 3 (master list top 25) from the csv of the supp page
top25 = list(csv.DictReader(open(table_dir + "supp_table_master_list_top25.csv")))
sides = ["Basal-like", "Classical", "proCAF", "restCAF"]
table3_rows = [[row["rank"]] + [row[side] for side in sides] for row in top25]
print("Step 4: Table 3 rows:", len(table3_rows), "| first row:", table3_rows[0])


# Step 5: titles and legends from fig_legends.md
legend_text = open(project_dir + "manuscript/figures/fig_legends.md").read()
def legend_of(number):
    match = re.search(r"\*\*(Supplementary Table " + str(number) + r" \| [^*]+)\*\*\n(.+)", legend_text)
    if match is None:
        raise SystemExit(f"no legend for Supplementary Table {number} in fig_legends.md")
    return match.group(1), match.group(2).strip()
for number in (1, 2, 3):
    print("Step 5: legend", number, "->", legend_of(number)[0])


# Step 6: write the docx (A4; Table 1 landscape; Arial; three-line tables)
document = Document()
normal = document.styles["Normal"]
normal.font.name, normal.font.size = "Arial", Pt(8)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
normal.paragraph_format.space_after = Pt(0)

def set_borders(element, tag, edges):
    borders = OxmlElement(tag)
    for edge, size in edges.items():
        line = OxmlElement("w:" + edge)
        line.set(qn("w:val"), "single" if size else "nil")
        if size:
            line.set(qn("w:sz"), str(size)); line.set(qn("w:space"), "0"); line.set(qn("w:color"), "000000")
        borders.append(line)
    element.append(borders)

def add_text(paragraph, text, italic=False, bold=False):
    for piece in re.split(r"(\^a)", text):                               # ^a -> superscript a
        if not piece:
            continue
        run = paragraph.add_run("a" if piece == "^a" else piece)
        run.font.superscript = piece == "^a"
        run.italic, run.bold = italic, bold

def add_table(number, columns, rows, widths_mm, numeric=(), italic=(), group_header=None, highlight="not recorded"):
    title, legend = legend_of(number)
    caption = document.add_paragraph()
    caption.paragraph_format.space_after = Pt(6)
    caption.add_run(title).bold = True
    caption.add_run(" " + legend)
    for run in caption.runs:
        run.font.size = Pt(9)
    header_rows = 2 if group_header else 1
    table = document.add_table(rows=len(rows) + header_rows, cols=len(columns))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    set_borders(table._tbl.tblPr, "w:tblBorders", {"top": 8, "left": 0, "bottom": 8, "right": 0, "insideH": 0, "insideV": 0})
    for column_index, column in enumerate(table.columns):                     # grid widths too, or LibreOffice spreads columns evenly
        column.width = Mm(widths_mm[column_index])
    for row_index, row in enumerate(table.rows):
        row.height = Mm(4.2)
        if row_index < header_rows:
            row._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))      # header repeats on a new page
        for column_index, cell in enumerate(row.cells):
            cell.width = Mm(widths_mm[column_index])
    if group_header:                                                          # e.g. Tumor subtype over two columns
        for label, first, last in group_header:
            merged = table.cell(0, first).merge(table.cell(0, last))
            merged.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
            add_text(merged.paragraphs[0], label)
            set_borders(merged._tc.get_or_add_tcPr(), "w:tcBorders", {"bottom": 4})
    for column_index, label in enumerate(columns):
        cell = table.cell(header_rows - 1, column_index)
        cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.RIGHT if column_index in numeric else WD_ALIGN_PARAGRAPH.LEFT
        if group_header:
            cell.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_text(cell.paragraphs[0], label, bold=True)
        set_borders(cell._tc.get_or_add_tcPr(), "w:tcBorders", {"bottom": 6})
    for row_index, row in enumerate(rows):
        for column_index, value in enumerate(row):
            cell = table.cell(row_index + header_rows, column_index)
            paragraph = cell.paragraphs[0]
            paragraph.alignment = WD_ALIGN_PARAGRAPH.RIGHT if column_index in numeric else WD_ALIGN_PARAGRAPH.LEFT
            if group_header:
                paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            add_text(paragraph, value, italic=column_index in italic)
            if highlight and highlight in value:                              # cells still to be filled in: yellow
                shading = OxmlElement("w:shd")
                shading.set(qn("w:val"), "clear"); shading.set(qn("w:color"), "auto"); shading.set(qn("w:fill"), "FFF2A8")
                cell._tc.get_or_add_tcPr().append(shading)
    return table

## page 1 (landscape): Table 1
section = document.sections[0]
section.page_width, section.page_height = Mm(297), Mm(210)
section.orientation = WD_ORIENT.LANDSCAPE
for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
    setattr(section, side, Mm(20))
add_table(1, table1_columns, table1_rows, [27, 31, 34, 32, 32, 16, 17, 14, 17, 37], numeric=(5, 6, 7, 8))

## page 2 (portrait): Table 2; page 3 (portrait): Table 3
section = document.add_section()
section.orientation = WD_ORIENT.PORTRAIT
section.page_width, section.page_height = Mm(210), Mm(297)
add_table(2, table2_columns, table2_rows, [26, 34, 34, 28, 48])
document.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
add_table(3, ["Rank"] + sides[:2] + [""] + sides[2:], [row[:3] + [""] + row[3:] for row in table3_rows],
          [14, 30, 30, 6, 30, 30], italic=(1, 2, 4, 5),
          group_header=[("Tumor subtype", 1, 2), ("CAF subtype", 4, 5)])

out_file = table_dir + "supplementary_tables.docx"
document.save(out_file)
print("Step 6: wrote", out_file)
