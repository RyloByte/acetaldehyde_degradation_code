"""Assemble numbered figure PDFs and an Excel workbook from the analysis tables."""
import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZIP_DEFLATED, ZipFile

output = Path(os.environ.get("ACETALDEHYDE_OUTPUT", "output"))
figures = output / "figures"
tables = output / "tables"
panels = figures / "panels"
for source in Path("assets/chemistry").iterdir():
    shutil.copy2(source, (figures if source.suffix == ".pdf" else tables) / source.name)

numbered = {
    "5": "Figure_5_environmental_phyla", "7": "Figure_7_incubation_phyla",
    "8": "Figure_8_incubation_orders", "9": "Figure_9_descriptive_trajectories",
    "10": "Figure_10_descriptive_CLR", "S3": "Figure_S3_environmental_sensitivity",
    "S4": "Figure_S4_all_incubation", "S5": "Figure_S5_candidate_sensitivity",
    "S6": "Figure_S6_family_trajectories",
}
for number, source in numbered.items():
    shutil.copy2(panels / f"{source}.pdf", figures / f"Figure_{number}.pdf")

SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)


def compose(names, columns, rows, name, width, height, labels=False):
    """Preserve vector panels and prevent SVG identifier collisions."""
    root = ET.Element(f"{{{SVG}}}svg", width=f"{width}pt", height=f"{height}pt",
                      viewBox=f"0 0 {width} {height}")
    with tempfile.TemporaryDirectory(prefix="acetaldehyde-panels-") as temp:
        temp = Path(temp)
        for i, panel in enumerate(names):
            path = temp / f"panel{i}.svg"
            subprocess.run(["pdftocairo", "-svg", str(panels / panel), str(path)], check=True)
            content = path.read_text()
            for old in sorted(re.findall(r'\bid="([^"]+)"', content), key=len, reverse=True):
                new = f"p{i}_{old}"
                content = content.replace(f'id="{old}"', f'id="{new}"')
                content = content.replace(f'#{old}"', f'#{new}"').replace(f"#{old})", f"#{new})")
            element = ET.fromstring(content)
            element.set("x", str((i % columns) * width / columns))
            element.set("y", str((i // columns) * height / rows))
            element.set("width", str(width / columns))
            element.set("height", str(height / rows))
            root.append(element)
            if labels:
                label = ET.SubElement(root, f"{{{SVG}}}text", x=str((i % columns) * width / columns + 8),
                                      y=str((i // columns) * height / rows + 18),
                                      style="font-family:Times New Roman;font-size:16px;font-weight:bold")
                label.text = "ABC"[i]
        combined = temp / "combined.svg"
        combined.write_bytes(ET.tostring(root))
        subprocess.run(["inkscape", str(combined), "--export-type=pdf",
                        f"--export-filename={(figures / (name + '.pdf')).resolve()}"], check=True)


compose([f"Figure_6_{group}.pdf" for group in ["Tide_Flow", "Site", "Season"]],
        1, 3, "Figure_6", 504, 1008, labels=True)
compose([f"Figure_S2_{group}_{metric}.pdf" for group in ["Tide_Flow", "Site", "Season"]
         for metric in ["Observed", "Shannon", "Faith_PD"]], 3, 3, "Figure_S2", 720, 720)

# Minimal OOXML workbook: numeric values remain numeric, headers are frozen.
S = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
REL = "http://schemas.openxmlformats.org/package/2006/relationships"
CT = "http://schemas.openxmlformats.org/package/2006/content-types"


def column(n):
    result = ""
    while n:
        n, remainder = divmod(n - 1, 26)
        result = chr(65 + remainder) + result
    return result


def tag(name):
    return f"{{{S}}}{name}"


def xml(element):
    return ET.tostring(element, encoding="UTF-8", xml_declaration=True)


workbook = ET.Element(tag("workbook"))
sheets = ET.SubElement(workbook, tag("sheets"))
relationships = ET.Element("Relationships", xmlns=REL)
content_types = ET.Element("Types", xmlns=CT)
ET.SubElement(content_types, "Default", Extension="rels", ContentType="application/vnd.openxmlformats-package.relationships+xml")
ET.SubElement(content_types, "Default", Extension="xml", ContentType="application/xml")
ET.SubElement(content_types, "Override", PartName="/xl/workbook.xml", ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml")
root_relationships = ET.Element("Relationships", xmlns=REL)
ET.SubElement(root_relationships, "Relationship", Id="rId1", Type=R + "/officeDocument", Target="xl/workbook.xml")
files = {}
sheet_names = set()
index = []
for i, path in enumerate(sorted(tables.glob("*.tsv")), 1):
    name = path.stem[:31]
    if name in sheet_names:
        name = name[:27] + "_" + str(i)
    sheet_names.add(name)
    ET.SubElement(sheets, tag("sheet"), name=name, sheetId=str(i), attrib={f"{{{R}}}id": f"rId{i}"})
    ET.SubElement(relationships, "Relationship", Id=f"rId{i}", Type=R + "/worksheet", Target=f"worksheets/sheet{i}.xml")
    ET.SubElement(content_types, "Override", PartName=f"/xl/worksheets/sheet{i}.xml", ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml")
    sheet = ET.Element(tag("worksheet"))
    view = ET.SubElement(ET.SubElement(sheet, tag("sheetViews")), tag("sheetView"), workbookViewId="0")
    ET.SubElement(view, tag("pane"), ySplit="1", topLeftCell="A2", activePane="bottomLeft", state="frozen")
    data = ET.SubElement(sheet, tag("sheetData"))
    with path.open() as handle:
        values = list(csv.reader(handle, delimiter="\t"))
    for row_number, values_row in enumerate(values, 1):
        row = ET.SubElement(data, tag("row"), r=str(row_number))
        for col_number, value in enumerate(values_row, 1):
            cell = ET.SubElement(row, tag("c"), r=column(col_number) + str(row_number))
            if row_number > 1 and re.fullmatch(r"-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", value):
                ET.SubElement(cell, tag("v")).text = value
            else:
                cell.set("t", "inlineStr")
                text = ET.SubElement(ET.SubElement(cell, tag("is")), tag("t"))
                text.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
                text.text = value
    ET.SubElement(sheet, tag("autoFilter"), ref=f"A1:{column(max(map(len, values)))}{len(values)}")
    files[f"xl/worksheets/sheet{i}.xml"] = xml(sheet)
    index.append({"sheet": name, "table": path.name, "rows": len(values) - 1})
files.update({"[Content_Types].xml": xml(content_types), "_rels/.rels": xml(root_relationships),
              "xl/workbook.xml": xml(workbook), "xl/_rels/workbook.xml.rels": xml(relationships)})
with ZipFile(tables / "Submission_tables.xlsx", "w", ZIP_DEFLATED) as archive:
    for name, content in files.items():
        archive.writestr(name, content)
(output / "diagnostics/workbook_sheets.json").write_text(json.dumps(index, indent=2) + "\n")
print(f"Exported 16 numbered figure PDFs and {len(index)} workbook sheets.")
