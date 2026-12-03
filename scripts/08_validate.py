"""Check publication results, response values, workbook cells and supplied assets."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def canonical(value):
    value = value.strip()
    if value.lower() in ("", "na", "nan"):
        return "NA"
    if value.lower() in ("true", "false"):
        return value.lower()
    try:
        number = float(value)
        if math.isfinite(number):
            return "0" if abs(number) < 1e-12 else format(number, ".10g")
    except ValueError:
        pass
    return value


def table_signature(path):
    with path.open() as handle:
        rows = [[canonical(v) for v in row] for row in csv.reader(handle, delimiter="\t")]
    encoded = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode()
    return {"rows": len(rows) - 1, "columns": len(rows[0]), "sha256": hashlib.sha256(encoded).hexdigest()}


def main():
    output = Path(os.environ.get("ACETALDEHYDE_OUTPUT", "output"))
    config = json.loads(Path("config.json").read_text())
    assert config["response"] == "Acet_Deg"
    expected = json.loads(Path("tests/expected_tables.json").read_text())
    for name, signature in expected.items():
        actual = table_signature(output / "tables" / name)
        assert actual == signature, f"Publication result differs: {name}"
    with Path("data/rates.tsv").open() as handle:
        rates = {row["Sample_Num"]: row for row in csv.DictReader(handle, delimiter="\t")}
    with (output / "tables/Table_S5_matched_samples_with_ancillary.tsv").open() as handle:
        matched = list(csv.DictReader(handle, delimiter="\t"))
    assert len(matched) == 62 and len({r["SampleID"] for r in matched}) == 62
    for row in matched:
        assert float(row["Acet_Deg"]) == float(rates[row["Sample_Num"]]["Acet_Deg"])
    assert [r["SampleID"] for r in matched if r["Salinity"] == "NA"] == ["WA5927"]
    for source in Path("assets/chemistry").iterdir():
        destination = output / ("figures" if source.suffix == ".pdf" else "tables") / source.name
        assert source.read_bytes() == destination.read_bytes(), source.name
    figures = sorted((output / "figures").glob("Figure_*.pdf"))
    assert len(figures) == 16
    assert all(p.read_bytes().startswith(b"%PDF-") for p in figures)
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    index = json.loads((output / "diagnostics/workbook_sheets.json").read_text())
    with ZipFile(output / "tables/Submission_tables.xlsx") as workbook:
        assert workbook.testzip() is None
        for i, sheet in enumerate(index, 1):
            root = ET.fromstring(workbook.read(f"xl/worksheets/sheet{i}.xml"))
            rows = []
            for row in root.findall(".//s:sheetData/s:row", ns):
                values = []
                for cell in row:
                    number = cell.find("s:v", ns)
                    value = number.text if number is not None else "".join(t.text or "" for t in cell.findall(".//s:t", ns))
                    values.append(canonical(value))
                rows.append(values)
            with (output / "tables" / sheet["table"]).open() as handle:
                tsv = [[canonical(v) for v in row] for row in csv.reader(handle, delimiter="\t")]
            assert rows == tsv, sheet["sheet"]
    report = {"publication_tables_matched": len(expected), "Acet_Deg_values_matched": 62,
              "salinity_exclusion": "WA5927", "numbered_figures": len(figures),
              "workbook_sheets_verified": len(index), "chemistry_assets_unchanged": True}
    (output / "diagnostics/validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
