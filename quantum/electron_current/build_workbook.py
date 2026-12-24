"""Create a filterable viewing copy. CSVs keep the precision of all certificates."""
import csv
import re
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "Hajduch_Electron_Current_Data.xlsx"
book = Workbook()
index = book.active
index.title = "Index"
index.append(["Dataset", "Role", "Data rows"])
for directory in ("inputs","results"):
    for path in sorted((ROOT / directory).glob("*.csv")):
        sheet = book.create_sheet(path.stem)
        with path.open(newline="") as f:
            headers, *rows = csv.reader(f)
        sheet.append(headers)
        for row in rows:
            converted=[]
            for head, text in zip(headers,row):
                exact_bound = "lo" in head.split("_") or "hi" in head.split("_")
                if not exact_bound and re.fullmatch(r"-?(?:\d+\.?\d*|\.\d+)",text) and len(text.replace(".","").strip("-0"))<=15:
                    value=float(text) if "." in text else int(text)
                else:
                    value=text or None
                converted.append(value)
            sheet.append(converted)
        index.append([path.stem, "Published inputs / source metadata" if directory=="inputs" else "Calculated output",len(rows)])
        cell=index.cell(index.max_row,1)
        cell.hyperlink=f"#'{path.stem}'!A1"
        cell.style="Hyperlink"
        sheet.auto_filter.ref=sheet.dimensions
        for row in sheet:
            for cell in row:
                if isinstance(cell.value,str) and cell.value.startswith("https://"):
                    cell.hyperlink=cell.value
                    cell.style="Hyperlink"
        for i,head in enumerate(headers,1):
            longest=max([len(head)]+[len(r[i-1]) for r in rows])
            sheet.column_dimensions[get_column_letter(i)].width=min(max(13,longest+3),70)
index.column_dimensions["A"].width=35
index.column_dimensions["B"].width=40
index.column_dimensions["C"].width=15
for sheet in book:
    sheet.freeze_panes="B2"
    sheet.sheet_view.showGridLines=False
    for cell in sheet[1]:
        cell.fill=PatternFill("solid",fgColor="12665D")
        cell.font=Font(name="Calibri",bold=True,color="FFFFFF")
    sheet.row_dimensions[1].height=23
book.save(REPORT)
