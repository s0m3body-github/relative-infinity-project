"""Read the two harmonic worksheets from the published ETH figures."""

import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def sheet_rows(name):
    with zipfile.ZipFile(DATA / name) as book:
        strings = [
            "".join(el.itertext())
            for el in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        for sheet, harmonic in ((1, 2), (2, 4)):
            xml = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
            for row in xml.findall(".//x:row", NS)[1:]:
                values = {}
                for cell in row.findall("x:c", NS):
                    value = cell.findtext("x:v", None, NS)
                    if value is not None:
                        column = cell.attrib["r"].rstrip("0123456789")
                        values[column] = (
                            strings[int(value)]
                            if cell.get("t") == "s"
                            else float(value)
                        )
                if values:
                    yield harmonic, values
