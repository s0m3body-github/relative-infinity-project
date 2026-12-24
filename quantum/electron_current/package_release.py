"""Package the existing tables, workbook, offline dependencies and rendered paper."""
import ast
import hashlib
from shutil import copyfile
import subprocess
import tempfile
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parents[1]
PDF = STUDY / "Hajduch_Finite_Electron_Current.pdf"
XLSX = STUDY / "Hajduch_Electron_Current_Data.xlsx"
ARCHIVE = STUDY / "Hajduch_Electron_Current_Study.zip"


def source_files():
    pending = [STUDY / "hajduch_electron_current.py", STUDY / "field_analysis.py"]
    found = set()
    while pending:
        path = pending.pop()
        if path in found:
            continue
        found.add(path)
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.ImportFrom) and node.module:
                candidate = ROOT / (node.module.replace(".", "/") + ".py")
                if candidate.is_file():
                    pending.append(candidate)
    return found


def archive(path, files):
    manifest = []
    with ZipFile(path,"w",compression=ZIP_DEFLATED) as z:
        for file in sorted(files):
            name = file.relative_to(ROOT).as_posix()
            data = file.read_bytes()
            z.writestr(name,data)
            manifest.append(hashlib.sha256(data).hexdigest() + "  " + name)
        z.writestr("SHA256SUMS","\n".join(manifest)+"\n")


def main():
    tables = set(STUDY.glob("inputs/*.csv")) | set(STUDY.glob("results/*.csv")) | {STUDY / "README.md"}
    with tempfile.TemporaryDirectory(dir=STUDY) as tmp:
        tmp = Path(tmp)
        attachment = tmp / "Hajduch_Current_CSV.zip"
        archive(attachment,tables)
        subprocess.run(["typst","compile",STUDY / "paper.typ",tmp / "paper.pdf"],check=True)
        subprocess.run(["qpdf",tmp / "paper.pdf","--add-attachment",attachment,
                        "--description=Experimental and theoretical CSV tables, data dictionary and checksums",
                        "--mimetype=application/zip","--",tmp / PDF.name],check=True)
        copyfile(tmp / PDF.name, PDF)
    files = tables | source_files() | set(STUDY.glob("*.py")) | set(STUDY.glob("figures/*.svg"))
    archive(ARCHIVE,files | {PDF, XLSX, STUDY / "paper.typ"})
    print("Wrote",PDF.name,"and",ARCHIVE.name)


if __name__=="__main__":
    main()
