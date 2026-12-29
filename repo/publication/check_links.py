"""Check inline Markdown file targets in the project's main navigation pages."""
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
PAGES = (
    "README.md",
    "ARCHITECTURE.md",
    "CHANGELOG.md",
    "repo/README.md",
    "repo/continuity/README.md",
    "repo/publication/README.md",
    "repo/publication/catalog.md",
    "repo/study-guide.md",
)
# These pages use inline links and images. Heading fragments are a separate check.
LINK = re.compile(r'\]\((?:<([^>]+)>|([^\s)]+))(?:\s+"[^"]*")?\)')


def missing_targets(page):
    fence = None
    for number, line in enumerate(page.read_text(encoding="utf-8").splitlines(), 1):
        start = line.lstrip()
        if fence:
            if start.startswith(fence):
                fence = None
            continue
        if start.startswith(("```", "~~~")):
            fence = start[:3]
            continue
        for match in LINK.finditer(line):
            ref = match[1] or match[2]
            url = urlsplit(ref)
            if url.scheme or url.netloc or not url.path:
                continue
            path = (page.parent / unquote(url.path)).resolve()
            if not path.is_relative_to(ROOT) or not path.exists():
                yield f"{page.relative_to(ROOT)}:{number} missing relative target {ref}"


if __name__ == "__main__":
    pages = sys.argv[1:] or PAGES
    errors = [error for name in pages for error in missing_targets(ROOT / name)]
    if errors:
        sys.exit("\n".join(errors))
    print(f"Checked relative file targets in {len(pages)} pages.")
