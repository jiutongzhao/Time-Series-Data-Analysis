"""Check the generated site and its navigation using only the standard library."""
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit
import json
import re
import sys


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids = set()
        self.links = []
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        for key in ("href", "src", "poster"):
            if attrs.get(key):
                url = urlsplit(attrs[key])
                if not url.scheme and not url.netloc:
                    self.links.append((unquote(url.path), unquote(url.fragment)))


def check(root):
    sources = [*Path(".").glob("*.qmd"), *Path("gallery").glob("*.qmd")]
    pages = {root / src.with_suffix(".html"): Page(root / src.with_suffix(".html"))
             for src in sources}
    errors = set()
    files = {p for p in root.rglob("*") if p.is_file()}
    for path, page in pages.items():
        for href, fragment in page.links:
            target = (path.parent / href).resolve() if href else path
            if target not in files or (fragment and target in pages and fragment not in pages[target].ids):
                errors.add(f"{path.name} -> {href}#{fragment}")

    gallery = root / "gallery"
    expected = {p for p in pages if p.parent == gallery}
    linked = {(root / href).resolve() for href, _ in pages[root / "gallery.html"].links}
    for path in expected - linked:
        errors.add(f"Gallery missing {path.name}")

    home = (root / "index.html").read_text(encoding="utf-8")
    chapters = sum(bool(re.fullmatch(r"chap[1-9]\d*\.html", p.name)) for p in pages)
    for count, label in [(len(expected), "worked examples"), (chapters, "chapters")]:
        if f'>{count}</span><span class="stat-label">{label}</span>' not in home:
            errors.add(f"Homepage should show {count} {label}")
    for control in ("tone-play", "tone-value", "tone-wave", "tone-hz"):
        if control not in pages[root / "chap0_preface.html"].ids:
            errors.add(f"Missing tone control {control}")
    for control in ("space-receiver", "rx-map", "rx-shift", "rx-signal", "rx-snr", "rx-n", "rx-verdict"):
        if control not in pages[gallery / "space_links.html"].ids:
            errors.add(f"Missing receiver control {control}")
    index = json.loads((root / "search.json").read_text(encoding="utf-8"))
    indexed = {item["href"].split("#")[0] for item in index}
    for path in pages:
        if path.relative_to(root).as_posix() not in indexed:
            errors.add(f"Missing search entry for {path.name}")
    if errors:
        raise SystemExit("\n".join(sorted(errors)))
    print(f"Checked {len(pages)} pages, {len(expected)} gallery entries and the search index.")


if __name__ == "__main__":
    check(Path(sys.argv[1] if len(sys.argv) > 1 else "docs").resolve())
