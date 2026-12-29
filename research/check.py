"""Verify the frozen research record and its live companion.

Read only the four TOML tables and files below this directory. The downloaded
snapshot has an independent byte-level pin. Regeneration is deliberately
limited to the active DAG, glossary and offline figure data. This is a
structural check, never a proof checker or a review.
"""

import argparse
from graphlib import TopologicalSorter
from hashlib import sha256
from pathlib import Path
import re
import sys
import tomllib
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

from record_views import figures, glossary, register

ROOT = Path(__file__).resolve().parent
SNAPSHOT = ROOT / "2026-12-29"
ZIP_DIGEST = "e251a82521242e7a0fd654b865514491d63e012eca71a66c4dc45071f9e6d81a"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_snapshot():
    archive = SNAPSHOT / "universality-reproduction.zip"
    require(sha256(archive.read_bytes()).hexdigest() == ZIP_DIGEST,
            f"ZIP mismatch. Restore {archive.name} from the original deposit.")
    manifest = (SNAPSHOT / "SHA256SUMS").read_bytes()
    with ZipFile(archive) as z:
        prefix = "universality/"
        require(manifest == z.read(prefix+"SHA256SUMS"), "SHA256SUMS differs from the ZIP")
        entries = [line.split("  ", 1) for line in manifest.decode().splitlines()]
        expected = [prefix+name for _, name in entries] + [prefix+"SHA256SUMS"]
        require(sorted(z.namelist()) == sorted(expected), "ZIP and manifest membership differ")
        for digest, name in entries:
            content = (SNAPSHOT / name).read_bytes()
            require(sha256(content).hexdigest() == digest and content == z.read(prefix+name),
                    f"Restore {name} from the original ZIP. Record amendments separately.")
    return len(entries)


def table(name, fields):
    with (ROOT / "db" / (name+".toml")).open("rb") as stream:
        rows = tomllib.load(stream)
    require(rows, f"Empty table {name}")
    for key, row in rows.items():
        require(re.fullmatch(r"[a-zA-Z][a-zA-Z0-9-]*", key), f"Invalid ID {key}")
        for field in fields.split():
            require(isinstance(row.get(field), str) and row[field].strip(),
                    f"{name}/{key} needs {field}")
    return rows


def references(key, row, field, pool, label):
    values = row.get(field)
    require(isinstance(values, list) and all(isinstance(v, str) for v in values),
            f"{key} needs a {field} list")
    require(len(set(values)) == len(values), f"{key} repeats a {label}")
    for ref in values:
        require(ref in pool, f"{key} has unknown {label} {ref}")


def validate():
    names = table("notation", "symbol type")
    defs = table("definitions", "term statement")
    sources = table("sources", "title url locator scope")
    claims = table("results", "question status scope file")
    ids = [k.lower() for t in (defs, sources, names, claims) for k in t]
    require(len(ids) == len(set(ids)), "IDs must be unique across tables, ignoring case")
    for group, field in [(names, "symbol"), (defs, "term")]:
        values = [row[field].strip() for row in group.values()]
        require(len(set(values)) == len(values), f"Duplicate {field}")
    for key, row in defs.items():
        references(key, row, "symbols", names, "symbol")
        require(row["symbols"], f"{key} has no symbols")
    for key, row in sources.items():
        url = urlsplit(row["url"])
        require(url.scheme == "https" and url.netloc, f"{key} needs a source URL")
    for key, row in claims.items():
        references(key, row, "inputs", defs.keys() | sources.keys(), "input")
        references(key, row, "uses", claims, "dependency")
        require(row["inputs"] or row["uses"], f"{key} needs named inputs")
        status = row["status"]
        require(status in {"proposed", "reviewed", "diagnostic", "open"},
                f"{key} has unknown status {status}")
        require(all(claims[ref]["status"] != "diagnostic" for ref in row["uses"]),
                f"{key} uses a diagnostic as an argument")
        if status in {"proposed", "reviewed"}:
            proof = (ROOT / row["file"]).resolve()
            require(proof.is_relative_to(ROOT / "proofs") and proof.is_file(),
                    f"{key} needs a proof file")
            text = proof.read_text()
            for marker in (f"# {key} ", "**Inputs.**", "**Output.**", "**⟨1⟩1.**",
                           "**Proof.**", "**⟨1⟩QED.**"):
                require(marker in text, f"{key} missing proof marker {marker}")
        if status == "reviewed":
            report = (ROOT / row.get("review", "")).resolve()
            require(report.is_relative_to(ROOT / "reviews") and report.suffix == ".md"
                    and report.is_file() and report.read_text().strip(),
                    f"{key} needs a local review report")
            require(all(claims[ref]["status"] == "reviewed" for ref in row["uses"]),
                    f"{key} relies on an unreviewed step. Make assumptions explicit.")
    order = TopologicalSorter({k: r["uses"] for k, r in claims.items()}).static_order()
    return names, defs, sources, {key: claims[key] for key in order}


def check_links():
    """Check the active Markdown and figure links, including local headings."""
    for file in [*ROOT.rglob("*.md"), ROOT / "figures.html"]:
        if SNAPSHOT in file.parents:
            continue
        pattern = r'href="([^"]+)"' if file.suffix == ".html" else r"\]\(([^)]+)\)"
        for href in re.findall(pattern, file.read_text()):
            url = urlsplit(href)
            if url.scheme == "https":
                continue
            path = (file.parent / unquote(url.path)).resolve() if url.path else file
            if url.path.endswith("/"):
                path = path / "README.md"
            require(path.is_relative_to(ROOT) and path.is_file(), f"{file.name} missing link {href}")
            if url.fragment and path.suffix == ".md":
                headings = re.findall(r"^#+ (.+)$", path.read_text(), re.M)
                anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                require(unquote(url.fragment) in anchors, f"{file.name} missing anchor {href}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Refresh generated views")
    args = parser.parse_args()
    count = verify_snapshot()
    names, defs, sources, claims = validate()
    views = {"dag.md": register(claims), "glossary.md": glossary(names, defs, sources),
             "figures.html": figures(ROOT / "figures.html", SNAPSHOT)}
    for name, text in views.items():
        path = ROOT / name
        if args.write:
            path.write_text(text)
        require(path.is_file() and path.read_text() == text,
                f"stale {name}. Run python3 -B research/check.py --write")
    check_links()
    print(f"Checked {count} snapshot files, {len(claims)} claims, {len(defs)} definitions, "
          f"{len(names)} symbols and {len(sources)} sources.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"Research record check failed — {exc}")
