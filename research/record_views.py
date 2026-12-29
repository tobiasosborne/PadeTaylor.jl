"""Build the readable views of the research record.

Keep Markdown links relative so the record can travel independently. All
plotted observations and sensitivity estimates come from the frozen files.
A fit intercept stays distinct from a measured point and a CFT prediction.
"""

import csv
import json
import re


def register(claims):
    lines = ["# Claims and dependencies", "",
             "Generated from [results.toml](db/results.toml). See the [review rules](WORKFLOW.md).",
             "An arrow goes from a prerequisite to the step that uses it.",
             "Independent arguments and diagnostics are listed below the graph.",
             "Open steps indicate missing arguments even if their inputs are established.", "",
             "```mermaid", "flowchart LR"]
    connected = {k for k, row in claims.items() if row["uses"]}
    connected.update(d for row in claims.values() for d in row["uses"])
    for key, row in claims.items():
        if key in connected:
            label = row.get("label", key)
            lines.append(f'  {key}["{key} · {label}<br/>{row["status"]}"]')
        lines.extend(f"  {d} --> {key}" for d in row["uses"])
    lines += ["```", ""]
    for key, row in claims.items():
        dependencies = [f"[{d}](#{d.lower()})" for d in row["uses"]]
        inputs = [f"[{i}](glossary.md#{i.lower()})" for i in row["inputs"]]
        links = dependencies + inputs
        if row.get("review"):
            links.append(f'[Review]({row["review"]})')
        lines += [f"## {key}", "", f'**{row["status"].capitalize()}** · '
                  f'[{row["question"]}]({row["file"]})', "", row["scope"], "",
                  " · ".join(links), ""]
    return "\n".join(lines)


def glossary(names, defs, sources):
    lines = ["# Notation, definitions and sources", "",
             "Generated from [notation](db/notation.toml), [definitions](db/definitions.toml)",
             "and [sources](db/sources.toml). See [claims and dependencies](dag.md).", "",
             "## Symbols", "", "| ID | Symbol | Meaning |", "|---|---|---|"]
    for key, row in names.items():
        lines.append(f'| `{key}` | ${row["symbol"]}$ | {row["type"]} |')
    for key, row in defs.items():
        symbols = ", ".join(f'${names[s]["symbol"]}$' for s in row["symbols"])
        lines += ["", f"## {key}", "", f'**{row["term"]}** · {symbols}', "", row["statement"]]
    for key, row in sources.items():
        lines += ["", f"## {key}", "", f'[{row["title"]}]({row["url"]}) · {row["locator"]}',
                  "", row["scope"]]
    return "\n".join(lines) + "\n"


def figures(path, snapshot):
    """Update just the inline numerical payload of the standalone figures."""
    def rows(name):
        with (snapshot / (name+".csv")).open(newline="") as stream:
            return list(csv.DictReader(stream))

    series = ["R20", "R30", "R21", "R31"]
    def ratios(row):
        return [float(row[key]) for key in series]

    values = rows("equal")
    fits = {row["exponent"]: ratios(row) for row in rows("fits-equal")
            if row["degree"] == "3" and row["window"] == "6"}
    line = (snapshot / "analysis.log").read_text().splitlines()[0]
    target = [float(x) for x in line.split("[")[1].split("]")[0].split()]
    edge = rows("edge-curves")
    data = {"positions": [float(x["s"]) for x in edge],
            "levels": [[float(x[f"e{k}"]) for x in edge] for k in range(1, 7)],
            "sizes": [int(row["N"]) for row in values],
            "ratios": [ratios(row) for row in values],
            "reference": target, "fits": fits,
            "curve": [[float(r["x"]), *ratios(r)] for r in rows("fit-curve")]}
    encoded = json.dumps(data, separators=(",", ":"), allow_nan=False)
    result, count = re.subn(r"^const data = .+;$", f"const data = {encoded};",
                            path.read_text(), flags=re.M)
    if count != 1:
        raise ValueError("Restore the one const data line in figures.html")
    return result
