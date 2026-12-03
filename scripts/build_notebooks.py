"""Build R notebooks and R scripts from lessons/*.md; Python standard library only.

Lessons are the canonical narrative/code source. --check detects drift without
discarding executed notebook outputs. Code fences must be exactly ```r / ```.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]


def cells_from_text(text):
    parts = re.split(r"(?m)^```r\s*\n|^```\s*$", text)
    cells = []
    for index, part in enumerate(parts):
        source = part.strip() + "\n"
        if not part.strip():
            continue
        kind = "code" if index % 2 else "markdown"
        cell = {"cell_type": kind, "metadata": {}, "source": source,
                "id": hashlib.sha256(f"{index}:{source}".encode()).hexdigest()[:12]}
        if kind == "code":
            cell.update(execution_count=None, outputs=[])
        cells.append(cell)
    return cells


def build(check=False):
    (ROOT / "notebooks").mkdir(exist_ok=True)
    (ROOT / "examples").mkdir(exist_ok=True)
    for lesson in sorted((ROOT / "lessons").glob("*.md")):
        cells = cells_from_text(lesson.read_text(encoding="utf-8"))
        output = ROOT / "notebooks" / (lesson.stem + ".ipynb")
        script = ROOT / "examples" / (lesson.stem + ".R")
        code = "# Generated from lessons/" + lesson.name + "; edit that source.\n\n"
        code += "\n\n".join(c["source"] for c in cells if c["cell_type"] == "code")
        if check:
            actual = json.loads(output.read_text(encoding="utf-8"))
            normalize = lambda s: "".join(s) if isinstance(s, list) else s
            if [(c["cell_type"], normalize(c["source"])) for c in actual["cells"]] != [(c["cell_type"], c["source"]) for c in cells]:
                raise SystemExit(f"Notebook drift: {output.name}")
            if script.read_text(encoding="utf-8") != code:
                raise SystemExit(f"Script drift: {script.name}")
        else:
            notebook = {"nbformat": 4, "nbformat_minor": 5, "cells": cells, "metadata": {
                "kernelspec": {"name": "ir", "display_name": "R", "language": "R"},
                "language_info": {"name": "R", "file_extension": ".r", "mimetype": "text/x-r-source", "codemirror_mode": "r", "pygments_lexer": "r"}}}
            output.write_text(json.dumps(notebook, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
            script.write_text(code, encoding="utf-8")
    print("Lesson/notebook/script consistency:", "PASS" if check else "built")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    build(parser.parse_args().check)
