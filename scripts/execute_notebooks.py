"""Execute every notebook in a fresh R kernel, fail on errors, and save outputs."""
from pathlib import Path
import json
import time
import argparse
import subprocess
import tempfile
import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--batch", action="store_true", help="Execute with Rscript/evaluate instead of a Jupyter kernel")
args = parser.parse_args()
results = []
for path in sorted((ROOT / "notebooks").glob("*.ipynb")):
    started = time.monotonic()
    nb = nbformat.read(path, as_version=4)
    # Explicitly clear old outputs so the report never relies on a previous run.
    for cell in nb.cells:
        if cell.cell_type == "code":
            cell.outputs = []
            cell.execution_count = None
    if args.batch:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / path.name
            subprocess.run(["Rscript", "--vanilla", str(ROOT / "scripts" / "execute_one_notebook.R"),
                            str(path), str(output)], cwd=ROOT, check=True, timeout=300)
            executed = json.loads(output.read_text(encoding="utf-8"))
            # Preserve original metadata objects, cell IDs, and source byte-for-byte.
            for original, result in zip(nb.cells, executed["cells"], strict=True):
                if original.cell_type == "code":
                    outputs = result["outputs"]
                    for item in outputs:
                        if item["output_type"] == "display_data":
                            item["metadata"] = {}
                    original.outputs = [nbformat.from_dict(item) for item in outputs]
                    original.execution_count = result["execution_count"]
            nb.metadata["statslab_execution"] = executed["metadata"]["statslab_execution"]
    else:
        NotebookClient(nb, timeout=300, kernel_name="ir", allow_errors=False,
                       resources={"metadata": {"path": str(ROOT)}}).execute()
        nb.metadata["statslab_execution"] = {"engine": "IRkernel via nbclient"}
    nbformat.validate(nb)
    nbformat.write(nb, path)
    entry = {"notebook": path.name, "status": "passed",
             "engine": "R batch via evaluate" if args.batch else "IRkernel via nbclient",
             "code_cells": sum(c.cell_type == "code" for c in nb.cells),
             "seconds": round(time.monotonic() - started, 2)}
    results.append(entry)
    print(json.dumps(entry), flush=True)
(ROOT / "reports").mkdir(exist_ok=True)
(ROOT / "reports" / "notebook_execution.json").write_text(json.dumps(results, indent=2) + "\n")
