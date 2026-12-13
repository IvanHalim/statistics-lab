"""Execute the generated R lessons in fresh processes without leaving graphics files."""
import json
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parents[1]
results = []
for path in sorted((root / "examples").glob("*.R")):
    start = time.monotonic()
    # A null PDF device exercises the plot calls. The notebooks save the figures.
    program = 'grDevices::pdf(NULL); sys.source(commandArgs(TRUE)[1L], envir = globalenv())'
    run = subprocess.run(["Rscript", "--vanilla", "-e", program, str(path)], cwd=root,
                         capture_output=True, text=True, timeout=300)
    if run.returncode:
        raise SystemExit(f"{path.name}\n{run.stdout}\n{run.stderr}")
    results.append({"script": path.name, "status": "passed",
                    "seconds": round(time.monotonic() - start, 2)})
    print(path.name, "passed", flush=True)
(root / "reports" / "plain_r_execution.json").write_text(json.dumps(results, indent=2) + "\n")
