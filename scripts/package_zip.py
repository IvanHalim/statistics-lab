"""Build a local learning-project ZIP and SHA-256 manifest with the standard library."""
import argparse
import hashlib
from pathlib import Path
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ROOT_FILES = {
    ".Rbuildignore", ".gitattributes", ".gitignore", "CHANGELOG.md", "DESCRIPTION",
    "IMPLEMENTATION_STATUS.md", "IMPROVEMENT_REPORT.md", "LICENSE", "LICENSE.md",
    "Makefile", "NAMESPACE", "README.md", "VALIDATION_REPORT.md",
    "requirements-notebooks.txt", "statistics-lab.Rproj",
}
# Choose project content by role. A virtual environment or build left in the
# working directory must never become part of a teaching archive.
TYPES = {
    ".github/workflows": {".yml", ".yaml"}, "R": {".R"}, "man": {".Rd"},
    "lessons": {".md"}, "examples": {".R"}, "notebooks": {".ipynb"},
    "docs": {".md"}, "data-examples": {".csv", ".md"}, "tests": {".R"},
    "scripts": {".R", ".py"}, "reports": {".csv", ".gz", ".md", ".txt", ".json", ".png"},
}


def package(output):
    if output.suffix.lower() != ".zip":
        raise ValueError("Use a .zip filename for the archive")
    paths = [ROOT / name for name in ROOT_FILES]
    for directory, extensions in TYPES.items():
        for path in (ROOT / directory).rglob("*"):
            parts = path.relative_to(ROOT / directory).parts
            if any(part.startswith(".") or part == "__pycache__" for part in parts):
                continue
            if path.is_file() and not path.is_symlink() and path.suffix in extensions:
                paths.append(path)
    members = {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in sorted(paths)}
    hashes = {name: hashlib.sha256(data).hexdigest() for name, data in members.items()}
    manifest = "".join(f"{digest}  {name}\n" for name, digest in hashes.items()).encode()
    members["MANIFEST.sha256"] = manifest

    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        staged = Path(temporary) / "source.zip"
        with zipfile.ZipFile(staged, "w") as archive:
            for name, data in sorted(members.items()):
                info = zipfile.ZipInfo("statistics-lab/" + name, (1980, 1, 1, 0, 0, 0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=8)
        with zipfile.ZipFile(staged) as archive:
            if archive.testzip() is not None or len(archive.infolist()) != len(members):
                raise ValueError("Archive integrity check failed")
            for name, data in members.items():
                if archive.read("statistics-lab/" + name) != data:
                    raise ValueError(f"Archive content mismatch for {name}")
        staged.replace(output)
    (ROOT / "MANIFEST.sha256").write_bytes(manifest)
    print(f"{output.name}: {len(members)} files, {output.stat().st_size} bytes, CRC and contents verified")
    print("SHA-256", hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path,
                        default=ROOT / "statistics-lab-1.1.0.zip")
    package(parser.parse_args().output)
