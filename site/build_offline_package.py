#!/usr/bin/env python3
"""Build a self-contained static-site archive with the pinned Pyodide runtime."""

from __future__ import annotations

import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path, PurePosixPath


ROOT = Path(__file__).resolve().parent
VERSION = "0.27.2"
RELEASE_URL = f"https://github.com/pyodide/pyodide/releases/download/{VERSION}/pyodide-{VERSION}.tar.bz2"
OUTPUT = ROOT / "downloads" / f"PhyloPrep-Web-Offline-pyodide-{VERSION}.zip"


def safe_member(member: tarfile.TarInfo) -> bool:
    path = PurePosixPath(member.name)
    return member.isfile() and ".." not in path.parts and not path.is_absolute()


def main() -> None:
    subprocess.run(["python3", str(ROOT / "build_examples_archive.py")], cwd=ROOT.parent, check=True)
    subprocess.run(["node", str(ROOT / "build-engine.mjs")], cwd=ROOT.parent, check=True)
    with tempfile.TemporaryDirectory(prefix="phyloprep-offline-") as temporary:
        temp = Path(temporary)
        archive_path = temp / "pyodide.tar.bz2"
        request = urllib.request.Request(RELEASE_URL, headers={"User-Agent": "PhyloPrep-offline-bundler"})
        with urllib.request.urlopen(request, timeout=120) as response, archive_path.open("wb") as output:
            shutil.copyfileobj(response, output)

        runtime_root = temp / "pyodide" / f"v{VERSION}" / "full"
        runtime_root.mkdir(parents=True)
        found_runtime = False
        with tarfile.open(archive_path, "r:bz2") as archive:
            members = archive.getmembers()
            # GitHub's release tarball stores the contents of the distribution
            # at its archive root; the CDN adds the `full/` path component.
            # Anchor extraction on pyodide.js itself so both layouts work.
            runtime_members = [member for member in members if safe_member(member)
                               and PurePosixPath(member.name).name == "pyodide.js"]
            if not runtime_members:
                raise RuntimeError("The Pyodide release archive has no pyodide.js runtime entry point.")
            runtime_entry = min(runtime_members, key=lambda member: len(PurePosixPath(member.name).parts))
            prefix = PurePosixPath(runtime_entry.name).parent
            for member in members:
                path = PurePosixPath(member.name)
                if not safe_member(member) or prefix not in path.parents:
                    continue
                relative = Path(*path.relative_to(prefix).parts)
                target = runtime_root / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                source = archive.extractfile(member)
                if source is None:
                    continue
                with source, target.open("wb") as output:
                    shutil.copyfileobj(source, output)
                found_runtime |= relative.name == "pyodide.js"
        if not found_runtime:
            raise RuntimeError("Failed to extract the Pyodide full runtime.")

        package_root = temp / "PhyloPrep-Web-Offline"
        site_copy = package_root / "site"
        shutil.copytree(ROOT, site_copy, ignore=shutil.ignore_patterns("downloads", "__pycache__", "*.pyc"))
        worker_path = site_copy / "pyodide-worker.js"
        worker_source = worker_path.read_text(encoding="utf-8")
        marker = "const LOCAL_PYODIDE_AVAILABLE = false;"
        if worker_source.count(marker) != 1:
            raise RuntimeError("Could not enable the bundled Pyodide runtime in the offline site copy.")
        worker_path.write_text(worker_source.replace(marker, "const LOCAL_PYODIDE_AVAILABLE = true;"), encoding="utf-8")
        shutil.copytree(runtime_root, site_copy / "pyodide" / f"v{VERSION}" / "full")
        readme = package_root / "OFFLINE-README.txt"
        readme.write_text(
            "PhyloPrep Web offline package\n\n"
            "Serve the site directory over localhost (do not open index.html as a file):\n"
            "  cd site\n"
            "  python -m http.server 8000\n\n"
            "Then open http://localhost:8000/. The Pyodide runtime, Python packages, MAFFT, "
            "MUSCLE, scripts, and examples are included. Internet access is not required.\n",
            encoding="utf-8",
        )
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(OUTPUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
            for path in package_root.rglob("*"):
                if path.is_file():
                    bundle.write(path, path.relative_to(temp))
    print(f"Created {OUTPUT} ({OUTPUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
