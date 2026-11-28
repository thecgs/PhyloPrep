#!/usr/bin/env python3
"""Create the downloadable archive of all versioned tutorial example files."""

from pathlib import Path
import zipfile


ROOT = Path(__file__).resolve().parent
EXAMPLES = ROOT / "examples"
OUTPUT = ROOT / "downloads" / "PhyloPrep-Mitochondrial-Examples.zip"


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(OUTPUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
        for path in sorted(EXAMPLES.rglob("*")):
            if path.is_file():
                bundle.write(path, Path("examples") / path.relative_to(EXAMPLES))
    print(f"Created {OUTPUT} ({OUTPUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
