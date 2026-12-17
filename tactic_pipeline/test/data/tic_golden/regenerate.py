"""
Rewrites the golden TIC files and VERSIONS.txt with the installed TIClust: rank7 from the SILVA
138-like test data (TIClust with 7 ranks), rank8 from the SILVA 144 test data (--silva-144).
Only in a commit that changes the TIClust pin or TIC behaviour on purpose, with a CHANGELOG entry
and a reviewed diff. From the repository root:
    python tactic_pipeline/test/data/tic_golden/regenerate.py
"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4]))  # the repository root
from tactic_pipeline.test.tic_flow import (  # noqa: E402
    GOLDEN_DIR,
    GOLDEN_RUNS,
    current_versions,
    golden_files,
    run_flow,
)


def first_column(files: dict, name: str) -> set:
    return {line.split("\t")[0] for line in files[name].decode("utf-8").splitlines()[1:]}


def sotu_of(files: dict) -> dict:
    lines = files.get("Map-SOTU-ZOTU.tab", b"").decode("utf-8").splitlines()[1:]
    return {zotu: sotu for sotu, zotu in (line.split("\t") for line in lines)}


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        for version, folder in GOLDEN_RUNS.items():
            out = GOLDEN_DIR / folder
            old = golden_files(out) if out.is_dir() else {}
            new = golden_files(run_flow(Path(tmp) / version, version)["dirs"]["tic"])
            out.mkdir(parents=True, exist_ok=True)
            for path in out.iterdir():
                path.unlink()
            for name, content in new.items():
                (out / name).write_bytes(content)
            before, after = sotu_of(old), sotu_of(new)
            moved = (
                sorted(z for z in after if before.get(z) != after[z])
                if before
                else ["(no golden files before)"]
            )
            print(
                f"{folder}: {len(first_column(new, 'Map-SOTU-ZOTU.tab'))} SOTUs, "
                f"{len(first_column(new, 'Map-GOTU-SOTU.tab'))} genera, "
                f"{len(first_column(new, 'Map-FOTU-GOTU.tab'))} families; "
                f"zOTUs in another SOTU than before: {', '.join(moved) or 'none'}"
            )
    (GOLDEN_DIR / "VERSIONS.txt").write_text(
        "# Written by regenerate.py. The golden tests stop when ticlust, vsearch or the test\n"
        "# data differ.\n"
        + "".join(f"{key}\t{value}\n" for key, value in current_versions().items()),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
