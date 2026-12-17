import csv
from pathlib import Path

import pytest

FIXTURE_DIR = Path(__file__).resolve().parent / "data" / "taxonomy_fixture"
SINA_HEADER = (
    "name,align_cutoff_head_slv,align_cutoff_tail_slv,align_filter_slv,align_quality_slv,"
    "aligned_slv,lca_tax_slv,nearest_slv,turn"
)


def pytest_configure(config):
    # Registered here, not in pytest.ini: CI runs these tests inside the image, which has no
    # pytest.ini
    for marker in (
        "slow: runs TIClust (about a minute in total)",
        "usearch: needs binaries/usearch11; run by hand before a release",
        "silva_full: needs SILVA144_FASTA=<SILVA 144 NR99 FASTA>; checks the test data only",
    ):
        config.addinivalue_line("markers", marker)


def sina_row(name: str, taxonomy: str) -> str:
    """One row of SINA's CSV (header SINA_HEADER), taxonomy in the lca_tax_slv column."""
    return f"{name},0,0,,99,2024-01-01 00:00:00,{taxonomy},AB000001.1.1500~0.990,none"


def fixture_rows(version: str) -> dict:
    """{zOTU: lca_tax_slv} of the fixture's sina.csv ('silva144' or 'silva138like')."""
    with open(FIXTURE_DIR / version / "sina.csv", newline="", encoding="utf-8") as fio:
        return {row["name"]: row["lca_tax_slv"] for row in csv.DictReader(fio)}


def fixture_cases() -> dict:
    """{case: {group: [zOTU, ...]}} from the fixture's cases.tsv."""
    cases = {}
    with open(FIXTURE_DIR / "cases.tsv", newline="", encoding="utf-8") as fio:
        for row in csv.DictReader(fio, delimiter="\t"):
            cases.setdefault(row["case"], {}).setdefault(row["group"], []).append(row["zotu_id"])
    return cases


def fixture_fasta(version: str = "silva144") -> dict:
    """{zOTU: sequence} of the fixture's zotus.fasta, in file order."""
    records = {}
    for line in (FIXTURE_DIR / version / "zotus.fasta").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:]
        else:
            records[name] = line
    return records


@pytest.fixture
def copy_fixture(tmp_path):
    """Copies one fixture version's files into tmp_path/<version>/ and returns that folder."""

    def _copy(version: str) -> Path:
        dest = tmp_path / version
        dest.mkdir()
        for src in (FIXTURE_DIR / version).iterdir():
            (dest / src.name).write_bytes(src.read_bytes())
        return dest

    return _copy
