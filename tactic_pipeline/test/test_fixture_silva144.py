"""Checks of the test data cut from SILVA 144 (data/taxonomy_fixture), which other tests rely on."""

import hashlib
import os
import subprocess
import sys
from itertools import combinations

import pytest

from tactic_pipeline.test.conftest import FIXTURE_DIR, fixture_cases, fixture_fasta, fixture_rows

IS = "Incertae Sedis"
BACTERIAL_KINGDOMS = [
    "Bacillati",
    "Pseudomonadati",
    "Pseudomonadati--other",
    "Fusobacteriati",
    "Thermotogati",
    IS,
]
ARCHAEAL_KINGDOMS = [
    "Methanobacteriati--other",
    "Thermoproteati",
    "Nanobdellati",
    "Methanobacteriati",
    "Promethearchaeati",
    IS,
]
RANK_INDEX = {
    "Domain": 0,
    "Kingdom": 1,
    "Phylum": 2,
    "Class": 3,
    "Order": 4,
    "Family": 5,
    "Genus": 6,
}
# Minimum zOTUs per (case, group), as in PLAN.md 8.2. Written here, not read from make_fixture.py,
# so a regeneration cannot lower them unnoticed.
MINIMUMS = {
    **{("K", k): 8 for k in BACTERIAL_KINGDOMS},
    **{("IS-mid", r): 6 for r in ("Kingdom", "Class", "Order", "Family")},
    **{("IS-last", r): 4 for r in ("Phylum", "Class", "Order", "Family")},
    **{("IS-phylum", k): 1 for k in ("Pseudomonadati", "Pseudomonadati--other", "Bacillati", IS)},
    ("SINA-text", "uncultured genus"): 2,
    ("SINA-text", "uncultured family"): 2,
    ("SINA-text", "--other"): 2,
    **{("LCA", r): 4 for r in ("Domain", "Kingdom", "Phylum", "Class", "Order", "Family")},
    **{("Archaea", k): 1 for k in ARCHAEAL_KINGDOMS},
    ("Other", "Eukaryota long"): 1,
    ("Other", "Eukaryota"): 1,
    ("Other", "Unclassified"): 2,
    ("Source", "organism"): 20,
    ("Homonym", "UCG-001"): 2,
    ("Homonym", "Cronbergia"): 2,
    **{("Merge", str(n)): 3 for n in range(1, 6)},
    **{("Twin-K", str(n)): 2 for n in range(1, 4)},
    **{("Twin-D", str(n)): 2 for n in range(1, 3)},
    **{("Ties", str(n)): 2 for n in range(1, 4)},
    ("Single", "1"): 1,
}


def ranks(taxonomy):
    return taxonomy.rstrip(";").split(";")


def counts():
    lines = (FIXTURE_DIR / "silva144" / "zotu_table.tab").read_text(encoding="utf-8").splitlines()
    return {
        cols[0]: [int(c) for c in cols[1:]] for cols in (line.split("\t") for line in lines[1:])
    }


def test_checksums():
    for line in (FIXTURE_DIR / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ")
        assert hashlib.sha256((FIXTURE_DIR / rel).read_bytes()).hexdigest() == digest, rel


def test_every_case_has_its_minimum():
    cases = fixture_cases()
    for (case, group), minimum in MINIMUMS.items():
        assert len(cases.get(case, {}).get(group, [])) >= minimum, (case, group)
    assert {(c, g) for c in cases for g in cases[c]} == set(MINIMUMS)


def test_same_ids_in_every_file_of_both_versions():
    for name in ("zotus.fasta", "zotu_table.tab"):
        assert (FIXTURE_DIR / "silva144" / name).read_bytes() == (
            FIXTURE_DIR / "silva138like" / name
        ).read_bytes()
    ids = list(fixture_fasta())
    assert ids == [f"Zotu{n}" for n in range(1, len(ids) + 1)]
    assert list(counts()) == ids
    assert list(fixture_rows("silva144")) == ids == list(fixture_rows("silva138like"))
    assert len(set(fixture_fasta().values())) == len(ids)  # zOTUs are unique sequences
    assert (FIXTURE_DIR / "silva144" / "zotu_table.tab").read_text().split("\n")[
        0
    ] == "#OTU ID\tS1\tS2\tS3\tS10\tS11\tS20"


def test_kingdom_is_rank_2_only_in_silva144():
    for name, tax in fixture_rows("silva144").items():
        r = ranks(tax)
        if r[0] in ("Bacteria", "Archaea") and len(r) > 1:
            kingdoms = BACTERIAL_KINGDOMS if r[0] == "Bacteria" else ARCHAEAL_KINGDOMS
            assert r[1] in kingdoms, name
            assert not any(x.endswith("ati") for x in r[2:7]), name
    for name, tax in fixture_rows("silva138like").items():
        r = ranks(tax)
        assert len(r) < 2 or not r[1].endswith(("ati", "ati--other")), name


def test_cases_hold_what_they_claim():
    """Each case's records really have the property the tests built on them need."""
    rows, cases, seqs, cnt = fixture_rows("silva144"), fixture_cases(), fixture_fasta(), counts()
    lin = {name: ranks(tax)[:7] for name, tax in rows.items()}
    for kingdom, names in cases["K"].items():
        assert all(len(lin[n]) == 7 and lin[n][1] == kingdom for n in names)
    for rank, names in cases["IS-mid"].items():
        i = RANK_INDEX[rank]
        assert all(lin[n][i] == IS and lin[n][i + 1] not in ("", IS) for n in names)
    for rank, names in cases["IS-last"].items():
        i = RANK_INDEX[rank]
        assert all(
            lin[n][i] == IS and lin[n][i - 1] != IS and set(lin[n][i:]) == {IS} for n in names
        )
    for kingdom, names in cases["IS-phylum"].items():
        assert all(lin[n][1:3] == [kingdom, IS] for n in names)
    assert all(lin[n][6] == "uncultured" for n in cases["SINA-text"]["uncultured genus"])
    assert all(lin[n][5:] == ["uncultured"] * 2 for n in cases["SINA-text"]["uncultured family"])
    assert all(
        any(x.endswith("--other") for x in lin[n][2:]) for n in cases["SINA-text"]["--other"]
    )
    for rank, names in cases["LCA"].items():
        assert all(len(lin[n]) == RANK_INDEX[rank] + 1 and lin[n][0] == "Bacteria" for n in names)
    assert len({lin[n][1] for n in cases["LCA"]["Kingdom"]}) == 3
    for kingdom, names in cases["Archaea"].items():
        assert all(lin[n][:2] == ["Archaea", kingdom] for n in names)
    assert all(
        lin[n][0] == "Eukaryota" and len(ranks(rows[n])) >= 8
        for n in cases["Other"]["Eukaryota long"]
    )
    assert all(rows[n] == "Unclassified;" for n in cases["Other"]["Unclassified"])
    for genus, names in cases["Homonym"].items():
        assert {lin[n][6] for n in names} == {genus} and len({lin[n][5] for n in names}) == 2
    for names in cases["Merge"].values():
        assert (
            len({";".join(lin[n]) for n in names}) == 1 and len({len(seqs[n]) for n in names}) == 1
        )
        assert all(
            0 < sum(x != y for x, y in zip(seqs[a], seqs[b])) <= 5
            for a, b in combinations(names, 2)
        )
    for names in cases["Ties"].values():
        merge_group = next(g for g in cases["Merge"].values() if set(names) <= set(g))
        top = max(sum(cnt[n]) for n in merge_group)
        assert [sum(cnt[n]) for n in names] == [top, top]
    for case, other_label in (("Twin-K", True), ("Twin-D", False)):
        for names in cases[case].values():
            base, twin = (
                sorted(names, key=lambda n: len(lin[n]), reverse=True) if not other_label else names
            )
            assert sum(x != y for x, y in zip(seqs[names[0]], seqs[names[1]])) == 2
            assert len(seqs[names[0]]) == len(seqs[names[1]])
            if other_label:
                assert [len(lin[n]) for n in names] == [2, 2] and lin[names[0]][1] != lin[names[1]][
                    1
                ]
            else:
                assert (
                    lin[base][:1] == ["Bacteria"]
                    and len(lin[base]) == 2
                    and lin[twin] == ["Bacteria"]
                )
    single = cases["Single"]["1"][0]
    assert sum(1 for c in cnt[single] if c) == 1
    assert all(sum(c) > 0 for c in cnt.values())
    for name in cases["Source"]["organism"]:
        assert len(ranks(rows[name])) == 8
    organisms = {ranks(rows[n])[7] for n in cases["Source"]["organism"]}
    assert "uncultured bacterium" in organisms
    assert any(
        ranks(rows[n])[7].split(" ")[0] == ranks(rows[n])[6] for n in cases["Source"]["organism"]
    )


@pytest.mark.silva_full
def test_regenerating_gives_identical_files(tmp_path):
    silva = os.environ.get("SILVA144_FASTA")
    if not silva:
        pytest.skip("set SILVA144_FASTA to the SILVA 144 NR99 FASTA")
    subprocess.run(
        [
            sys.executable,
            str(FIXTURE_DIR / "make_fixture.py"),
            "--silva",
            silva,
            "--seed",
            "144",
            "--out",
            str(tmp_path),
        ],
        check=True,
    )
    for line in (FIXTURE_DIR / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        rel = line.split("  ")[1]
        assert (tmp_path / rel).read_bytes() == (FIXTURE_DIR / rel).read_bytes(), rel
    assert (tmp_path / "SHA256SUMS").read_bytes() == (FIXTURE_DIR / "SHA256SUMS").read_bytes()
