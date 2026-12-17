"""
TIC outputs (PLAN.md step 3 and 8.3-8.5): finish_tic_outputs, how tic_pipeline starts TIClust,
and the taxonomy flow of tic_flow.py with the real TIClust on the SILVA 144 test data:
I1-I5 and the golden files G7 (7 ranks) and G8 (8 ranks). The flows run once per module.
"""

import importlib.metadata
import logging
import re
import tempfile
from collections import defaultdict
from pathlib import Path

import pytest
from ticlust.ticlust import TICAnalysis

from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis.analysis_helper import (
    finish_tic_outputs,
    get_pipeline_readme_content,
)
from tactic_pipeline.test.conftest import FIXTURE_DIR, fixture_cases, fixture_fasta, fixture_rows
from tactic_pipeline.test.tic_flow import (
    GOLDEN_DIR,
    GOLDEN_RUNS,
    PIPELINES,
    ListHandler,
    current_versions,
    fake_krona,
    golden_files,
    read_fasta,
    read_table,
    recorded_versions,
    run_flow,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
REGENERATE = "data/tic_golden/regenerate.py"
VERSIONS = ("silva138like", "silva144")
ROWS = {version: fixture_rows(version) for version in VERSIONS}
CASES = fixture_cases()
SEQS = fixture_fasta()
RANK_INDEX = {"Phylum": 1, "Class": 2, "Order": 3, "Family": 4}  # in TACTIC's 7 ranks
TIC_TAXONOMY_FILES = (
    "Invalid-Tax-Seqs-TIC.fasta",
    "SOTUs-Seqs-TIC.fasta",
    "SOTUs-Table-TIC.tab",
    "TIC-FullTaxonomy-Sequences.fasta",
    "ZOTU-Table-All-FullTaxonomy.tab",
    "ZOTU-Table-OnlyBacteria-FullTaxonomy.tab",
)
TIC_FILES = set(TIC_TAXONOMY_FILES) | {
    "Map-FOTU-GOTU.tab",
    "Map-GOTU-SOTU.tab",
    "Map-SOTU-ZOTU.tab",
    "SOTUs-Krona.html",
    "Output files explanation.html",
    "ZOTUs-Seqs.fasta",
    "ZOTUs-Table.tab",
}
TICLUST_TAXONOMY_WARNINGS = (
    "looks like SILVA >= 144",
    "no SILVA >= 144 Kingdom",
    "known phylum but no Kingdom",
)
TWO_ZOTUS = {  # zOTU: (7-rank taxonomy, sequence)
    "Zotu1": (
        "Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Blautia;",
        "ACGTACGTAC",
    ),
    "Zotu2": ("Archaea;Methanobacteriota;;;;;", "ACGAACGAAC"),
}


def eight_levels(name: str) -> str:
    return re.sub(r"(\.\w+)$", r"-8Levels\1", name)


def number(seq_id: str) -> int:
    return int(re.sub(r"\D", "", seq_id))


def taxonomies(path) -> dict:
    """{ID: taxonomy} of a FASTA ('tax=' in the header, None without) or a table (last column)."""
    path = Path(path)
    if path.suffix == ".fasta":
        return {
            h.split(" ")[0]: (h.split("tax=", 1)[1] if "tax=" in h else None)
            for h in read_fasta(path)
        }
    return {row[0]: row[-1] for row in read_table(path)[1:]}


def sina_kingdom(zotu: str) -> str:
    """SINA's Kingdom of a fixture zOTU; '' for Domain-only and 'Unclassified;' rows."""
    lineage = ROWS["silva144"][zotu].rstrip(";").split(";")
    return lineage[1] if len(lineage) > 1 else ""


def sina_seven(version: str, zotu: str) -> list:
    """The 7 ranks TACTIC writes from SINA's lineage: without the Kingdom (SILVA 144: rank 2 of
    every lineage) and SINA's 'source' entry, Species empty."""
    lineage = ROWS[version][zotu].rstrip(";").split(";")
    if version == "silva144" and len(lineage) > 1:
        del lineage[1]
    return (lineage[:6] + [""] * 7)[:7]


def sotu_members(tic_dir) -> dict:
    """{SOTU: [zOTU, ...]} of Map-SOTU-ZOTU.tab, main zOTU first."""
    members = defaultdict(list)
    for sotu, zotu in read_table(Path(tic_dir) / "Map-SOTU-ZOTU.tab")[1:]:
        members[sotu].append(zotu)
    return dict(members)


def partners(members: dict) -> dict:
    """{zOTU: the zOTUs of its SOTU}"""
    return {zotu: frozenset(zotus) for zotus in members.values() for zotu in zotus}


def write_two_zotus(folder: Path, table_name: str = "ZOTUs-Table.tab") -> None:
    folder.mkdir(exist_ok=True)
    (folder / "ZOTUs-Seqs.fasta").write_text(
        "".join(f">{z} tax={tax}\n{seq}\n" for z, (tax, seq) in TWO_ZOTUS.items()), encoding="utf-8"
    )
    (folder / table_name).write_text(
        "#OTU ID\tS1\tTaxonomy\n"
        + "".join(f"{z}\t5\t{tax}\n" for z, (tax, _) in TWO_ZOTUS.items()),
        encoding="utf-8",
    )


# --- finish_tic_outputs ----------------------------------------------------------------------


@pytest.mark.parametrize("table_name", ["ZOTUs-Table.tab", "my_table.tab"])
@pytest.mark.parametrize("all_table", [True, False], ids=["non-bacteria", "only-bacteria"])
@pytest.mark.parametrize("switch", [True, False], ids=["silva-144", "no-switch"])
def test_finish_tic_outputs(tmp_path, table_name, all_table, switch):
    write_two_zotus(tmp_path / "TIC", table_name)
    tic = TICAnalysis(
        tmp_path / "TIC" / "ZOTUs-Seqs.fasta", tmp_path / "TIC" / table_name
    )  # not run
    stem = Path(table_name).stem
    renamed = {  # TIClust's name -> TACTIC's
        "Non-Bacteria-Sequences.fasta": "Invalid-Tax-Seqs-TIC.fasta",
        "SOTUs-Seq.fasta": "SOTUs-Seqs-TIC.fasta",
        "SOTUs-Table.tab": "SOTUs-Table-TIC.tab",
        f"{stem}_OnlyBacteria-FullTaxonomy.tab": "ZOTU-Table-OnlyBacteria-FullTaxonomy.tab",
        f"{stem}_All-FullTaxonomy.tab": "ZOTU-Table-All-FullTaxonomy.tab",  # only with non-bacteria
    }
    with_taxonomy = [name for name in renamed if all_table or "_All-" not in name]
    with_taxonomy.append("TIC-FullTaxonomy-Sequences.fasta")
    ticlust_files = with_taxonomy + ["Map-FOTU-GOTU.tab", "Map-GOTU-SOTU.tab", "Map-SOTU-ZOTU.tab"]
    if switch:  # finalize_outputs' '-8Levels' copies: six with the 'All' table
        ticlust_files += [eight_levels(name) for name in with_taxonomy]
    for name in ticlust_files:
        (tic.tic_wd / name).write_text(f"{name}\n", encoding="utf-8")
    expected = {
        renamed.get(name, name): f"{name}\n" for name in ticlust_files if "-8Levels" not in name
    }

    for _ in range(2):  # the same result when run twice
        finish_tic_outputs(tic)
        assert {
            p.name: p.read_text(encoding="utf-8") for p in tic.tic_wd.iterdir() if p.is_file()
        } == expected


# --- how tic_pipeline starts TIClust ---------------------------------------------------------


class StopTIC(Exception):
    """Stops tic_pipeline where TIClust would start clustering."""


@pytest.mark.parametrize("silva_144", [False, True])
def test_tic_pipeline_runs_ticlust_with_the_switch(tmp_path, monkeypatch, silva_144):
    calls = []

    class RecordingTIC:
        def __init__(self, taxed_fasta_file_path, zotu_table_file, logger_obj, silva_144_taxonomy):
            fasta = Path(taxed_fasta_file_path)
            calls.append(
                (
                    fasta.name,
                    fasta.read_text(encoding="utf-8"),
                    Path(zotu_table_file).name,
                    silva_144_taxonomy,
                )
            )

        def run(self, threads, cluster_thresholds_d):
            raise StopTIC

    monkeypatch.setattr(analysis, "TICAnalysis", RecordingTIC)
    write_two_zotus(tmp_path)
    with pytest.raises(StopTIC):
        analysis.tic_pipeline(
            str(tmp_path / "ZOTUs-Seqs.fasta"),
            str(tmp_path / "ZOTUs-Table.tab"),
            tic_logger=logging.getLogger("tactic-test"),
            silva_144=silva_144,
            zotu_kingdom_map={"Zotu1": "Bacillati"},  # Zotu2's Kingdom comes from its phylum
            phylum_kingdom_map={("Archaea", "Methanobacteriota"): "Methanobacteriati"},
        )
    if silva_144:  # SINA's 8 ranks
        assert calls == [
            (
                "TIC-input-8Ranks.fasta",
                ">Zotu1 tax=Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;"
                "Blautia;\nACGTACGTAC\n"
                ">Zotu2 tax=Archaea;Methanobacteriati;Methanobacteriota;;;;;\nACGAACGAAC\n",
                "ZOTUs-Table.tab",
                True,
            )
        ]
    else:
        assert calls == [
            (
                "ZOTUs-Seqs.fasta",
                (tmp_path / "ZOTUs-Seqs.fasta").read_text(encoding="utf-8"),
                "ZOTUs-Table.tab",
                False,
            )
        ]
    # the 8-rank copy is gone, also when TIClust fails
    assert sorted(p.name for p in tmp_path.iterdir()) == ["ZOTUs-Seqs.fasta", "ZOTUs-Table.tab"]


@pytest.mark.parametrize("silva_144", [False, True])
def test_tic_thresholds_must_not_get_looser_at_lower_ranks(tmp_path, monkeypatch, silva_144):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))  # TIClust's input copy with the switch
    write_two_zotus(tmp_path / "TIC")
    with pytest.raises(ValueError, match=re.escape("(species >= genus >= family)")):
        analysis.tic_pipeline(
            str(tmp_path / "TIC" / "ZOTUs-Seqs.fasta"),
            str(tmp_path / "TIC" / "ZOTUs-Table.tab"),
            species_id=0.987,
            genus_id=0.99,
            family_id=0.90,
            tic_logger=logging.getLogger("tactic-test"),
            silva_144=silva_144,
            zotu_kingdom_map={"Zotu1": "Bacillati"},
            phylum_kingdom_map={},
        )
    assert not (tmp_path / "TIC" / "TIC-input-8Ranks.fasta").exists()


# --- versions and the golden files themselves ------------------------------------------------


def test_installed_ticlust_is_the_pinned_one():
    pin = re.search(
        r"^ticlust==([^\s#]+)", (REPO_ROOT / "requirements.txt").read_text(encoding="utf-8"), re.M
    )
    assert pin, "requirements.txt must pin ticlust exactly (ticlust==X.Y.Z)"
    assert importlib.metadata.version("ticlust") == pin.group(1)


def test_golden_files_were_made_with_these_versions():
    recorded, current = recorded_versions(), current_versions()
    assert [recorded.get(key) for key in ("ticlust", "vsearch")] == [
        current["ticlust"],
        current["vsearch"],
    ], "TIClust or vsearch changed: regenerate the golden files on purpose (" + REGENERATE + ")"
    assert (
        recorded.get("fixture") == current["fixture"]
    ), "The test data changed: regenerate the golden files on purpose (" + REGENERATE + ")"


def test_golden_files_hold_every_case():
    """Fails on a wrong regeneration."""
    all_zotus = set(SEQS)
    assert {z for groups in CASES.values() for ids in groups.values() for z in ids} <= all_zotus
    members = {}
    for version, folder in GOLDEN_RUNS.items():
        golden = GOLDEN_DIR / folder
        assert set(taxonomies(golden / "ZOTU-Table-All-FullTaxonomy.tab")) == all_zotus
        assert taxonomies(golden / "ZOTU-Table-OnlyBacteria-FullTaxonomy.tab")
        assert read_fasta(golden / "Invalid-Tax-Seqs-TIC.fasta")
        members[version] = partners(sotu_members(golden))
        assert max(len(zotus) for zotus in members[version].values()) >= 3
    for a, b in CASES["Twin-K"].values():
        assert b in members["silva138like"][a] and b not in members["silva144"][a]


# --- the flow with the real TIClust ----------------------------------------------------------


@pytest.fixture(scope="module")
def flows(tmp_path_factory):
    """Both fixture versions through the flow, one thread; shared by the tests below."""
    return {version: run_flow(tmp_path_factory.mktemp(version), version) for version in VERSIONS}


@pytest.mark.slow
def test_i1_silva_138_writes_no_8_levels(flows):
    """I1 and I4: no SILVA version in the DB path and a SILVA 138 CSV: TIClust without the switch,
    the TIC files under their fixed names, no '-8Levels' file and no taxonomy readme anywhere."""
    res = flows["silva138like"]
    assert res["silva_144"] is False
    assert {p.name for p in res["dirs"]["tic"].iterdir()} == TIC_FILES  # also no TIC-WD
    assert not list(res["root"].rglob("*-8Levels*"))
    assert not (res["root"] / "README_Taxonomy_Levels.txt").exists()
    # without the switch TIClust reads rank 2 as the phylum
    assert taxonomies(res["dirs"]["tic"] / "TIC-FullTaxonomy-Sequences.fasta")["Zotu1"] == (
        "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;"
        "Escherichia-Shigella;SOTU1"
    )
    assert not [m for m in res["log"] if any(w in m for w in TICLUST_TAXONOMY_WARNINGS)]


@pytest.mark.slow
@pytest.mark.parametrize("version", VERSIONS)
def test_tic_taxonomies_have_7_ranks(flows, version):
    tic = flows[version]["dirs"]["tic"]
    for name in TIC_TAXONOMY_FILES:
        assert not re.search(
            r"NA_[a-z]+__", (tic / name).read_text(encoding="utf-8")
        ), name  # TIClust 1.x
        for seq_id, taxonomy in taxonomies(tic / name).items():
            if taxonomy is None:  # no 'tax=' for unclassified zOTUs: later (PLAN_non_bacterial.md)
                assert (
                    name == "Invalid-Tax-Seqs-TIC.fasta"
                    and seq_id in CASES["Other"]["Unclassified"]
                )
                continue
            ranks = taxonomy.split(";")
            assert len(ranks) == 7, (name, seq_id, taxonomy)
            assert not re.search(r"ati(--other)?$", ranks[1]), (name, seq_id)  # no Kingdom
            assert ranks[0] != "Bacteria" or all(ranks), (name, seq_id, taxonomy)  # no empty rank


@pytest.mark.slow
@pytest.mark.parametrize("version", VERSIONS)
def test_tic_bookkeeping(flows, version):
    tic = flows[version]["dirs"]["tic"]
    zotu_table = read_table(FIXTURE_DIR / version / "zotu_table.tab")
    samples = zotu_table[0][1:]
    counts = {row[0]: [float(v) for v in row[1:]] for row in zotu_table[1:]}
    bacteria = {z for z in counts if ROWS[version][z].startswith("Bacteria;")}
    members = sotu_members(tic)
    assert sorted(z for zotus in members.values() for z in zotus) == sorted(
        bacteria
    )  # each in one SOTU
    sotu_table = read_table(tic / "SOTUs-Table-TIC.tab")
    assert sotu_table[0][1:-1] == samples
    assert {row[0]: [float(v) for v in row[1:-1]] for row in sotu_table[1:]} == {
        sotu: [sum(column) for column in zip(*(counts[z] for z in zotus))]
        for sotu, zotus in members.items()
    }
    for name, ids in (
        ("ZOTU-Table-OnlyBacteria-FullTaxonomy.tab", bacteria),
        ("ZOTU-Table-All-FullTaxonomy.tab", set(counts)),
    ):
        table = read_table(tic / name)
        assert table[0][1:-1] == samples, name
        assert {row[0]: [float(v) for v in row[1:-1]] for row in table[1:]} == {
            z: counts[z] for z in ids
        }, name
    # not clustered: the Archaea, Eukaryota and unclassified zOTUs with their sequences
    assert {
        h.split(" ")[0]: s for h, s in read_fasta(tic / "Invalid-Tax-Seqs-TIC.fasta").items()
    } == {z: SEQS[z] for z in counts if z not in bacteria}


@pytest.mark.slow
@pytest.mark.parametrize("version", VERSIONS)
def test_ticlust_on_real_lineages(flows, version):
    tic = flows[version]["dirs"]["tic"]
    full = {
        z: t.split(";") for z, t in taxonomies(tic / "TIC-FullTaxonomy-Sequences.fasta").items()
    }
    members = sotu_members(tic)
    sotu_of = {z: sotu for sotu, zotus in members.items() for z in zotus}
    # 'Incertae Sedis' followed by a known name is kept, down to that name (TIClust 2.1.0)
    for rank, ids in CASES["IS-mid"].items():
        for z in ids:
            lineage = sina_seven(version, z)
            known = next(
                i for i in range(RANK_INDEX.get(rank, 0) + 1, 6) if lineage[i] != "Incertae Sedis"
            )
            assert full[z][: known + 1] == lineage[: known + 1], (rank, z, full[z], lineage)
    # 'Incertae Sedis' as the last known rank is replaced like any unknown rank
    for rank, ids in CASES["IS-last"].items():
        r = RANK_INDEX[rank]
        for z in ids:
            assert full[z][:r] == sina_seven(version, z)[:r], (rank, z)
            assert full[z][r:4] == [
                f"NA-{name}" for name in ("Phylum", "Class", "Order")[r - 1:]
            ], (rank, z)
            assert re.fullmatch(r"FOTU\d+;GOTU\d+;SOTU\d+", ";".join(full[z][4:])), (
                rank,
                z,
                full[z],
            )
    for ids in CASES["Homonym"].values():  # the same genus name in two families: never one SOTU
        assert len({sotu_of[z] for z in ids}) == len(ids), ids
    for ids in CASES["Merge"].values():  # one SOTU each, holding nothing else
        assert set(members[sotu_of[ids[0]]]) == set(ids), ids
    total = {
        row[0]: sum(float(v) for v in row[1:])
        for row in read_table(FIXTURE_DIR / version / "zotu_table.tab")[1:]
    }
    for sotu, zotus in members.items():  # main zOTU first: most reads, ties: lowest number
        assert zotus[0] == min(zotus, key=lambda z: (-total[z], number(z))), sotu
    for ids in CASES["Ties"].values():
        low, high = sorted(ids, key=number)
        assert (
            total[low] == total[high] == max(total[z] for z in members[sotu_of[low]])
        )  # a real tie
        assert members[sotu_of[low]][0] == low
    sotu_seqs = {h.split(" ")[0]: s for h, s in read_fasta(tic / "SOTUs-Seqs-TIC.fasta").items()}
    assert sotu_seqs == {sotu: SEQS[zotus[0]] for sotu, zotus in members.items()}  # the main zOTU's


@pytest.mark.slow
def test_i2_silva_144_tic_folder(flows):
    res = flows["silva144"]
    assert res["silva_144"] is True
    # TACTIC's '-8Levels' twin of each file with taxonomy, none of TIClust's own (such as
    # SOTUs-Seq-8Levels.fasta), and no 8-rank input copy
    assert {p.name for p in res["dirs"]["tic"].iterdir()} == TIC_FILES | {
        eight_levels(name) for name in TIC_TAXONOMY_FILES + ("SOTUs-Krona.html",)
    }
    assert (res["root"] / "README_Taxonomy_Levels.txt").is_file()
    assert not [m for m in res["log"] if any(w in m for w in TICLUST_TAXONOMY_WARNINGS)]
    assert not list(res["tmp"].iterdir())  # TIClust's input copy (ticlust-input-*) is gone


@pytest.mark.slow
def test_i2_every_sotu_has_one_kingdom(flows):
    tic = flows["silva144"]["dirs"]["tic"]
    label = {
        sotu: t.split(";")[1] for sotu, t in taxonomies(tic / "SOTUs-Table-TIC-8Levels.tab").items()
    }
    members = sotu_members(tic)
    for sotu, zotus in members.items():
        assert {sina_kingdom(z) or "NA-Kingdom" for z in zotus} == {label[sotu]}, (sotu, zotus)
    together = partners(members)
    for case in ("Twin-K", "Twin-D"):  # near-identical, other Kingdom or none: separated
        for a, b in CASES[case].values():
            assert b not in together[a], (case, a, b)


@pytest.mark.slow
def test_i2_eight_level_files_add_only_the_kingdom(flows):
    tic = flows["silva144"]["dirs"]["tic"]
    kingdom_of = {z: sina_kingdom(z) for z in SEQS}
    kingdom_of.update({sotu: sina_kingdom(zotus[0]) for sotu, zotus in sotu_members(tic).items()})
    for name in TIC_TAXONOMY_FILES:
        seven, eight = taxonomies(tic / name), taxonomies(tic / eight_levels(name))
        assert list(eight) == list(seven), name
        for seq_id, taxonomy in seven.items():
            if taxonomy is None:
                assert eight[seq_id] is None
                continue
            ranks = taxonomy.split(";")
            kingdom = kingdom_of[seq_id] or ("NA-Kingdom" if any(ranks[1:]) else "")
            assert eight[seq_id].split(";") == ranks[:1] + [kingdom] + ranks[1:], (name, seq_id)


@pytest.mark.slow
def test_i2_known_limit_kingdom_not_found(tmp_path, monkeypatch):
    """A zOTU with a known phylum whose Kingdom is in neither map: TIClust warns and clusters it
    as known only to Domain; its '-8Levels' rows read NA-Kingdom."""
    ids = CASES["K"]["Bacillati"][:3]
    lost = ids[0]
    zotu_map = {z: "Bacillati" for z in ids[1:]}
    tic = tmp_path / PIPELINES["tic"]
    tic.mkdir()
    taxed = {z: ";".join(sina_seven("silva144", z)) for z in ids}
    (tic / "ZOTUs-Seqs.fasta").write_text(
        "".join(f">{z} tax={taxed[z]}\n{SEQS[z]}\n" for z in ids), encoding="utf-8"
    )
    (tic / "ZOTUs-Table.tab").write_text(
        "#OTU ID\tS1\tTaxonomy\n" + "".join(f"{z}\t10\t{taxed[z]}\n" for z in ids), encoding="utf-8"
    )
    logger, handler = logging.getLogger("tactic-test-known-limit"), ListHandler()
    logger.addHandler(handler)
    monkeypatch.setattr(analysis, "create_krona", fake_krona)
    monkeypatch.setattr(analysis, "POOL_SIZE", 1)
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    try:
        analysis.run_in_dir(
            tic,
            analysis.tic_pipeline,
            zotus_seq_fasta=str(tic / "ZOTUs-Seqs.fasta"),
            zotus_table_file=str(tic / "ZOTUs-Table.tab"),
            tic_logger=logger,
            silva_144=True,
            zotu_kingdom_map=zotu_map,
            phylum_kingdom_map={},
        )
        analysis.write_8level_outputs(
            tmp_path,
            {name: tmp_path / folder for name, folder in PIPELINES.items()},
            ["tic"],
            zotu_map,
            {},
            {},
            logger,
        )
    finally:
        logger.removeHandler(handler)
    assert any("1 sequences have a known phylum but no Kingdom" in m for m in handler.messages)
    full8 = taxonomies(tic / "TIC-FullTaxonomy-Sequences-8Levels.fasta")
    assert re.fullmatch(
        r"Bacteria;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;FOTU\d+;GOTU\d+;SOTU\d+", full8[lost]
    )
    for z in ids[1:]:
        assert full8[z].split(";")[:3] == ["Bacteria", "Bacillati", sina_seven("silva144", z)[1]], z


@pytest.mark.slow
def test_i3_the_switch_only_separates_kingdoms(flows):
    """I1 against I2: a zOTU whose Kingdom follows from its phylum keeps its SOTU partners; the
    twins, near-identical but of different Kingdoms, are separated only with the switch."""
    old, new = (partners(sotu_members(flows[version]["dirs"]["tic"])) for version in VERSIONS)
    for z, mates in old.items():
        if sina_seven("silva138like", z)[1] not in ("", "Incertae Sedis"):
            assert new[z] == mates, z
    for case in ("Twin-K", "Twin-D"):
        for a, b in CASES[case].values():
            assert b in old[a] and b not in new[a], (case, a, b)
    # the non-bacteria are not clustered: the same records, but for the eukaryotes, whose rank 2
    # TACTIC also removes with SILVA 144 (later: PLAN_non_bacterial.md)
    invalid = [
        {
            h: s
            for h, s in read_fasta(
                flows[version]["dirs"]["tic"] / "Invalid-Tax-Seqs-TIC.fasta"
            ).items()
            if "tax=Eukaryota" not in h
        }
        for version in VERSIONS
    ]
    assert invalid[0] == invalid[1]


@pytest.mark.slow
def test_i5_zotu_otu_tac_keep_sina_text_and_add_the_kingdom(flows):
    res = flows["silva144"]
    dirs = res["dirs"]
    tac_centroid = {}
    for zotu, otu in read_table(dirs["tac"] / "Map-ZOTUs-OTUs-TAC.tab"):
        tac_centroid.setdefault(otu, zotu)  # the centroid is listed first
    itself = {z: z for z in SEQS}
    described_by = {  # file -> {ID: the zOTU whose SINA row it shows}
        dirs["zotu"] / "ZOTUs-Table.tab": itself,
        dirs["zotu"] / "ZOTUs-Seqs.fasta": itself,
        dirs["otu"] / "OTUs-Table.tab": res["otu_source"],
        dirs["otu"] / "OTUs-Seqs.fasta": res["otu_source"],
        dirs["tac"] / "OTUs-Table-TAC.tab": tac_centroid,
        dirs["tac"] / "OTUs-Seqs-TAC.fasta": tac_centroid,
    }
    for path, zotu_of in described_by.items():
        seven, eight = taxonomies(path), taxonomies(path.with_name(eight_levels(path.name)))
        assert list(seven) == list(eight) and set(seven) == set(zotu_of), path.name
        for seq_id, taxonomy in seven.items():
            z, ranks = zotu_of[seq_id], taxonomy.split(";")
            if not ROWS["silva144"][z].startswith(
                "Eukaryota;"
            ):  # eukaryotes: PLAN_non_bacterial.md
                assert ranks == sina_seven("silva144", z), (
                    path.name,
                    seq_id,
                )  # SINA's text as written
            kingdom = sina_kingdom(z) or ("NA-Kingdom" if any(ranks[1:]) else "")
            assert eight[seq_id].split(";") == ranks[:1] + [kingdom] + ranks[1:], (
                path.name,
                seq_id,
            )


def assert_golden(tic_dir, version):
    actual, expected = golden_files(tic_dir), golden_files(GOLDEN_DIR / GOLDEN_RUNS[version])
    assert sorted(actual) == sorted(expected)
    changed = [name for name in expected if actual[name] != expected[name]]
    assert not changed, f"TIC files differ from tic_golden/{GOLDEN_RUNS[version]}: {changed}"


@pytest.mark.slow
@pytest.mark.parametrize("version", VERSIONS)
def test_golden(flows, version):
    """G7 (SILVA 138-like, TIClust with 7 ranks) and G8 (SILVA 144, --silva-144)."""
    assert_golden(flows[version]["dirs"]["tic"], version)


@pytest.mark.slow
@pytest.mark.parametrize("version", VERSIONS)
def test_golden_with_4_threads(tmp_path, version):
    assert_golden(run_flow(tmp_path, version, threads=4)["dirs"]["tic"], version)


@pytest.mark.slow
def test_tic_page_describes_the_tic_files(flows):
    """Every file of both runs' TIC folders is on the TIC explanation page, and every file the
    page names is there or is made later by main (normalised tables, trees)."""
    named = set(re.findall(r"^• (\S+)", get_pipeline_readme_content("tic"), re.M))
    made_later = {
        n for n in named
        if re.match(r"(SampleMinCount|Spike)_Normalized-|SOTUs-Tree-nj-TIC|ZOTUs-Tree-nj", n)}
    files = {p.name for version in VERSIONS for p in flows[version]["dirs"]["tic"].iterdir()}
    files.discard("Output files explanation.html")
    assert files - named == set()
    assert named - made_later - files == set()
