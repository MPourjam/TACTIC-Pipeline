"""SINA's CSV: the shared reader, the analysis' taxed FASTA (addTax_new), the per-sample steps."""

import logging
import random

import pytest

from tactic_pipeline import processing_job as pj
from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis import analysis_helper as ah
from tactic_pipeline.analysis.analysis_helper import parse_sina_taxonomy
from tactic_pipeline.test.conftest import (
    FIXTURE_DIR,
    SINA_HEADER,
    fixture_fasta,
    fixture_rows,
    sina_row,
)

EMPTY_7 = ";;;;;;"


def write_csv(path, rows, header=SINA_HEADER, newline="\n"):
    path.write_text(newline.join([header] + list(rows)) + newline, encoding="utf-8")
    return path


def fixture_csv(version, seed=None, drop=(), extra=()):
    """The fixture's sina.csv text, rows optionally removed, added and shuffled."""
    lines = (FIXTURE_DIR / version / "sina.csv").read_text(encoding="utf-8").splitlines()
    rows = [row for row in lines[1:] if row.split(",")[0] not in drop] + list(extra)
    if seed is not None:
        random.Random(seed).shuffle(rows)
    return "\n".join([lines[0]] + rows) + "\n"


def expected_taxed(version, missing=()):
    rows = fixture_rows(version)
    silva_144 = version == 'silva144'
    return "".join(
        f">{name} tax={parse_sina_taxonomy('' if name in missing else rows[name], silva_144)[0]}"
        f"\n{seq}\n"
        for name, seq in fixture_fasta(version).items()
    )


# --- read_sina_taxonomies -------------------------------------------------------------------


@pytest.mark.parametrize("version", ["silva144", "silva138like"])
def test_reader_on_the_fixture(version):
    assert ah.read_sina_taxonomies(FIXTURE_DIR / version / "sina.csv") == fixture_rows(version)


def test_reader_quoted_commas(tmp_path):
    csv_path = write_csv(
        tmp_path / "a.csv",
        [
            'Zotu1,0,0,,99,"2024-01-01, 00:00",Bacteria;Bacillati;Bacillota;,x~0.9,none',
            'Zotu2,0,0,,99,2024-01-01,"Bacteria;Odd, name;Phylum;",x~0.9,none',
        ],
    )
    assert ah.read_sina_taxonomies(csv_path) == {
        "Zotu1": "Bacteria;Bacillati;Bacillota;",
        "Zotu2": "Bacteria;Odd, name;Phylum;",
    }


def test_reader_finds_the_column_by_its_name(tmp_path):
    csv_path = write_csv(
        tmp_path / "a.csv",
        ["Zotu1,Bacteria;Bacillati;,99"],
        header="name,lca_tax_slv,align_quality_slv",
    )
    assert ah.read_sina_taxonomies(csv_path) == {"Zotu1": "Bacteria;Bacillati;"}


def test_reader_without_the_column_names_the_file(tmp_path):
    csv_path = write_csv(
        tmp_path / "no_lca.csv", ["Zotu1,0,0,,99,x,Bacteria;"], header="name,a,b,c,d,e,tax_slv"
    )
    with pytest.raises(ValueError, match="no_lca.csv"):
        ah.read_sina_taxonomies(csv_path)


def test_reader_header_only(tmp_path):
    assert ah.read_sina_taxonomies(write_csv(tmp_path / "a.csv", [])) == {}


def test_reader_crlf_blank_lines_comments_and_spaces(tmp_path):
    clean = ah.read_sina_taxonomies(
        write_csv(
            tmp_path / "clean.csv",
            [sina_row("Zotu1", "Bacteria;Bacillati;"), sina_row("Zotu2", "Unclassified;")],
        )
    )
    messy = ah.read_sina_taxonomies(
        write_csv(
            tmp_path / "messy.csv",
            [
                "",
                " Zotu1 ,0,0,,99,x, Bacteria;Bacillati; ,y,none",
                "# comment",
                "",
                "Zotu2,0,0,,99,x,Unclassified;,y,none",
                "",
            ],
            newline="\r\n",
        )
    )
    assert messy == clean == {"Zotu1": "Bacteria;Bacillati;", "Zotu2": "Unclassified;"}


def test_reader_short_row_counts_as_missing(tmp_path):
    csv_path = write_csv(tmp_path / "a.csv", [sina_row("Zotu1", "Bacteria;"), "Zotu2,0,0"])
    assert ah.read_sina_taxonomies(csv_path) == {"Zotu1": "Bacteria;"}


def test_reader_repeated_name_is_an_error_naming_it(tmp_path):
    csv_path = write_csv(
        tmp_path / "dup.csv", [sina_row("Zotu1", "Bacteria;"), sina_row("Zotu1", "Archaea;")]
    )
    with pytest.raises(ValueError, match=r"dup\.csv.*Zotu1"):
        ah.read_sina_taxonomies(csv_path)


def test_reader_exact_names(tmp_path):
    csv_path = write_csv(
        tmp_path / "a.csv", [sina_row("Zotu10", "Archaea;"), sina_row("Zotu1", "Bacteria;")]
    )
    assert ah.read_sina_taxonomies(csv_path) == {"Zotu10": "Archaea;", "Zotu1": "Bacteria;"}


# --- addTax_new: the taxed ZOTU/OTU FASTA of the analysis ----------------------------------


@pytest.fixture
def run_add_tax(monkeypatch, tmp_path):
    """addTax_new on <tmp>/ZOTUs-Seqs.fasta, with SINA replaced by the given CSV text."""
    monkeypatch.setattr(analysis, "system_sub", lambda *args, **kwargs: None)
    monkeypatch.setattr(analysis, "DB_LOC", str(tmp_path / "databases"))  # names no SILVA version
    monkeypatch.chdir(tmp_path)

    def _run(fasta_text, csv_text):
        fasta = tmp_path / "ZOTUs-Seqs.fasta"
        fasta.write_text(fasta_text, encoding="utf-8")
        (tmp_path / "test_ZOTUs-Seqs.csv").write_text(csv_text, encoding="utf-8")
        analysis.addTax_new(str(fasta))
        return fasta.read_text(encoding="utf-8")

    return _run


def fasta_text(version="silva144"):
    return (FIXTURE_DIR / version / "zotus.fasta").read_text(encoding="utf-8")


@pytest.mark.parametrize("version", ["silva144", "silva138like"])
def test_taxed_fasta_keeps_the_fasta_order(run_add_tax, version):
    # ★ today: records in the CSV's order
    assert run_add_tax(fasta_text(version), fixture_csv(version, seed=1)) == expected_taxed(version)


def test_taxed_fasta_same_for_silva_144_and_138_except_eukaryotes(run_add_tax):
    # SILVA 144's Kingdom and 8th entry are removed: bacteria and archaea read as with SILVA 138
    taxed = {}
    for version in ("silva144", "silva138like"):
        lines = run_add_tax(fasta_text(version), fixture_csv(version)).splitlines()[::2]
        taxed[version] = {line.split(" ")[0][1:]: line for line in lines}
    eukaryotes = {n for n, tax in fixture_rows("silva144").items() if tax.startswith("Eukaryota")}
    assert eukaryotes
    for name, line in taxed["silva144"].items():
        assert (line == taxed["silva138like"][name]) is (name not in eukaryotes)
    assert taxed["silva144"]["Zotu1"] == (
        ">Zotu1 tax=Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;"
        "Enterobacteriaceae;Escherichia-Shigella;"
    )


def test_sequence_missing_from_sina_keeps_its_record(run_add_tax, caplog):
    # ★ today: Zotu7 silently disappears from the FASTA
    with caplog.at_level(logging.WARNING):
        out = run_add_tax(fasta_text(), fixture_csv("silva144", seed=2, drop={"Zotu7"}))
    assert out == expected_taxed("silva144", missing={"Zotu7"})
    assert f">Zotu7 tax={EMPTY_7}\n" in out
    assert "Zotu7" in caplog.text


def test_sina_row_without_a_sequence_is_ignored(run_add_tax, caplog):
    # ★ today: KeyError
    with caplog.at_level(logging.WARNING):
        out = run_add_tax(
            fasta_text(), fixture_csv("silva144", extra=[sina_row("Zotu999", "Bacteria;")])
        )
    assert out == expected_taxed("silva144")
    assert "Zotu999" in caplog.text


def test_multi_line_fasta_input(run_add_tax):
    wrapped = "".join(
        f">{n}\n{s[:60]}\n{s[60:200]}\n{s[200:]}\n" for n, s in fixture_fasta().items()
    )
    assert run_add_tax(wrapped, fixture_csv("silva144")) == expected_taxed("silva144")


def test_taxed_fasta_and_table_agree(run_add_tax, tmp_path):
    run_add_tax(fasta_text(), fixture_csv("silva144", drop={"Zotu7"}))
    table = tmp_path / "ZOTUs-Table.tab"
    table.write_bytes((FIXTURE_DIR / "silva144" / "zotu_table.tab").read_bytes())
    analysis.addTax_to_table(str(table), str(tmp_path / "ZOTUs-Seqs.fasta"))
    rows = [line.split("\t") for line in table.read_text(encoding="utf-8").splitlines()]
    fasta_ids = [
        line[1:].split(" ")[0]
        for line in (tmp_path / "ZOTUs-Seqs.fasta").read_text().splitlines()[::2]
    ]
    assert [r[0] for r in rows[1:]] == fasta_ids
    assert rows[0][-1] == "Taxonomy"
    assert {r[0]: r[-1] for r in rows[1:]}["Zotu7"] == EMPTY_7


# --- the per-sample steps (processing_job) --------------------------------------------------


@pytest.fixture
def sample_run(monkeypatch, tmp_path):
    """addTax .. generate_individual_zotu_8level_outputs for sample S1, SINA and Krona replaced."""
    monkeypatch.setattr(pj, "system_sub", lambda *args, **kwargs: None)
    monkeypatch.setattr(pj, "SINA_ARB", str(tmp_path / "databases" / "SILVA.arb"))
    monkeypatch.chdir(tmp_path)

    def _run(csv_text, names):
        seqs = fixture_fasta()
        (tmp_path / "aligned_S1.csv").write_text(csv_text, encoding="utf-8")
        (tmp_path / "zotu_table_filtered.txt").write_text(
            "".join(f"{n}\t{i + 10}\n" for i, n in enumerate(names))
        )
        (tmp_path / "good_ZOTUs.fa").write_text("".join(f">{n}\n{seqs[n]}\n" for n in names))
        pj.addTax("S1")
        pj.create_final_ZOTU_table()
        pj.add_taxonomy_to_fasta()
        pj.generate_individual_zotu_8level_outputs("S1", "ktImportText")
        return tmp_path

    return _run


def final_table(folder, name="ZOTUs-table.final.tab"):
    return {
        row.split("\t")[0]: row.split("\t")[2]
        for row in (folder / name).read_text().splitlines()[1:]
    }


def test_sample_keeps_a_zotu_sina_left_out(sample_run, caplog):
    # ★ today: KeyError in create_final_ZOTU_table, the whole sample is lost
    names = list(fixture_fasta())[:20]
    with caplog.at_level(logging.WARNING):
        folder = sample_run(fixture_csv("silva144", drop={"Zotu3"}), names)
    taxonomies = final_table(folder)
    assert list(taxonomies) == names
    assert taxonomies["Zotu3"] == EMPTY_7
    assert "Zotu3" in caplog.text
    assert ">Zotu3;size=12;tax=;;;;;;" in (folder / "taxed_ZOTUs.fasta").read_text()


def test_sample_reads_quoted_commas(sample_run):
    # ★ today: the taxonomy comes from the wrong column
    rows = ['Zotu1,0,0,,99,"2024-01-01, 00:00",Bacteria;Bacillati;Bacillota;Bacilli;,x~0.9,none']
    folder = sample_run("\n".join([SINA_HEADER] + rows) + "\n", ["Zotu1"])
    assert final_table(folder)["Zotu1"] == "Bacteria;Bacillota;Bacilli;;;;"


def test_sample_with_silva_138_writes_no_8_level_files(sample_run):
    # ★ today: both files written, with the phylum as Kingdom
    folder = sample_run(fixture_csv("silva138like"), list(fixture_fasta()))
    assert not (folder / "ZOTUs-table.final-8Levels.tab").exists()
    assert not (folder / "taxed_ZOTUs-8Levels.fasta").exists()


def test_sample_with_silva_144_writes_8_level_files(sample_run):
    folder = sample_run(fixture_csv("silva144"), list(fixture_fasta()))
    eight = final_table(folder, "ZOTUs-table.final-8Levels.tab")
    rows = fixture_rows("silva144")
    for name, tax in eight.items():
        ranks = tax.split(";")
        assert len(ranks) == 8
        sina = rows[name].rstrip(";").split(";")
        if len(sina) > 1:
            assert ranks[1] == sina[1], name
    fasta = (folder / "taxed_ZOTUs-8Levels.fasta").read_text().splitlines()[::2]
    assert [line.split(";")[0][1:] for line in fasta] == list(eight)
