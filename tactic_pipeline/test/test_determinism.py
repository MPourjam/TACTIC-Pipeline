"""The same results in every run (PLAN.md step 6): usearch replaced by a stub that, like usearch
with several threads and samples pooled in finishing order, writes ties in random order."""

import random
import re
from pathlib import Path

import pytest

from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis import analysis_helper as ah

SIZE_RE = re.compile(r";size=(\d+)")
SAMPLES = ["S1", "S2", "S3", "S10", "S11", "S20"]


def read_fasta(path):
    records = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            records.append([line[1:], ""])
        else:
            records[-1][1] += line
    return records


def write_fasta(path, records):
    Path(path).write_text("".join(f">{h}\n{s}\n" for h, s in records))


def size(header):
    return int(SIZE_RE.search(header).group(1))


@pytest.fixture
def usearch(monkeypatch, tmp_path):
    """-sortbysize: by size, ties in random order. -otutab: writes state['table']."""
    state = {"rng": random.Random(0), "table": ""}

    def fake_usearch(cmd, **kwargs):
        if "-sortbysize" in cmd:
            records = read_fasta(cmd[cmd.index("-sortbysize") + 1])
            records.sort(key=lambda rec: (-size(rec[0]), state["rng"].random()))
            write_fasta(cmd[cmd.index("-fastaout") + 1], records)
        elif "-otutab" in cmd:
            Path(cmd[cmd.index("-otutabout") + 1]).write_text(state["table"])

    monkeypatch.setattr(analysis, "system_sub", fake_usearch)
    monkeypatch.chdir(tmp_path)
    return state


def test_uniques_order_is_fixed(usearch, tmp_path):
    # ★ today: tied uniques keep usearch's order, which changes between runs
    rng = random.Random(144)
    seqs = sorted({"".join(rng.choice("ACGT") for _ in range(40)) for _ in range(60)})
    sizes = [rng.choice([1, 2, 2, 3, 5, 5, 5, 8]) for _ in seqs]
    orders = set()
    for run in range(50):
        pairs = list(zip(seqs, sizes))
        random.Random(run).shuffle(pairs)  # pooled in another order: other labels, other order
        write_fasta(
            tmp_path / "derep.fasta",
            [(f"Uniq{i + 1};size={n}", s) for i, (s, n) in enumerate(pairs)],
        )
        usearch["rng"] = random.Random(1000 + run)
        sorted_file = analysis.sort_seqs(str(tmp_path / "derep.fasta"))
        orders.add(tuple((size(h), s) for h, s in read_fasta(sorted_file)))
    assert len(orders) == 1
    assert list(orders.pop()) == sorted(zip(sizes, seqs), key=lambda p: (-p[0], p[1]))


def table_text(rows, samples, rng):
    rows, samples = list(rows.items()), list(samples)
    rng.shuffle(rows)
    rng.shuffle(samples)
    cols = [SAMPLES.index(s) for s in samples]
    return (
        "#OTU ID\t"
        + "\t".join(samples)
        + "\n"
        + "".join(name + "\t" + "\t".join(values[c] for c in cols) + "\n" for name, values in rows)
    )


@pytest.mark.parametrize(
    "build, prefix", [(analysis.build_ZOTU_table, "Zotu"), (analysis.build_OTU_table, "OTU")]
)
def test_tables_are_sorted_by_number(usearch, build, prefix):
    # ★ today: rows and sample columns in usearch's order
    rows = {
        f"{prefix}{n}": [str(n * 10 + i) for i in range(len(SAMPLES))]
        for n in (1, 2, 3, 10, 11, 20, 100)
    }
    outputs = set()
    for run in range(20):
        usearch["table"] = table_text(rows, SAMPLES, random.Random(run))
        args = (
            ("raw.fasta", "seqs.fasta", 0.99)
            if build is analysis.build_ZOTU_table
            else ("raw.fasta", "seqs.fasta")
        )
        outputs.add(Path(build(*args)).read_text())
    expected = (
        "#OTU ID\t"
        + "\t".join(SAMPLES)
        + "\n"
        + "".join(f"{name}\t" + "\t".join(values) + "\n" for name, values in rows.items())
    )
    assert outputs == {expected}


def test_table_sort_keeps_taxonomy_last_and_values_as_written(tmp_path):
    table = tmp_path / "t.tab"
    table.write_text(
        "#OTU ID\tS10\tS2\tTaxonomy\nZotu10\t1.50\t0\tBacteria;;;;;;\nZotu2\t007\t3\t;;;;;;\n"
    )
    ah.sort_otu_table(str(table))
    assert (
        table.read_text()
        == "#OTU ID\tS2\tS10\tTaxonomy\nZotu2\t3\t007\t;;;;;;\nZotu10\t0\t1.50\tBacteria;;;;;;\n"
    )


def test_filtered_fasta_is_sorted_by_number(usearch, tmp_path):
    records = [(f"Zotu{n};size={50 - n}", "ACGT" * n) for n in (10, 2, 1, 30, 3, 21)]
    write_fasta(tmp_path / "zotus.fasta", records)
    analysis.filter16S("zotus.fasta", "ZOTUs-Seqs.fasta", skip=True)
    assert read_fasta(tmp_path / "ZOTUs-Seqs.fasta") == [
        list(r) for r in sorted(records, key=lambda r: int(r[0][4:].split(";")[0]))
    ]
