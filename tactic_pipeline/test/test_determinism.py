"""The same results in every run (PLAN.md step 6): usearch replaced by a stub that, like usearch
with several threads and samples pooled in finishing order, writes ties in random order."""

import random
import re
from pathlib import Path

import pytest

from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis import analysis_helper as ah
from tactic_pipeline.test.conftest import FIXTURE_DIR, fixture_fasta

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


# The image's usearch, else the repository's copy (binaries/ is gitignored, so only by hand)
USEARCH = next((path for path in (
    Path(analysis.USEARCH_11_BIN),
    Path(__file__).resolve().parents[2] / "binaries" / Path(analysis.USEARCH_11_BIN).name,
) if path.is_file()), None)

RESULT_FILES = [
    "ZOTU/ZOTUs-Seqs.fasta", "ZOTU/ZOTUs-Table.tab", "OTU/OTUs-Seqs.fasta", "OTU/OTUs-Table.tab",
    "TAC/cluster_centroids.fasta",
]


def write_sample_uniques(root):
    """Each fixture sample's reads as preprocessing leaves them: sorted.fasta with sizes."""
    seqs = fixture_fasta()
    lines = (FIXTURE_DIR / "silva144" / "zotu_table.tab").read_text().splitlines()
    samples = lines[0].split("\t")[1:]
    rows = [line.split("\t") for line in lines[1:]]
    dirs = {}
    for col, sample in enumerate(samples, start=1):
        counts = sorted(
            ((int(row[col]), row[0]) for row in rows if int(row[col])), key=lambda c: -c[0])
        dirs[sample] = root / f"{sample}__processed"
        dirs[sample].mkdir(parents=True)
        (dirs[sample] / analysis.DEREP_FILE_NAME).write_text(
            "".join(f">{zotu};size={n}\n{seqs[zotu]}\n" for n, zotu in counts))
    return dirs


def usearch_run(root, sample_dirs, order):
    """main's steps from pooling to the ZOTU, OTU and TAC files (no SINA, no 16S filter)."""
    shared, zotu_dir, otu_dir, tac_dir = (root / name for name in ("Shared", "ZOTU", "OTU", "TAC"))
    map_lines = [[sample, "", "", "", str(sample_dirs[sample])] for sample in order]
    analysis.run_in_dir(shared, analysis.gather_samples_files, map_lines, analysis.DEREP_FILE_NAME)
    derep = analysis.run_in_dir(shared, analysis.dereplication, analysis.DEREP_FILE_NAME, False)
    uniques = str(shared / analysis.run_in_dir(shared, analysis.sort_seqs, derep))
    reads = str(shared / analysis.DEREP_FILE_NAME)

    def zotus():
        analysis.clusterZOTUs(uniques, 2)
        fasta = analysis.filter16S("zotus.fasta", "ZOTUs-Seqs.fasta", skip=True)
        table = analysis.build_ZOTU_table(reads, fasta, 0.99)
        analysis.filter_otus_by_abundance(0.0025, table, fasta, with_taxonomy=False,
                                          sample_wise_corr_flag=False)

    def otus():
        analysis.clusterOTUs(uniques, minsize=8)
        fasta = analysis.filter16S("otus1.fa", "OTUs-Seqs.fasta", skip=True)
        table = analysis.build_OTU_table(reads, fasta)
        analysis.filter_otus_by_abundance(0.0025, table, fasta, with_taxonomy=False,
                                          sample_wise_corr_flag=False)

    analysis.run_in_dir(zotu_dir, zotus)
    analysis.run_in_dir(otu_dir, otus)
    staged = analysis.stage_file(str(zotu_dir / "ZOTUs-Seqs.fasta"), str(tac_dir))
    uc_file, _ = analysis.run_in_dir(tac_dir, analysis.uclust, staged)
    files = {name: (root / name).read_bytes() for name in RESULT_FILES}
    hits = [line.split("\t") for line in Path(uc_file).read_text().splitlines() if line[0] == "H"]
    files["TAC members"] = sorted((hit[8], hit[9]) for hit in hits)
    return files


@pytest.mark.usearch
@pytest.mark.skipif(USEARCH is None, reason="needs binaries/usearch11")
def test_usearch_gives_the_same_files_for_every_order_and_thread_count(tmp_path, monkeypatch):
    # I6: about 5 minutes (cluster_otus); with the ordering fixes switched off every run differs,
    # even the same order at 1 and 8 threads, and the OTU count changes (134 or 135)
    monkeypatch.setattr(analysis, "USEARCH_11_BIN", str(USEARCH))
    sample_dirs = write_sample_uniques(tmp_path / "samples")
    samples = list(sample_dirs)
    orders = [samples] + [random.Random(seed).sample(samples, len(samples)) for seed in range(5)]
    runs = {}
    for i, order in enumerate(orders):
        for threads in (1, 8):
            monkeypatch.setattr(analysis, "POOL_SIZE", threads)
            runs[(i, threads)] = usearch_run(tmp_path / f"order{i}_t{threads}", sample_dirs, order)
    first = runs[(0, 1)]
    assert first["ZOTU/ZOTUs-Seqs.fasta"].count(b">") > 100
    differ = {
        run: [name for name in first if files[name] != first[name]] for run, files in runs.items()}
    assert {run: names for run, names in differ.items() if names} == {}
