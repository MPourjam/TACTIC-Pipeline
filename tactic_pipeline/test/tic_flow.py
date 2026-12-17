"""
The taxonomy part of TACTIC's analysis, in the order main() runs it, on the SILVA 144 test data
(data/taxonomy_fixture), without usearch, SINA or Krona:
write_taxed_fasta -> addTax_to_table -> kingdom_lookup_for_run -> tic_pipeline (real TIClust)
-> write_8level_outputs -> remove_intermediate_files.
The OTU pipeline's inputs (every third zOTU) and TAC's outputs (which need usearch) are made
here. Used by test_tic_outputs.py and data/tic_golden/regenerate.py.
"""

import csv
import hashlib
import importlib.metadata
import io
import logging
import shutil
import subprocess
import tempfile
from pathlib import Path
from unittest import mock

from ticlust.ticlust_helper.config import tic_configs

from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis.analysis_helper import (
    kingdom_lookup_for_run,
    remove_intermediate_files,
    write_taxed_fasta,
)
from tactic_pipeline.test.conftest import FIXTURE_DIR

GOLDEN_DIR = Path(__file__).resolve().parent / "data" / "tic_golden"
GOLDEN_RUNS = {"silva138like": "rank7", "silva144": "rank8"}  # fixture version -> golden folder
NO_VERSION = "/tmp/no-silva-version"  # a DB path naming no SILVA version: SINA's CSV decides
PIPELINES = {
    "zotu": "ZOTU_Pipeline",
    "otu": "OTU_Pipeline",
    "tac": "TAC_Pipeline",
    "tic": "TIC_Pipeline",
}
TAC_SIZE = 5  # zOTUs per hand-made TAC OTU


class ListHandler(logging.Handler):
    def __init__(self):
        super().__init__()
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


def fake_krona(krona_tool, table, output_html_name):
    out = Path(table).parent / (output_html_name or "krona.html")
    out.write_text("", encoding="utf-8")
    return str(out)


def read_fasta(path) -> dict:
    """{header without '>': sequence}"""
    records = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            header = line[1:]
            records[header] = ""
        elif line:
            records[header] += line
    return records


def read_table(path) -> list:
    return [
        line.split("\t") for line in Path(path).read_text(encoding="utf-8").splitlines() if line
    ]


def _write_otu_inputs(src: Path, otu_dir: Path) -> dict:
    """The OTU pipeline's FASTA, SINA CSV and table: every third zOTU, renamed OTU<k>.
    Returns {OTU<k>: zOTU}."""
    seqs = read_fasta(src / "zotus.fasta")
    names = list(seqs)[::3]
    new_name = {name: f"OTU{k}" for k, name in enumerate(names, start=1)}
    (otu_dir / "OTUs-Seqs.fasta").write_text(
        "".join(f">{new_name[n]}\n{seqs[n]}\n" for n in names), encoding="utf-8"
    )
    with open(src / "sina.csv", newline="", encoding="utf-8") as fio:
        rows = list(csv.reader(fio))
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(rows[0])
    writer.writerows([new_name[row[0]]] + row[1:] for row in rows[1:] if row[0] in new_name)
    (otu_dir / "test_OTUs-Seqs.csv").write_text(out.getvalue(), encoding="utf-8")
    table = read_table(src / "zotu_table.tab")
    (otu_dir / "OTUs-Table.tab").write_text(
        "".join(
            "\t".join([new_name.get(row[0], row[0])] + row[1:]) + "\n"
            for row in table
            if row[0] == table[0][0] or row[0] in new_name
        ),
        encoding="utf-8",
    )
    return {otu: zotu for zotu, otu in new_name.items()}


def _write_tac_outputs(zotu_dir: Path, tac_dir: Path) -> None:
    """TAC's outputs as tac_pipeline leaves them: OTU<k> holds TAC_SIZE zOTUs, its centroid
    (listed first in Map-ZOTUs-OTUs-TAC.tab) gives sequence and taxonomy."""
    seqs = read_fasta(zotu_dir / "ZOTUs-Seqs.fasta")  # 'Zotu1 tax=...': sequence
    table = read_table(zotu_dir / "ZOTUs-Table.tab")
    header, rows = table[0], {row[0]: row for row in table[1:]}
    names = [h.split(" ")[0] for h in seqs]
    clusters = [names[i:i + TAC_SIZE] for i in range(0, len(names), TAC_SIZE)]
    fasta, table_out, map_out = [], ["\t".join(header)], []  # the map has no header line
    for k, members in enumerate(clusters, start=1):
        centroid = next(h for h in seqs if h.split(" ")[0] == members[0])
        fasta.append(f">OTU{k} {centroid.split(' ', 1)[1]}\n{seqs[centroid]}\n")
        sums = [sum(float(rows[m][i]) for m in members) for i in range(1, len(header) - 1)]
        table_out.append("\t".join([f"OTU{k}"] + [str(v) for v in sums] + [rows[members[0]][-1]]))
        map_out += [f"{m}\tOTU{k}" for m in members]
    (tac_dir / "OTUs-Seqs-TAC.fasta").write_text("".join(fasta), encoding="utf-8")
    (tac_dir / "OTUs-Table-TAC.tab").write_text("\n".join(table_out) + "\n", encoding="utf-8")
    (tac_dir / "Map-ZOTUs-OTUs-TAC.tab").write_text("\n".join(map_out) + "\n", encoding="utf-8")
    for name in ("ZOTUs-Seqs.fasta", "ZOTUs-Table.tab"):
        analysis.stage_file(str(zotu_dir / name), str(tac_dir))


def run_flow(root, version: str, threads: int = 1) -> dict:
    """Runs the flow on fixture version 'silva144' or 'silva138like' in `root`."""
    root = Path(root)
    dirs = {name: root / folder for name, folder in PIPELINES.items()}
    for folder in dirs.values():
        folder.mkdir(parents=True)
    tmp_dir = root / "tmp"  # TIClust's temporary input copy goes here
    tmp_dir.mkdir()
    src = FIXTURE_DIR / version
    zotu_dir = dirs["zotu"]
    shutil.copy(src / "zotus.fasta", zotu_dir / "ZOTUs-Seqs.fasta")
    shutil.copy(src / "sina.csv", zotu_dir / "test_ZOTUs-Seqs.csv")
    shutil.copy(src / "zotu_table.tab", zotu_dir / "ZOTUs-Table.tab")
    otu_source = _write_otu_inputs(src, dirs["otu"])
    logger = logging.getLogger(f"tactic-test-flow.{root.name}.{version}.{threads}")
    logger.setLevel(logging.DEBUG)
    handler = ListHandler()
    logger.addHandler(handler)

    with mock.patch.object(analysis, "create_krona", fake_krona), mock.patch.object(
        analysis, "POOL_SIZE", threads
    ), mock.patch.object(tempfile, "tempdir", str(tmp_dir)):
        for folder, stem in ((zotu_dir, "ZOTUs"), (dirs["otu"], "OTUs")):
            write_taxed_fasta(
                str(folder / f"{stem}-Seqs.fasta"),
                str(folder / f"test_{stem}-Seqs.csv"),
                NO_VERSION,
            )
            analysis.run_in_dir(
                folder, analysis.addTax_to_table, f"{stem}-Table.tab", f"{stem}-Seqs.fasta"
            )
        silva_144, zotu_map, otu_map, phyla = kingdom_lookup_for_run(
            str(zotu_dir / "test_ZOTUs-Seqs.csv"),
            str(dirs["otu"] / "test_OTUs-Seqs.csv"),
            NO_VERSION,
        )
        _write_tac_outputs(zotu_dir, dirs["tac"])
        staged_fasta, staged_table = (
            analysis.stage_file(str(zotu_dir / name), str(dirs["tic"]))
            for name in ("ZOTUs-Seqs.fasta", "ZOTUs-Table.tab")
        )
        analysis.run_in_dir(
            dirs["tic"],
            analysis.tic_pipeline,
            zotus_seq_fasta=staged_fasta,
            zotus_table_file=staged_table,
            tic_logger=logger,
            silva_144=silva_144,
            zotu_kingdom_map=zotu_map,
            phylum_kingdom_map=phyla,
        )
        if silva_144:
            analysis.write_8level_outputs(
                root, dirs, list(PIPELINES), zotu_map, otu_map, phyla, logger
            )
        for folder in dirs.values():
            remove_intermediate_files(str(folder))
    logger.removeHandler(handler)
    return {
        "silva_144": silva_144,
        "log": handler.messages,
        "tmp": tmp_dir,
        "dirs": dirs,
        "root": root,
        "otu_source": otu_source,
    }


def golden_files(tic_dir) -> dict:
    """{name: bytes} of the TIC folder files the golden tests compare: not the Krona stub, the
    explanation page or the staged copies of the ZOTU pipeline's files."""
    return {
        path.name: path.read_bytes()
        for path in sorted(Path(tic_dir).iterdir())
        if path.is_file()
        and path.suffix != ".html"
        and path.name not in ("ZOTUs-Seqs.fasta", "ZOTUs-Table.tab")
        and not path.name.startswith("Output files explanation")
    }


def current_versions() -> dict:
    """What decides TIClust's clusters besides TACTIC: ticlust, the vsearch inside it, pandas
    (writes TIClust's tables), and the test data (its SHA256SUMS)."""
    vsearch = subprocess.run(
        [tic_configs["VSEARCH_BIN_PATH"], "--version"], capture_output=True, text=True
    )
    return {
        "ticlust": importlib.metadata.version("ticlust"),
        # 'vsearch v2.29.3_linux_x86_64, 251.8GB RAM, 24 cores' (stdout holds the citation):
        # only the part before the comma
        "vsearch": next(
            line
            for line in (vsearch.stderr + vsearch.stdout).splitlines()
            if line.startswith("vsearch")
        ).split(",")[0],
        "pandas": importlib.metadata.version("pandas"),
        "fixture": hashlib.sha256((FIXTURE_DIR / "SHA256SUMS").read_bytes()).hexdigest(),
    }


def recorded_versions() -> dict:
    lines = (GOLDEN_DIR / "VERSIONS.txt").read_text(encoding="utf-8").splitlines()
    return dict(line.split("\t", 1) for line in lines if line and not line.startswith("#"))
