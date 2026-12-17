#!/usr/bin/env python3
"""
Makes TACTIC's taxonomy test data from the SILVA 144 NR99 FASTA
(SILVA_144_SSURef_NR99_tax_silva_trunc.fasta): real V3-V4 amplicons with their real SILVA
lineages, picked for the test cases listed in README.md.

    python make_fixture.py --silva <SILVA 144 FASTA> --seed 144 --out <this folder>

The same FASTA and seed give byte-identical files. Stops with an error if a case cannot get
its minimum number of records.
"""

import argparse
import csv
import hashlib
import io
import random
import re
import sys
from pathlib import Path

FWD_PRIMER = "CCTACGGGNGGCWGCAG"  # 341F
REV_PRIMER = "GACTACHVGGGTATCTAATCC"  # 785R, found as its reverse complement
MAX_MISMATCHES = 2  # per primer
CLAMP = 3  # no mismatch in the last 3 bases at the primer's 3' end
AMPLICON_LEN = (350, 500)  # primers removed
IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}
REV_SITE = REV_PRIMER.translate(str.maketrans("ACGTRYKMBDHVNSW", "TGCAYRMKVHDBNSW"))[::-1]
SINA_HEADER = (
    "name,align_cutoff_head_slv,align_cutoff_tail_slv,align_filter_slv,align_quality_slv,"
    "aligned_slv,lca_tax_slv,nearest_slv,turn"
)
SAMPLES = ["S1", "S2", "S3", "S10", "S11", "S20"]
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
RANKS = ["Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus"]
# Names TIClust does not count as known (ticlust.Taxonomy.invalid_tax_rgx)
NOT_A_NAME = re.compile(
    r"uncultured|unclassified|metagenome|unidentified|unknown|unking|unphyl|unorder|unclass|"
    r"unfamily|ungenus|unspec|incertae",
    re.IGNORECASE,
)
# Genera with many records; Merge groups come from the first five that have one
MERGE_GENERA = [
    "Bacteroides",
    "Blautia",
    "Streptococcus",
    "Faecalibacterium",
    "Escherichia-Shigella",
    "Bifidobacterium",
    "Prevotella",
    "Staphylococcus",
    "Pseudomonas",
    "Akkermansia",
]


def is_name(rank: str) -> bool:
    return bool(rank) and not NOT_A_NAME.search(rank)


def site_mismatches(seq: str, pos: int, site: str) -> int:
    return sum(base not in IUPAC[code] for base, code in zip(seq[pos:pos + len(site)], site))


def find_site(seq: str, site: str, clamp_at_end: bool, start: int = 0) -> int:
    """First position >= start where `site` matches; its 3' clamp (plain bases) matches
    exactly."""
    offset = len(site) - CLAMP if clamp_at_end else 0
    clamp = site[offset:offset + CLAMP]
    hit = seq.find(clamp, start + offset)
    while hit != -1:
        pos = hit - offset
        if pos + len(site) <= len(seq) and site_mismatches(seq, pos, site) <= MAX_MISMATCHES:
            return pos
        hit = seq.find(clamp, hit + 1)
    return -1


def cut_amplicon(seq: str) -> str:
    fwd = find_site(seq, FWD_PRIMER, clamp_at_end=True)
    if fwd < 0:
        return ""
    start = fwd + len(FWD_PRIMER)
    rev = find_site(seq, REV_SITE, clamp_at_end=False, start=start)
    amplicon = seq[start:rev] if rev >= 0 else ""
    if not AMPLICON_LEN[0] <= len(amplicon) <= AMPLICON_LEN[1] or set(amplicon) - set("ACGT"):
        return ""
    return amplicon


def index_silva(silva_path: Path):
    """[(offset of the record's first sequence line, accession, ranks, organism)], file order."""
    records = []
    offset = 0
    with open(silva_path, "rb") as fio:
        for line in fio:
            offset += len(line)
            if line.startswith(b">"):
                accession, _, lineage = (
                    line[1:].decode("utf-8", "replace").rstrip("\r\n").partition(" ")
                )
                fields = lineage.split(";")
                records.append((offset, accession, fields[:-1], fields[-1]))
    return records


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as fio:
        for chunk in iter(lambda: fio.read(1 << 22), b""):
            digest.update(chunk)
    return digest.hexdigest()


class Picker:
    def __init__(self, silva_path: Path, seed: int):
        self.rng = random.Random(seed)
        self.records = index_silva(silva_path)
        self.fio = open(silva_path, "rb")
        self.seen = set()  # amplicons already used: a zOTU is a unique sequence
        self.picked = []  # dicts, in pick order
        self.avoid_genera = set()

    def amplicon(self, rec_ind: int) -> str:
        self.fio.seek(self.records[rec_ind][0])
        parts = []
        for line in self.fio:
            if line.startswith(b">"):
                break
            parts.append(line.strip())
        return cut_amplicon(b"".join(parts).decode().upper().replace("U", "T"))

    def candidates(self, test) -> list:
        found = [ind for ind, (_, _, ranks, org) in enumerate(self.records) if test(ranks, org)]
        self.rng.shuffle(found)
        return found

    def add(self, rec_ind, amplicon, case, group, lineage, source=False, note=""):
        _, accession, ranks, organism = self.records[rec_ind]
        self.seen.add(amplicon)
        entry = {
            "accession": accession,
            "amplicon": amplicon,
            "lineage": list(lineage),
            "organism": organism,
            "source": source,
            "cases": [(case, group, note)],
        }
        self.picked.append(entry)
        return entry

    def pick(self, case, group, n, test, cut=None, note=""):
        """n records passing `test`; `cut` keeps that many ranks (SINA's lowest common ancestor)."""
        got = []
        for ind in self.candidates(test):
            ranks = self.records[ind][2]
            if len(ranks) > 6 and ranks[6] in self.avoid_genera:
                continue
            amplicon = self.amplicon(ind)
            if not amplicon or amplicon in self.seen:
                continue
            lineage = ranks[:cut] if cut else ranks
            got.append(self.add(ind, amplicon, case, group, lineage, note=note))
            if len(got) == n:
                return got
        sys.exit(f"Case {case} / {group}: only {len(got)} of {n} records found")


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def pick_merge_groups(picker: Picker, n_groups: int = 5):
    """Groups of 3-5 records of one genus: same lineage, same amplicon length, 1-5 differences."""
    groups = []
    for genus in MERGE_GENERA:
        found = []
        for ind in picker.candidates(lambda r, o, g=genus: len(r) == 7 and r[6] == g)[:600]:
            amplicon = picker.amplicon(ind)
            if amplicon and amplicon not in picker.seen and amplicon not in {a for _, a in found}:
                found.append((ind, amplicon))
        buckets = {}
        for ind, amplicon in found:
            key = (";".join(picker.records[ind][2]), len(amplicon))
            buckets.setdefault(key, []).append((ind, amplicon))
        group = []
        for key in sorted(buckets, key=lambda k: (-len(buckets[k]), k)):
            members = buckets[key]
            for seed_ind, seed_amp in members:
                group = [(seed_ind, seed_amp)]
                for ind, amplicon in members:
                    if len(group) == 5:
                        break
                    if all(0 < hamming(amplicon, other) <= 5 for _, other in group):
                        group.append((ind, amplicon))
                if len(group) >= 3:
                    break
            if len(group) >= 3:
                break
        if len(group) < 3:
            continue
        number = len(groups) + 1
        entries = [
            picker.add(
                ind, amp, "Merge", str(number), picker.records[ind][2], note=f"genus {genus}"
            )
            for ind, amp in group
        ]
        groups.append(entries)
        picker.avoid_genera.add(genus)
        if len(groups) == n_groups:
            return groups
    sys.exit(f"Case Merge: only {len(groups)} of {n_groups} groups found")


def make_twin(picker: Picker, base: dict, case: str, group: str, lineage: list, note: str) -> dict:
    seq = list(base["amplicon"])
    for pos in sorted(picker.rng.sample(range(20, len(seq) - 20), 2)):
        seq[pos] = picker.rng.choice([b for b in "ACGT" if b != seq[pos]])
    amplicon = "".join(seq)
    assert amplicon not in picker.seen
    picker.seen.add(amplicon)
    twin = {
        "accession": base["accession"] + "-twin",
        "amplicon": amplicon,
        "lineage": lineage,
        "organism": base["organism"],
        "source": False,
        "cases": [(case, group, note)],
    }
    picker.picked.append(twin)
    return twin


def lca_string(entry: dict, silva_144: bool) -> str:
    lineage = list(entry["lineage"])
    if lineage == ["Unclassified"]:
        return "Unclassified;"
    if not silva_144 and lineage[0] in ("Bacteria", "Archaea"):
        return ";".join(lineage[:1] + lineage[2:]) + ";"
    if silva_144 and entry["source"]:
        lineage.append(entry["organism"])
    return ";".join(lineage) + ";"


def make_counts(picker: Picker, entries: list, merge_groups: list):
    rng = picker.rng
    for entry in entries:
        counts = [
            0 if rng.random() < 0.25 else 1 + int(rng.lognormvariate(3.0, 1.3)) for _ in SAMPLES
        ]
        if not any(counts):
            counts[0] = 1 + int(rng.lognormvariate(3.0, 1.3))
        entry["counts"] = counts
    single = rng.choice(entries)
    keep = rng.randrange(len(SAMPLES))
    single["counts"] = [c if i == keep else 0 for i, c in enumerate(single["counts"])]
    single["counts"][keep] = single["counts"][keep] or 7
    single["cases"].append(("Single", "1", f"reads only in {SAMPLES[keep]}"))
    for number, group in enumerate(merge_groups[:3], start=1):
        top = max(group, key=lambda e: sum(e["counts"]))
        other = next(e for e in group if e is not top and e is not single)
        other["counts"] = list(top["counts"])
        for entry in (top, other):
            entry["cases"].append(("Ties", str(number), "most reads, equal totals"))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--silva", required=True, type=Path, help="SILVA 144 NR99 FASTA")
    parser.add_argument("--seed", type=int, default=144)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()

    picker = Picker(args.silva, args.seed)

    def full(r, o):
        return r[:1] == ["Bacteria"] and len(r) == 7

    merge_groups = pick_merge_groups(picker)
    for kingdom in BACTERIAL_KINGDOMS:
        picker.pick("K", kingdom, 8, lambda r, o, k=kingdom: full(r, o) and r[1] == k)
    for ind in (1, 3, 4, 5):  # Incertae Sedis followed by a known name
        picker.pick(
            "IS-mid",
            RANKS[ind],
            6,
            lambda r, o, i=ind: full(r, o) and r[i] == IS and is_name(r[i + 1]),
        )
    for ind in (2, 3, 4, 5):  # Incertae Sedis with nothing known after it
        picker.pick(
            "IS-last",
            RANKS[ind],
            4,
            lambda r, o, i=ind: full(r, o)
            and r[i] == IS
            and is_name(r[i - 1])
            and not any(is_name(x) for x in r[i:]),
        )
    for kingdom in ("Pseudomonadati", "Pseudomonadati--other", "Bacillati", IS):
        picker.pick(
            "IS-phylum", kingdom, 1, lambda r, o, k=kingdom: full(r, o) and r[1] == k and r[2] == IS
        )
    # SILVA 144 has no 'uncultured' rank names; SILVA <= 138 writes them for unnamed families
    # and genera
    for first_ind, group in ((6, "uncultured genus"), (5, "uncultured family")):
        for entry in picker.pick(
            "SINA-text", group, 2, lambda r, o: full(r, o) and all(is_name(x) for x in r)
        ):
            entry["lineage"][first_ind:] = ["uncultured"] * (7 - first_ind)
            entry["cases"][0] = ("SINA-text", group, "made up: renamed as SILVA <= 138 writes it")
    picker.pick(
        "SINA-text",
        "--other",
        2,
        lambda r, o: full(r, o) and any(x.endswith("--other") for x in r[2:]),
    )

    def named_to(r, n):
        return all(is_name(x) for x in r[:n])

    picker.pick("LCA", "Domain", 4, full, cut=1)
    for kingdom, n in (("Bacillati", 2), ("Pseudomonadati", 1), ("Fusobacteriati", 1)):
        picker.pick("LCA", "Kingdom", n, lambda r, o, k=kingdom: full(r, o) and r[1] == k, cut=2)
    for ind in (2, 3, 4, 5):
        picker.pick(
            "LCA", RANKS[ind], 4, lambda r, o, i=ind: full(r, o) and named_to(r, i + 1), cut=ind + 1
        )
    for kingdom in ARCHAEAL_KINGDOMS:
        picker.pick("Archaea", kingdom, 1, lambda r, o, k=kingdom: r[:2] == ["Archaea", k])
    # Of 247,096 eukaryotic records only 135 give a 341F/785R amplicon, one of them with 8+ ranks
    picker.pick("Other", "Eukaryota long", 1, lambda r, o: r[:1] == ["Eukaryota"] and len(r) >= 8)
    picker.pick("Other", "Eukaryota", 1, lambda r, o: r[:1] == ["Eukaryota"] and len(r) < 8)
    for entry in picker.pick("Other", "Unclassified", 2, lambda r, o: r[:1] == ["Eukaryota"]):
        entry["lineage"] = ["Unclassified"]
        entry["cases"][0] = (
            "Other",
            "Unclassified",
            "SINA's 'Unclassified;' on a Eukaryota sequence",
        )
    for genus in ("UCG-001", "Cronbergia"):
        families = sorted({r[5] for _, _, r, _ in picker.records if len(r) == 7 and r[6] == genus})
        if len(families) != 2:
            sys.exit(f"Case Homonym: genus {genus} is in {len(families)} families, expected 2")
        for family in families:
            picker.pick(
                "Homonym",
                genus,
                1,
                lambda r, o, g=genus, f=family: full(r, o) and r[5:7] == [f, g],
                note=f"family {family}",
            )
    # Twins: a Kingdom-only zOTU and a copy with 2 point changes, labelled differently
    twin_bases = [
        ("Twin-K", "Bacillati", "Pseudomonadati"),
        ("Twin-K", "Pseudomonadati", "Bacillati"),
        ("Twin-K", "Fusobacteriati", "Bacillati"),
        ("Twin-D", "Bacillati", None),
        ("Twin-D", "Pseudomonadati--other", None),
    ]
    for number, (case, kingdom, twin_kingdom) in enumerate(twin_bases, start=1):
        group = str(number if case == "Twin-K" else number - 3)
        base = picker.pick(
            case,
            group,
            1,
            lambda r, o, k=kingdom: full(r, o) and r[1] == k,
            cut=2,
            note=f"Kingdom-only {kingdom}",
        )[0]
        label = ["Bacteria", twin_kingdom] if twin_kingdom else ["Bacteria"]
        make_twin(picker, base, case, group, label, ";".join(label))

    # Source: SINA's 8th entry (the organism name) in one row of five, and in at least one row
    # whose organism looks like a species of its genus and one 'uncultured bacterium'
    full_rows = [e for e in picker.picked if len(e["lineage"]) == 7]
    for entry in full_rows[::5]:
        entry["source"] = True
    for test in (
        lambda e: e["organism"].split(" ")[0] == e["lineage"][6] and " " in e["organism"],
        lambda e: e["organism"] == "uncultured bacterium",
    ):
        match = next((e for e in full_rows if test(e)), None)
        if match is None:
            sys.exit("Case Source: no row with a species-like or 'uncultured bacterium' organism")
        match["source"] = True
    for entry in full_rows:
        if entry["source"]:
            entry["cases"].append(("Source", "organism", entry["organism"]))

    entries = list(picker.picked)
    picker.rng.shuffle(entries)
    for number, entry in enumerate(entries, start=1):
        entry["id"] = f"Zotu{number}"
    for entry in entries:  # name the base in each twin's note
        for i, (case, group, note) in enumerate(entry["cases"]):
            if entry["accession"].endswith("-twin") and case.startswith("Twin"):
                base = next(e for e in entries if e["accession"] == entry["accession"][:-5])
                entry["cases"][i] = (
                    case,
                    group,
                    f"twin of {base['id']} (2 changes), labelled {note}",
                )
    make_counts(picker, entries, merge_groups)
    entries.sort(key=lambda e: int(e["id"][4:]))

    write_outputs(args, entries)


def write_outputs(args, entries):
    out = args.out
    files = {}
    fasta = "".join(f">{e['id']}\n{e['amplicon']}\n" for e in entries)
    table = (
        "#OTU ID\t"
        + "\t".join(SAMPLES)
        + "\n"
        + "".join(e["id"] + "\t" + "\t".join(str(c) for c in e["counts"]) + "\n" for e in entries)
    )
    for version, silva_144 in (("silva144", True), ("silva138like", False)):
        sina = io.StringIO()
        writer = csv.writer(sina, lineterminator="\n")
        writer.writerow(SINA_HEADER.split(","))
        for e in entries:  # csv quotes an organism name with a comma, as SINA does
            writer.writerow(
                [
                    e["id"],
                    0,
                    0,
                    "",
                    99,
                    "2024-01-01 00:00:00",
                    lca_string(e, silva_144),
                    e["accession"].replace("-twin", "") + "~0.995",
                    "none",
                ]
            )
        files[f"{version}/zotus.fasta"] = fasta
        files[f"{version}/sina.csv"] = sina.getvalue()
        files[f"{version}/zotu_table.tab"] = table
    files["cases.tsv"] = "zotu_id\tcase\tgroup\tsilva_accession\tnote\n" + "".join(
        f"{e['id']}\t{case}\t{group}\t{e['accession']}\t{note}\n"
        for e in entries
        for case, group, note in e["cases"]
    )
    per_case = {}
    for e in entries:
        for case, group, _ in e["cases"]:
            per_case[(case, group)] = per_case.get((case, group), 0) + 1
    files["README.md"] = README.format(
        silva=args.silva.name,
        md5=file_md5(args.silva),
        seed=args.seed,
        n=len(entries),
        fwd=FWD_PRIMER,
        rev=REV_PRIMER,
        mism=MAX_MISMATCHES,
        clamp=CLAMP,
        lo=AMPLICON_LEN[0],
        hi=AMPLICON_LEN[1],
        cases="\n".join(f"| {c} | {g} | {n} |" for (c, g), n in sorted(per_case.items())),
    )
    for rel, text in files.items():
        (out / rel).parent.mkdir(parents=True, exist_ok=True)
        (out / rel).write_text(text, encoding="utf-8")
    sums = "".join(
        f"{hashlib.sha256(files[rel].encode()).hexdigest()}  {rel}\n" for rel in sorted(files)
    )
    (out / "SHA256SUMS").write_text(sums, encoding="utf-8")
    print(f"{len(entries)} zOTUs written to {out}")


README = """# Taxonomy test data cut from SILVA 144

Made by `make_fixture.py` from `{silva}` (MD5 `{md5}`), seed {seed}: {n} zOTUs, each a real V3-V4
amplicon with its real SILVA 144 lineage (twins excepted, see below). Do not edit by hand:
`SHA256SUMS` and `test_fixture_silva144.py` catch edits.

    python make_fixture.py --silva <path>/{silva} --seed {seed} --out <this folder>

## How the records were made
- Amplicon between 341F `{fwd}` and 785R `{rev}` (found as its reverse complement), primers
  removed: IUPAC-aware, at most {mism} mismatches per primer and none in the last {clamp} bases at
  the 3' end; {lo}-{hi} bases, only A, C, G, T. Records without both sites are skipped.
  Identical amplicons are kept once.
- Records are picked per case with `random.Random(seed)` among all records that fit.
- `sina.csv` imitates SINA's `--meta-fmt csv` output (its real header; `lca_tax_slv` is the
  7th column): `Domain;Kingdom;Phylum;Class;Order;Family;Genus;`. One row in five (and at least
  one species-like and one `uncultured bacterium` name) also has the organism name as SINA
  144's 8th entry. LCA rows are cut after the given rank, as SINA's lowest common ancestor.
- Twins (`Twin-K`, `Twin-D`) are made up: a copy of a Kingdom-only zOTU with 2 point changes,
  labelled with another Kingdom (`Twin-K`) or Domain only (`Twin-D`).
- `silva138like/` holds the same records with the Kingdom and the 8th entry removed from every
  bacterial and archaeal row (SILVA <= 138 structure); eukaryotic rows stay whole.
- `zotu_table.tab`: samples {samples}; seeded log-normal counts, about a quarter zeros; one
  zOTU has reads in a single sample (`Single`); in three Merge groups the two members with the
  most reads have equal totals (`Ties`).
- `cases.tsv` lists every zOTU's case(s); a zOTU can be in several (e.g. Merge and Source).

## Records per case and group
| Case | Group | zOTUs |
|---|---|---|
{cases}
""".replace("{samples}", ", ".join(SAMPLES))


if __name__ == "__main__":
    main()
