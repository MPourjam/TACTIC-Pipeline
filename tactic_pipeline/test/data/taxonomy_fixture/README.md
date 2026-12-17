# Taxonomy test data cut from SILVA 144

Made by `make_fixture.py` from `SILVA_144_SSURef_NR99_tax_silva_trunc.fasta` (MD5 `f1b5d2f6af2089c7fe3b0a32b07f7bee`), seed 144: 169 zOTUs, each a real V3-V4
amplicon with its real SILVA 144 lineage (twins excepted, see below). Do not edit by hand:
`SHA256SUMS` and `test_fixture_silva144.py` catch edits.

    python make_fixture.py --silva <path>/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta --seed 144 --out <this folder>

## How the records were made
- Amplicon between 341F `CCTACGGGNGGCWGCAG` and 785R `GACTACHVGGGTATCTAATCC` (found as its reverse complement), primers
  removed: IUPAC-aware, at most 2 mismatches per primer and none in the last 3 bases at
  the 3' end; 350-500 bases, only A, C, G, T. Records without both sites are skipped.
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
- `zotu_table.tab`: samples S1, S2, S3, S10, S11, S20; seeded log-normal counts, about a quarter zeros; one
  zOTU has reads in a single sample (`Single`); in three Merge groups the two members with the
  most reads have equal totals (`Ties`).
- `cases.tsv` lists every zOTU's case(s); a zOTU can be in several (e.g. Merge and Source).

## Records per case and group
| Case | Group | zOTUs |
|---|---|---|
| Archaea | Incertae Sedis | 1 |
| Archaea | Methanobacteriati | 1 |
| Archaea | Methanobacteriati--other | 1 |
| Archaea | Nanobdellati | 1 |
| Archaea | Promethearchaeati | 1 |
| Archaea | Thermoproteati | 1 |
| Homonym | Cronbergia | 2 |
| Homonym | UCG-001 | 2 |
| IS-last | Class | 4 |
| IS-last | Family | 4 |
| IS-last | Order | 4 |
| IS-last | Phylum | 4 |
| IS-mid | Class | 6 |
| IS-mid | Family | 6 |
| IS-mid | Kingdom | 6 |
| IS-mid | Order | 6 |
| IS-phylum | Bacillati | 1 |
| IS-phylum | Incertae Sedis | 1 |
| IS-phylum | Pseudomonadati | 1 |
| IS-phylum | Pseudomonadati--other | 1 |
| K | Bacillati | 8 |
| K | Fusobacteriati | 8 |
| K | Incertae Sedis | 8 |
| K | Pseudomonadati | 8 |
| K | Pseudomonadati--other | 8 |
| K | Thermotogati | 8 |
| LCA | Class | 4 |
| LCA | Domain | 4 |
| LCA | Family | 4 |
| LCA | Kingdom | 4 |
| LCA | Order | 4 |
| LCA | Phylum | 4 |
| Merge | 1 | 5 |
| Merge | 2 | 3 |
| Merge | 3 | 5 |
| Merge | 4 | 5 |
| Merge | 5 | 5 |
| Other | Eukaryota | 1 |
| Other | Eukaryota long | 1 |
| Other | Unclassified | 2 |
| SINA-text | --other | 2 |
| SINA-text | uncultured family | 2 |
| SINA-text | uncultured genus | 2 |
| Single | 1 | 1 |
| Source | organism | 29 |
| Ties | 1 | 2 |
| Ties | 2 | 2 |
| Ties | 3 | 2 |
| Twin-D | 1 | 2 |
| Twin-D | 2 | 2 |
| Twin-K | 1 | 2 |
| Twin-K | 2 | 2 |
| Twin-K | 3 | 2 |
