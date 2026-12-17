from pathlib import Path
from ticlust import TICAnalysis

from tactic_pipeline.analysis import analysis
from tactic_pipeline.analysis.analysis import (
    addTax_to_table,
    cleanup as analysis_cleanup,
    tic_pipeline,
)
from tactic_pipeline.analysis.analysis_helper import (
    build_cluster_id_kingdom_map,
    build_kingdom_lookup_from_sina_csv,
    detect_silva_version,
    ensure_7level_semicolons_in_fasta,
    ensure_7level_semicolons_in_table,
    finish_tic_outputs,
    format_taxonomy_levels,
    generate_kingdom_enriched_pipeline_outputs,
    has_fasta_records,
    is_silva_144_or_newer,
    parse_sina_taxonomy,
    prepare_picrust2_input,
    restore_kingdom_in_taxonomy,
    write_taxonomy_levels_readme,
)


def test_detect_silva_version_and_is_silva_144_or_newer(tmp_path):
    assert detect_silva_version("/databases/SILVA/144") == (144,)
    assert detect_silva_version("/databases/SILVA/144/SILVA.arb") == (144,)
    assert detect_silva_version("/databases/SILVA/138.2") == (138, 2)
    assert detect_silva_version("/tmp/custom_db") is None

    assert is_silva_144_or_newer("/databases/SILVA/144") is True
    assert is_silva_144_or_newer("/databases/SILVA/138.2") is False

    # Fallback content-based detection when path has no version
    v144_samples = [
        "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;metagenome;",
    ]
    v144_other_samples = [
        "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Odoribacteraceae;Odoribacter;",
    ]
    v138_samples = [
        "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;",
    ]
    assert is_silva_144_or_newer("/tmp/custom_db", sample_taxonomies=v144_samples) is True
    assert is_silva_144_or_newer("/tmp/custom_db", sample_taxonomies=v144_other_samples) is True
    assert is_silva_144_or_newer("/tmp/custom_db", sample_taxonomies=v138_samples) is False


def test_parse_sina_taxonomy_pre144_and_144_plus():
    # Pre-144 (6 ranks from SINA -> 7 levels, 6 semicolons)
    raw_138 = "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;"
    tax_138, dom_138, kng_138 = parse_sina_taxonomy(raw_138, is_v144_plus=False)
    assert tax_138 == "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;"
    assert tax_138.count(";") == 6
    assert len(tax_138.split(";")) == 7
    assert dom_138 == "Bacteria"
    assert kng_138 == ""

    # SILVA 144 with 8th source level (metagenome) and -ati kingdom
    raw_144 = (
        "Bacteria;Bacillati;Clostridiota;Clostridia;"
        "Acetivibrionales;Lachnospiraceae;Incertae Sedis;metagenome"
    )
    tax_144, dom_144, kng_144 = parse_sina_taxonomy(raw_144, is_v144_plus=True)
    assert tax_144 == "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;"
    assert tax_144.count(";") == 6
    assert len(tax_144.split(";")) == 7
    assert dom_144 == "Bacteria"
    assert kng_144 == "Bacillati"

    # SILVA 144 with --other kingdom and trailing semicolon
    raw_144_other = (
        "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;"
        "Bacteroidales;Odoribacteraceae;Odoribacter;"
    )
    tax_other, dom_other, kng_other = parse_sina_taxonomy(raw_144_other, is_v144_plus=True)
    assert tax_other == "Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Odoribacteraceae;Odoribacter;"
    assert tax_other.count(";") == 6
    assert len(tax_other.split(";")) == 7
    assert dom_other == "Bacteria"
    assert kng_other == "Pseudomonadati--other"

    # Empty / unclassified
    empty_tax, _, _ = parse_sina_taxonomy("", is_v144_plus=True)
    assert empty_tax == ";;;;;;"
    assert empty_tax.count(";") == 6
    assert len(empty_tax.split(";")) == 7


def test_restore_kingdom_in_7level_and_8level_outputs(tmp_path):
    sina_csv = tmp_path / "test_ZOTUs-Seqs.csv"
    sina_csv.write_text(
        "name,full_name,align_quality_slv,align_ident_slv,align_score_slv,lca_tax_embl_ebi_ena,lca_tax_slv\n"
        "Zotu1,Zotu1,100,99.5,1.0,,Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;metagenome;\n"
        "Zotu2,Zotu2,100,99.1,1.0,,Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Odoribacteraceae;Odoribacter;\n"
        "Zotu3,Zotu3,100,95.0,1.0,,Bacteria;Fusobacteriati;;;;;;\n"
        "Zotu4,Zotu4,100,80.0,1.0,,Unclassified;\n",
        encoding="utf-8",
    )

    seq_k_map, phylum_k_map = build_kingdom_lookup_from_sina_csv(str(sina_csv))
    assert seq_k_map["Zotu1"] == "Bacillati"
    assert seq_k_map["Zotu2"] == "Pseudomonadati--other"
    assert seq_k_map["Zotu3"] == "Fusobacteriati"
    assert phylum_k_map[("Bacteria", "Clostridiota")] == "Bacillati"
    assert phylum_k_map[("Bacteria", "Bacteroidota")] == "Pseudomonadati--other"

    # 7-level restoration for ZOTU/OTU (Domain..Genus, 6 semicolons)
    zotu1_classic = "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis;"
    zotu1_7lvl = restore_kingdom_in_taxonomy(
        zotu1_classic,
        seq_id="Zotu1",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert zotu1_7lvl == "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Incertae Sedis"
    assert zotu1_7lvl.count(";") == 6
    assert len(zotu1_7lvl.split(";")) == 7

    # Kingdom-only classified ZOTU3 restored via seq_id map
    zotu3_classic = "Bacteria;;;;;;"
    zotu3_7lvl = restore_kingdom_in_taxonomy(
        zotu3_classic,
        seq_id="Zotu3",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert zotu3_7lvl == "Bacteria;Fusobacteriati;;;;;"
    assert zotu3_7lvl.count(";") == 6
    assert len(zotu3_7lvl.split(";")) == 7

    # 8-level restoration for TIC SOTU (Domain..SOTU, 7 semicolons)
    sotu_map_file = tmp_path / "Map-SOTU-ZOTU.tab"
    sotu_map_file.write_text(
        "SOTU\tZOTU\n"
        "SOTU101\tZotu1\n"
        "SOTU201\tZotu2\n",
        encoding="utf-8",
    )
    tic_k_map = build_cluster_id_kingdom_map(str(sotu_map_file), seq_k_map)
    sotu1_classic = "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;GOTU101;SOTU101"
    sotu1_8lvl = restore_kingdom_in_taxonomy(
        sotu1_classic,
        seq_id="SOTU101",
        seq_kingdom_map=tic_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=8,
    )
    assert sotu1_8lvl == (
        "Bacteria;Bacillati;Clostridiota;Clostridia;"
        "Acetivibrionales;Lachnospiraceae;GOTU101;SOTU101"
    )
    assert sotu1_8lvl.count(";") == 7
    assert len(sotu1_8lvl.split(";")) == 8

    # TIClust 2.x unknown Domain -> NA-Domain;NA-Kingdom;... (7 semicolons)
    na_classic = "NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
    na_8lvl = restore_kingdom_in_taxonomy(
        na_classic,
        seq_id="Zotu4",
        seq_kingdom_map=tic_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=8,
    )
    assert na_8lvl == "NA-Domain;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
    assert na_8lvl.count(";") == 7
    assert len(na_8lvl.split(";")) == 8


def test_tic_analysis_and_dual_output_generation_with_silva_144(tmp_path):
    zotu_dir = tmp_path / "ZOTU_Pipeline"
    tic_dir = tmp_path / "TIC_Pipeline"
    zotu_dir.mkdir()
    tic_dir.mkdir()

    # Simulate SILVA 144 SINA output and stripped 7-level ZOTU files
    sina_csv = zotu_dir / "test_ZOTUs-Seqs.csv"
    sina_csv.write_text(
        "name,full_name,align_quality_slv,align_ident_slv,align_score_slv,lca_tax_embl_ebi_ena,lca_tax_slv\n"
        "Zotu1,Zotu1,100,99.5,1.0,,Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;metagenome;\n"
        "Zotu2,Zotu2,100,99.1,1.0,,Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;\n",
        encoding="utf-8",
    )
    seq_k_map, phylum_k_map = build_kingdom_lookup_from_sina_csv(str(sina_csv))

    tax1, _, _ = parse_sina_taxonomy(
        "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;metagenome;",
        is_v144_plus=True,
    )
    tax2, _, _ = parse_sina_taxonomy(
        "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;",
        is_v144_plus=True,
    )

    seq1 = "TACGTAGGGGGCAAGCGTTATCCGGATTTACTGGGTGTAAAGGGAGCGTAGACGG"
    seq2 = "TGAGGAAGGTCCCCCACATTGGAACTGAGACACGGTCCAAACTCCTACGGGAGGC"

    zotu_fasta = zotu_dir / "ZOTUs-Seqs.fasta"
    zotu_fasta.write_text(
        f">Zotu1 tax={tax1}\n{seq1}\n"
        f">Zotu2 tax={tax2}\n{seq2}\n",
        encoding="utf-8",
    )
    zotu_table = zotu_dir / "ZOTUs-Table.tab"
    zotu_table.write_text(
        "#OTU ID\tSampleA\tSampleB\n"
        "Zotu1\t100.0\t50.0\n"
        "Zotu2\t20.0\t80.0\n",
        encoding="utf-8",
    )
    addTax_to_table(str(zotu_table), str(zotu_fasta))

    # Generate 8-level outputs for ZOTU_Pipeline (down to species, with empty 8th level)
    generate_kingdom_enriched_pipeline_outputs(
        str(zotu_dir),
        target_levels=8,
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
    )
    assert (zotu_dir / "ZOTUs-Table-8Levels.tab").is_file()
    assert (zotu_dir / "ZOTUs-Seqs-8Levels.fasta").is_file()
    zotu_8lvl_text = (zotu_dir / "ZOTUs-Table-8Levels.tab").read_text(encoding="utf-8")
    assert "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;" in zotu_8lvl_text
    assert "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;" in zotu_8lvl_text

    # Stage into TIC_Pipeline and run TICAnalysis directly
    staged_fasta = tic_dir / "ZOTUs-Seqs.fasta"
    staged_table = tic_dir / "ZOTUs-Table.tab"
    staged_fasta.write_text(zotu_fasta.read_text(encoding="utf-8"), encoding="utf-8")
    staged_table.write_text(zotu_table.read_text(encoding="utf-8"), encoding="utf-8")

    tic_analysis = TICAnalysis(
        taxed_fasta_file_path=staged_fasta,
        zotu_table_file=staged_table,
    )
    tic_analysis.run(threads=1)
    finish_tic_outputs(tic_analysis)  # what tic_pipeline runs after TIClust
    for item in list(tic_analysis.tic_wd.iterdir()):
        item.rename(tic_dir / item.name)
    tic_analysis.tic_wd.rmdir()

    tic_k_map = build_cluster_id_kingdom_map(
        str(tic_dir / "Map-SOTU-ZOTU.tab"),
        seq_k_map,
    )
    generate_kingdom_enriched_pipeline_outputs(
        str(tic_dir),
        target_levels=8,
        seq_kingdom_map=tic_k_map,
        phylum_kingdom_map=phylum_k_map,
    )

    # Staged ZOTU inputs inside TIC_Pipeline should not be duplicated as -8Levels
    assert not (tic_dir / "ZOTUs-Table-8Levels.tab").exists()
    assert not (tic_dir / "ZOTUs-Seqs-8Levels.fasta").exists()

    # TIC 7-level standard table has 6 semicolons per taxonomy (7 levels)
    sotu_std_lines = (tic_dir / "SOTUs-Table-TIC.tab").read_text(encoding="utf-8").strip().splitlines()[1:]
    assert len(sotu_std_lines) == 2
    for row in sotu_std_lines:
        tax_col = row.split("\t")[-1]
        assert tax_col.count(";") == 6
        assert len(tax_col.split(";")) == 7

    # TIC 8-level enriched table has 7 semicolons per taxonomy (8 levels)
    sotu_8lvl_text = (tic_dir / "SOTUs-Table-TIC-8Levels.tab").read_text(encoding="utf-8")
    sotu_8lvl_lines = sotu_8lvl_text.strip().splitlines()[1:]
    assert len(sotu_8lvl_lines) == 2
    for row in sotu_8lvl_lines:
        tax_col = row.split("\t")[-1]
        assert tax_col.count(";") == 7
        assert len(tax_col.split(";")) == 8
    assert "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;SOTU" in sotu_8lvl_text
    assert "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;SOTU" in sotu_8lvl_text

    # PICRUSt2 preparation ignores -7Levels and -8Levels duplicates
    prepare_picrust2_input(str(tmp_path))
    picrust_files = sorted(p.name for p in (tmp_path / "PICRUSt2-Inputs").iterdir())
    assert not any("7Levels" in name or "8Levels" in name for name in picrust_files)

    # Cleanup preserves both standard and -8Levels files
    analysis_cleanup(str(zotu_dir))
    analysis_cleanup(str(tic_dir))
    assert (zotu_dir / "ZOTUs-Table-8Levels.tab").is_file()
    assert (tic_dir / "SOTUs-Table-TIC-8Levels.tab").is_file()
    assert (tic_dir / "ZOTU-Table-OnlyBacteria-FullTaxonomy-8Levels.tab").is_file()
    assert not (tic_dir / "ZOTU-Table-All-FullTaxonomy.tab").exists()
    assert not (tic_dir / "ZOTU-Table-All-FullTaxonomy-8Levels.tab").exists()


def test_detect_silva_version_edge_cases(tmp_path):
    # None, empty, whitespace strings
    assert detect_silva_version(None) is None
    assert detect_silva_version("") is None
    assert detect_silva_version("   ") is None

    # Archive / file extensions
    assert detect_silva_version("/mnt/dbs/SILVA_144_SSURef_NR99_03_07_24_opt.arb.gz") == (144,)
    assert detect_silva_version("/mnt/dbs/silva.145.0.arb") == (145, 0)
    assert detect_silva_version("/databases/SILVA/144.1/SILVA.arb") == (144, 1)

    # Disambiguation: path with numbers in non-SILVA segments
    assert detect_silva_version("/data/experiment_144/ref_dbs/SILVA_138.2/db.arb") == (138, 2)
    assert detect_silva_version("/scratch_2024/batch_144/SILVA/138.1/") == (138, 1)

    # Parent directory containing SILVA/<version>/SILVA.arb structure
    custom_root = tmp_path / "custom_dbs"
    (custom_root / "SILVA" / "144").mkdir(parents=True)
    (custom_root / "SILVA" / "144" / "SILVA.arb").touch()
    assert detect_silva_version(str(custom_root)) == (144,)

    # Multiple subfolders in SILVA/ picks highest version
    (custom_root / "SILVA" / "138.2").mkdir(parents=True)
    (custom_root / "SILVA" / "138.2" / "SILVA.arb").touch()
    assert detect_silva_version(str(custom_root)) == (144,)

    # Non-SILVA reference paths
    assert detect_silva_version("/opt/ref_dbs/Greengenes2/2022.10/gg2.qza") is None
    assert detect_silva_version("/opt/databases/ncbi_16s/") is None


def test_is_silva_144_or_newer_fallback_edge_cases():
    # Empty, None, or whitespace-only inputs
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=[]) is False
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=[None, "", "   "]) is False
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=["Unclassified;", "No hit;"]) is False

    # Single-rank lines
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=["Bacteria;"]) is False
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=["Root;Bacteria"]) is False

    # Classic pre-144 taxonomy (rank 1 is phylum, does not end in -ati)
    classic = ["Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"]
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=classic) is False

    # SILVA >= 144 Archaea with -ati kingdom
    archaea_144 = [
        "Archaea;Methanobacteriati;Methanobacteriota;Methanobacteria;Methanobacteriales;Methanobacteriaceae;Methanobrevibacter;"
    ]
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=archaea_144) is True

    # Case-insensitive -ati
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=["Bacteria;bacillati;Bacillota;..."]) is True
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=["Bacteria;BACILLATI;Bacillota;..."]) is True

    # Rank 1 is NOT kingdom, but later ranks contain -ati
    false_alarm = ["Bacteria;Firmicutes;Someclassati;Bacillales;Familyati;Bacillus;"]
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=false_alarm) is False

    # Mixed list where one line is unclassified and another has -ati
    mixed = ["Unclassified;", ";;;;;;", "Bacteria;Spirochaetati;Spirochaetota;Spirochaetia;"]
    assert is_silva_144_or_newer("/tmp/no_ver", sample_taxonomies=mixed) is True


def test_parse_sina_taxonomy_deep_edge_cases():
    # Null and blank strings
    for is_v144 in (False, True):
        tax, dom, kng = parse_sina_taxonomy(None, is_v144_plus=is_v144)
        assert tax == ";;;;;;"
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7
        assert dom == ""
        assert kng == ""

        tax, dom, kng = parse_sina_taxonomy("   ", is_v144_plus=is_v144)
        assert tax == ";;;;;;"
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7

        tax, dom, kng = parse_sina_taxonomy(";;;;", is_v144_plus=is_v144)
        assert tax == ";;;;;;"
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7

    # Deeply incomplete taxonomies with SILVA >= 144
    tax1, dom1, kng1 = parse_sina_taxonomy("Bacteria", is_v144_plus=True)
    assert tax1 == "Bacteria;;;;;;"
    assert tax1.count(";") == 6
    assert len(tax1.split(";")) == 7
    assert dom1 == "Bacteria"
    assert kng1 == ""

    tax2, dom2, kng2 = parse_sina_taxonomy("Bacteria;Bacillati", is_v144_plus=True)
    assert tax2 == "Bacteria;;;;;;"
    assert tax2.count(";") == 6
    assert len(tax2.split(";")) == 7
    assert dom2 == "Bacteria"
    assert kng2 == "Bacillati"

    tax3, dom3, kng3 = parse_sina_taxonomy("Bacteria;Bacillati;Firmicutes", is_v144_plus=True)
    assert tax3 == "Bacteria;Firmicutes;;;;;"
    assert tax3.count(";") == 6
    assert len(tax3.split(";")) == 7
    assert dom3 == "Bacteria"
    assert kng3 == "Bacillati"

    tax4, dom4, kng4 = parse_sina_taxonomy("Bacteria;Bacillati;Firmicutes;Bacilli", is_v144_plus=True)
    assert tax4 == "Bacteria;Firmicutes;Bacilli;;;;"
    assert tax4.count(";") == 6
    assert len(tax4.split(";")) == 7
    assert dom4 == "Bacteria"
    assert kng4 == "Bacillati"

    # Whitespace surrounding each token
    messy_144 = " Bacteria ;  Bacillati ; Firmicutes ; Bacilli ; Bacillales ; Bacillaceae ; Bacillus ; metagenome "
    clean_tax, clean_dom, clean_kng = parse_sina_taxonomy(messy_144, is_v144_plus=True)
    assert clean_tax == "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"
    assert clean_tax.count(";") == 6
    assert len(clean_tax.split(";")) == 7
    assert clean_dom == "Bacteria"
    assert clean_kng == "Bacillati"

    # Excessive tokens (>8 ranks in SILVA >= 144)
    long_144 = (
        "Bacteria;Bacillati;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"
        "subsp_subtilis;metagenome;extra_flag_1;extra_flag_2"
    )
    long_tax, long_dom, long_kng = parse_sina_taxonomy(long_144, is_v144_plus=True)
    assert long_tax == "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"
    assert long_tax.count(";") == 6
    assert len(long_tax.split(";")) == 7
    assert long_dom == "Bacteria"
    assert long_kng == "Bacillati"

    # Excessive tokens in Pre-144 (>6 ranks)
    long_138 = "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;subsp_subtilis;extra_flag"
    p138_tax, p138_dom, p138_kng = parse_sina_taxonomy(long_138, is_v144_plus=False)
    assert p138_tax == "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"
    assert p138_tax.count(";") == 6
    assert len(p138_tax.split(";")) == 7
    assert p138_dom == "Bacteria"
    assert p138_kng == ""


def test_build_kingdom_lookup_from_sina_csv_edge_cases(tmp_path):
    # Non-existent file
    missing = tmp_path / "non_existent.csv"
    assert build_kingdom_lookup_from_sina_csv(str(missing)) == ({}, {})

    # File with empty lines, comments, short lines, and missing taxonomy
    sina_csv = tmp_path / "edge_cases.csv"
    sina_csv.write_text(
        "name,full_name,align_quality_slv,align_ident_slv,align_score_slv,lca_tax_embl_ebi_ena,lca_tax_slv\n"
        "# comment row\n"
        "\n"
        "Zotu1,\"Zotu1, annotated sequence\",100,99.2,1.0,,Bacteria;Bacillati;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;metagenome;\n"
        "Zotu2,Zotu2,100,95.0,1.0,,Bacteria;\n"
        "Zotu3,Zotu3,100,90.0,1.0,,Unclassified;\n"
        "Zotu4,Zotu4,100,85.0,1.0,,\n"
        "truncated_line,100,90.0\n",
        encoding="utf-8",
    )
    seq_k_map, phylum_k_map = build_kingdom_lookup_from_sina_csv(str(sina_csv))
    assert seq_k_map == {"Zotu1": "Bacillati"}
    assert phylum_k_map == {("Bacteria", "Firmicutes"): "Bacillati"}
    assert "Zotu2" not in seq_k_map
    assert "Zotu3" not in seq_k_map
    assert "Zotu4" not in seq_k_map


def test_build_cluster_id_kingdom_map_edge_cases(tmp_path):
    zotu_k_map = {"Zotu1": "Bacillati", "Zotu2": "Pseudomonadati--other"}

    # Missing map file returns copy of zotu map
    missing_map = tmp_path / "no_map.tab"
    assert build_cluster_id_kingdom_map(str(missing_map), zotu_k_map) == zotu_k_map

    # Map file with comments, various headers, and unknown ZOTU entries
    map_file = tmp_path / "Map-Test.tab"
    map_file.write_text(
        "# Cluster mapping file\n"
        "OTU\tZOTU\n"
        "\n"
        "OTU1\tZotu1\n"
        "OTU2\tZotu2\n"
        "OTU3\tZotu_Unclassified\n"
        "OTU1\tZotu99_Duplicate\n",
        encoding="utf-8",
    )
    cluster_k_map = build_cluster_id_kingdom_map(str(map_file), zotu_k_map)
    assert cluster_k_map["OTU1"] == "Bacillati"
    assert cluster_k_map["OTU2"] == "Pseudomonadati--other"
    assert "OTU3" not in cluster_k_map  # Zotu_Unclassified had no kingdom


def test_cluster_kingdom_is_the_first_listed_zotus(tmp_path):
    """The first zOTU listed (TAC's centroid, TIC's main zOTU) gives the cluster row its
    taxonomy, so it alone gives the Kingdom: never another member's."""
    map_file = tmp_path / "Map-ZOTUs-OTUs-TAC.tab"
    map_file.write_text("Zotu5\tOTU1\nZotu6\tOTU1\nZotu7\tOTU2\nZotu8\tOTU2\n", encoding="utf-8")
    zotu_k_map = {"Zotu6": "Bacillati", "Zotu7": "Pseudomonadati", "Zotu8": "Bacillati"}
    assert build_cluster_id_kingdom_map(str(map_file), zotu_k_map) == {
        **zotu_k_map, "OTU2": "Pseudomonadati"}


def test_restore_kingdom_in_taxonomy_edge_cases():
    seq_k_map = {"Zotu1": "Bacillati"}
    phylum_k_map = {("Bacteria", "Clostridiota"): "Bacillati"}

    # Fallback to phylum_kingdom_map when seq_id is not in seq_kingdom_map
    classic_tax = "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;"
    restored_by_phylum = restore_kingdom_in_taxonomy(
        classic_tax,
        seq_id="Zotu_Unseen",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert restored_by_phylum == "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia"
    assert restored_by_phylum.count(";") == 6
    assert len(restored_by_phylum.split(";")) == 7

    # Handles seq_id with leading '>' character
    restored_by_fasta_id = restore_kingdom_in_taxonomy(
        classic_tax,
        seq_id=">Zotu1",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert restored_by_fasta_id == "Bacteria;Bacillati;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia"

    # Neither seq_id nor phylum is known: NA-Kingdom, as lower ranks are filled
    unknown_tax = "Bacteria;UnknownPhylum;UnknownClass;UnknownOrder;UnknownFamily;UnknownGenus;"
    restored_unknown_7 = restore_kingdom_in_taxonomy(
        unknown_tax,
        seq_id="Zotu_Unknown",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert restored_unknown_7 == (
        "Bacteria;NA-Kingdom;UnknownPhylum;UnknownClass;UnknownOrder;UnknownFamily;UnknownGenus")
    assert restored_unknown_7.count(";") == 6
    assert len(restored_unknown_7.split(";")) == 7

    restored_unknown_8 = restore_kingdom_in_taxonomy(
        unknown_tax,
        seq_id="Zotu_Unknown",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=8,
    )
    assert restored_unknown_8 == (
        "Bacteria;NA-Kingdom;UnknownPhylum;UnknownClass;UnknownOrder;UnknownFamily;UnknownGenus;")
    assert restored_unknown_8.count(";") == 7
    assert len(restored_unknown_8.split(";")) == 8

    # Empty taxonomy input
    assert restore_kingdom_in_taxonomy("", target_levels=7) == ";;;;;;"
    assert restore_kingdom_in_taxonomy("", target_levels=8) == ";;;;;;;"

    # Incomplete taxonomy (padded up to target levels with kingdom inserted at index 1)
    short_tax = "Bacteria;Clostridiota;"
    restored_short_7 = restore_kingdom_in_taxonomy(
        short_tax,
        seq_id="Zotu1",
        seq_kingdom_map=seq_k_map,
        phylum_kingdom_map=phylum_k_map,
        target_levels=7,
    )
    assert restored_short_7 == "Bacteria;Bacillati;Clostridiota;;;;"
    assert restored_short_7.count(";") == 6
    assert len(restored_short_7.split(";")) == 7

    # NA-taxonomies (TIClust 2.x unknown Domain): sequence with known kingdom in seq_k_map
    na_tax = "NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
    restored_na_known = restore_kingdom_in_taxonomy(
        na_tax,
        seq_id="Zotu1",
        seq_kingdom_map=seq_k_map,
        target_levels=8,
    )
    assert restored_na_known == "NA-Domain;Bacillati;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
    assert restored_na_known.count(";") == 7
    assert len(restored_na_known.split(";")) == 8


def test_ensure_7level_semicolons_in_table_and_fasta_edge_cases(tmp_path):
    # Non-existent files do not raise exceptions
    ensure_7level_semicolons_in_table(str(tmp_path / "no_table.tab"))
    ensure_7level_semicolons_in_fasta(str(tmp_path / "no_fasta.fasta"))

    # Table without Taxonomy column (e.g. sample count matrix) is unmodified
    count_table = tmp_path / "counts.tab"
    original_counts = "#OTU ID\tSampleA\tSampleB\nOTU1\t10\t20\n"
    count_table.write_text(original_counts, encoding="utf-8")
    ensure_7level_semicolons_in_table(str(count_table))
    assert count_table.read_text(encoding="utf-8") == original_counts

    # Table with uppercase TAXONOMY column (6-semicolon entries preserved / normalized)
    tax_table = tmp_path / "tax_table.tab"
    tax_table.write_text(
        "#OTU ID\tSampleA\tTAXONOMY\n"
        "# Comment row inside table\n"
        "Zotu1\t50\tBacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;SpeciesA\n",
        encoding="utf-8",
    )
    ensure_7level_semicolons_in_table(str(tax_table))
    updated_lines = tax_table.read_text(encoding="utf-8").strip().splitlines()
    assert updated_lines[2].split("\t")[2] == "Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;SpeciesA"
    assert updated_lines[2].split("\t")[2].count(";") == 6
    assert len(updated_lines[2].split("\t")[2].split(";")) == 7

    # Running ensure_7level_semicolons_in_table again is idempotent
    ensure_7level_semicolons_in_table(str(tax_table))
    idempotent_lines = tax_table.read_text(encoding="utf-8").strip().splitlines()
    assert idempotent_lines[2].split("\t")[2].count(";") == 6
    assert len(idempotent_lines[2].split("\t")[2].split(";")) == 7

    # FASTA with mixed headers (tax=, no tax, extra attributes, spaces in taxa)
    fasta_file = tmp_path / "test_mixed.fasta"
    fasta_file.write_text(
        ">Seq_no_tax\nATCG\n"
        ">Zotu1 tax=Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia;\n"
        "ATCG\n"
        ">Zotu2 tax=Bacteria;Firmicutes; size=42;\nATCG\n"
        ">Zotu3 tax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;"
        "Muribaculaceae;Incertae Sedis;\nATCG\n",
        encoding="utf-8",
    )
    ensure_7level_semicolons_in_fasta(str(fasta_file))
    fasta_lines = fasta_file.read_text(encoding="utf-8").strip().splitlines()
    assert fasta_lines[0] == ">Seq_no_tax"
    expected_zotu1 = (
        "tax=Bacteria;Clostridiota;Clostridia;Acetivibrionales;Lachnospiraceae;Roseburia; "
    )
    assert expected_zotu1 in fasta_lines[2] or fasta_lines[2].endswith(";")
    assert fasta_lines[2].count(";") == 6
    assert "tax=Bacteria;Firmicutes;;;;; size=42;" in fasta_lines[4]
    expected_zotu3 = (
        "tax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Muribaculaceae;Incertae Sedis;"
    )
    assert expected_zotu3 in fasta_lines[6]
    assert fasta_lines[6].count(";") == 6


def test_tac_pipeline_full_enrichment_flow(tmp_path):
    tac_dir = tmp_path / "TAC_Pipeline"
    tac_dir.mkdir()

    seq_k_map = {"Zotu1": "Bacillati", "Zotu2": "Pseudomonadati--other"}
    phylum_k_map = {("Bacteria", "Firmicutes"): "Bacillati"}

    # Simulate Map-ZOTUs-OTUs-TAC.tab
    map_file = tac_dir / "Map-ZOTUs-OTUs-TAC.tab"
    map_file.write_text(
        "ZOTU\tOTU\n"
        "Zotu1\tOTU1\n"
        "Zotu2\tOTU2\n",
        encoding="utf-8",
    )
    tac_k_map = build_cluster_id_kingdom_map(str(map_file), seq_k_map)
    assert tac_k_map["OTU1"] == "Bacillati"
    assert tac_k_map["OTU2"] == "Pseudomonadati--other"

    # Simulate standard TAC outputs (7 levels, 6 semicolons)
    tac_table = tac_dir / "OTUs-Table-TAC.tab"
    tac_table.write_text(
        "#OTU ID\tSample1\tTaxonomy\n"
        "OTU1\t100\tBacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;\n"
        "OTU2\t50\tBacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;\n",
        encoding="utf-8",
    )
    tac_fasta = tac_dir / "OTUs-Seqs-TAC.fasta"
    tac_fasta.write_text(
        ">OTU1 tax=Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;\nATGC\n"
        ">OTU2 tax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;\nGCAT\n",
        encoding="utf-8",
    )
    krona_html = tac_dir / "OTUs-Krona.html"
    krona_html.write_text("<html>Krona 7-level</html>", encoding="utf-8")

    # Staged ZOTU files from preprocessing inside TAC_Pipeline
    staged_zotu_table = tac_dir / "ZOTUs-Table.tab"
    staged_zotu_table.write_text(tac_table.read_text(encoding="utf-8"), encoding="utf-8")
    staged_zotu_fasta = tac_dir / "ZOTUs-Seqs.fasta"
    staged_zotu_fasta.write_text(tac_fasta.read_text(encoding="utf-8"), encoding="utf-8")

    # Mock Krona creator function
    created_krona_calls = []

    def mock_create_krona(tool, table_path, out_html):
        created_krona_calls.append((tool, table_path, out_html))
        (tac_dir / out_html).write_text("<html>Krona 8-level</html>", encoding="utf-8")

    generate_kingdom_enriched_pipeline_outputs(
        str(tac_dir),
        target_levels=8,
        seq_kingdom_map=tac_k_map,
        phylum_kingdom_map=phylum_k_map,
        krona_tool="ktImportText",
        create_krona_fn=mock_create_krona,
    )

    # Verify generated files
    assert (tac_dir / "OTUs-Table-TAC-8Levels.tab").is_file()
    assert (tac_dir / "OTUs-Seqs-TAC-8Levels.fasta").is_file()
    assert (tac_dir / "OTUs-Krona-8Levels.html").is_file()
    assert len(created_krona_calls) == 1
    assert created_krona_calls[0][0] == "ktImportText"
    assert created_krona_calls[0][2] == "OTUs-Krona-8Levels.html"

    # Verify staged ZOTU inputs and Map files were NOT enriched as -8Levels
    assert not (tac_dir / "ZOTUs-Table-8Levels.tab").exists()
    assert not (tac_dir / "ZOTUs-Seqs-8Levels.fasta").exists()
    assert not (tac_dir / "Map-ZOTUs-OTUs-TAC-8Levels.tab").exists()

    # Check 8-level taxonomies and semicolon counts in table
    enriched_tab_text = (tac_dir / "OTUs-Table-TAC-8Levels.tab").read_text(encoding="utf-8")
    for row in enriched_tab_text.strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 7
        assert len(tax.split(";")) == 8
    assert "Bacteria;Bacillati;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;" in enriched_tab_text
    assert "Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;" in enriched_tab_text

    # Check 8-level taxonomies and semicolon counts in FASTA
    enriched_fa_text = (tac_dir / "OTUs-Seqs-TAC-8Levels.fasta").read_text(encoding="utf-8")
    assert ">OTU1 tax=Bacteria;Bacillati;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;" in enriched_fa_text
    assert ">OTU2 tax=Bacteria;Pseudomonadati--other;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;" in enriched_fa_text


def test_write_taxonomy_levels_readme(tmp_path):
    readme_path_str = write_taxonomy_levels_readme(str(tmp_path))
    readme_path = Path(readme_path_str)
    assert readme_path.is_file()
    assert readme_path.name == "README_Taxonomy_Levels.txt"
    text = readme_path.read_text(encoding="utf-8")
    assert "SILVA reference database version >= 144" in text
    assert "Standard Outputs" in text
    assert "*-8Levels.*" in text
    assert "Domain;Kingdom;Phylum;Class;Order;Family;Genus;Species" in text
    assert "(8 levels, 7 ';')" in text
    assert "Which file should I use?" in text
    assert "PICRUSt2" in text


def test_tic_pipeline_full_taxonomy_table_when_no_non_bacteria(tmp_path, monkeypatch):
    monkeypatch.setattr(analysis, "create_krona", lambda *args, **kwargs: None)
    tic_dir = tmp_path / "TIC_Pipeline"
    tic_dir.mkdir(parents=True, exist_ok=True)

    # 2 bacterial ZOTUs
    fasta_file = tic_dir / "ZOTUs-Seqs.fasta"
    fasta_file.write_text(
        ">ZOTU1 tax=Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;Roseburia faecis\n"
        "AGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAACGAAGCACTTTATTTGATTTCCTTCGGGACTGATTATTT\n"
        ">ZOTU2 tax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\n"
        "AGAGTTTGATCCTGGCTCAGGATGAACGCTAGCGACAGGCTTAACACATGCAAGTCGAGGGGCAGCATGAACTTAGCTTGCTAAGTTCATGGCGACCG\n",
        encoding="utf-8"
    )
    table_file = tic_dir / "ZOTUs-Table.tab"
    table_file.write_text(
        "ZOTU\tSample1\tSample2\tTaxonomy\n"
        "ZOTU1\t100\t150\ttax=Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;Roseburia faecis\n"
        "ZOTU2\t200\t250\ttax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\n",
        encoding="utf-8"
    )

    tic_pipeline(
        zotus_seq_fasta=str(fasta_file),
        zotus_table_file=str(table_file),
    )

    # Invalid-Tax-Seqs-TIC.fasta exists but has 0 sequences
    invalid_tax_fa = tic_dir / "Invalid-Tax-Seqs-TIC.fasta"
    assert invalid_tax_fa.is_file()
    assert not has_fasta_records(invalid_tax_fa)

    # When no non-bacterial sequences exist, All-FullTaxonomy is redundant and must be dropped
    bact_tab = tic_dir / "ZOTU-Table-OnlyBacteria-FullTaxonomy.tab"
    assert bact_tab.is_file()
    assert not (tic_dir / "ZOTU-Table-All-FullTaxonomy.tab").exists()
    for row in bact_tab.read_text(encoding="utf-8").strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7

    # Downstream Kingdom enrichment creates OnlyBacteria-8Levels, but not All-8Levels
    generate_kingdom_enriched_pipeline_outputs(
        str(tic_dir),
        target_levels=8,
    )
    bact_tab_8 = tic_dir / "ZOTU-Table-OnlyBacteria-FullTaxonomy-8Levels.tab"
    assert bact_tab_8.is_file()
    assert not (tic_dir / "ZOTU-Table-All-FullTaxonomy-8Levels.tab").exists()
    for row in bact_tab_8.read_text(encoding="utf-8").strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 7
        assert len(tax.split(";")) == 8

    # PICRUSt2 preparation creates OnlyBacteria input, but not All input
    prepare_picrust2_input(str(tmp_path))
    picrust_dir = tmp_path / "PICRUSt2-Inputs"
    assert (picrust_dir / "TIC_Pipeline__ZOTU-Table-OnlyBacteria-FullTaxonomy-For-PICRUSt2.tab").is_file()
    assert not (picrust_dir / "TIC_Pipeline__ZOTU-Table-All-FullTaxonomy-For-PICRUSt2.tab").exists()


def test_tic_pipeline_full_taxonomy_table_when_non_bacteria_present(tmp_path, monkeypatch):
    monkeypatch.setattr(analysis, "create_krona", lambda *args, **kwargs: None)
    tic_dir = tmp_path / "TIC_Pipeline"
    tic_dir.mkdir(parents=True, exist_ok=True)

    # 2 bacterial ZOTUs + 1 archaeal ZOTU
    fasta_file = tic_dir / "ZOTUs-Seqs.fasta"
    fasta_file.write_text(
        ">ZOTU1 tax=Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;Roseburia faecis\n"
        "AGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCTTAACACATGCAAGTCGAACGAAGCACTTTATTTGATTTCCTTCGGGACTGATTATTT\n"
        ">ZOTU2 tax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\n"
        "AGAGTTTGATCCTGGCTCAGGATGAACGCTAGCGACAGGCTTAACACATGCAAGTCGAGGGGCAGCATGAACTTAGCTTGCTAAGTTCATGGCGACCG\n"
        ">ZOTU3 tax=Archaea;Methanobacteriota;Methanobacteria;Methanobacteriales;Methanobacteriaceae;Methanobrevibacter;Methanobrevibacter smithii\n"
        "ATTCCGGTTGATCCTGCCGGACCCGACCGCTATCGGGGTGGCTAACACATGCAAGTCGAACGGAGCGCCCCTTCGGGGGTGCGTCGAGTGGCGAACGG\n",
        encoding="utf-8"
    )
    table_file = tic_dir / "ZOTUs-Table.tab"
    table_file.write_text(
        "ZOTU\tSample1\tSample2\tTaxonomy\n"
        "ZOTU1\t100\t150\ttax=Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;Roseburia faecis\n"
        "ZOTU2\t200\t250\ttax=Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\n"
        "ZOTU3\t50\t75\ttax=Archaea;Methanobacteriota;Methanobacteria;Methanobacteriales;Methanobacteriaceae;Methanobrevibacter;Methanobrevibacter smithii\n",
        encoding="utf-8"
    )

    tic_pipeline(
        zotus_seq_fasta=str(fasta_file),
        zotus_table_file=str(table_file),
    )

    # Invalid-Tax-Seqs-TIC.fasta exists and contains the archaeal record
    invalid_tax_fa = tic_dir / "Invalid-Tax-Seqs-TIC.fasta"
    assert invalid_tax_fa.is_file()
    assert has_fasta_records(invalid_tax_fa)
    invalid_text = invalid_tax_fa.read_text(encoding="utf-8")
    assert "ZOTU3" in invalid_text

    # Both OnlyBacteria and All full taxonomy tables exist when non-bacteria are present
    bact_tab = tic_dir / "ZOTU-Table-OnlyBacteria-FullTaxonomy.tab"
    all_tab = tic_dir / "ZOTU-Table-All-FullTaxonomy.tab"
    assert bact_tab.is_file()
    assert all_tab.is_file()

    bact_tab_text = bact_tab.read_text(encoding="utf-8")
    all_tab_text = all_tab.read_text(encoding="utf-8")
    assert "ZOTU1" in bact_tab_text and "ZOTU2" in bact_tab_text
    assert "ZOTU3" not in bact_tab_text  # only bacteria
    assert "ZOTU1" in all_tab_text and "ZOTU2" in all_tab_text and "ZOTU3" in all_tab_text  # all

    for row in bact_tab_text.strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7
    for row in all_tab_text.strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 6
        assert len(tax.split(";")) == 7

    # Downstream Kingdom enrichment creates both -8Levels files
    generate_kingdom_enriched_pipeline_outputs(
        str(tic_dir),
        target_levels=8,
    )
    bact_8 = tic_dir / "ZOTU-Table-OnlyBacteria-FullTaxonomy-8Levels.tab"
    all_8 = tic_dir / "ZOTU-Table-All-FullTaxonomy-8Levels.tab"
    assert bact_8.is_file()
    assert all_8.is_file()

    for row in bact_8.read_text(encoding="utf-8").strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 7
        assert len(tax.split(";")) == 8
    for row in all_8.read_text(encoding="utf-8").strip().splitlines()[1:]:
        tax = row.split("\t")[-1]
        assert tax.count(";") == 7
        assert len(tax.split(";")) == 8

    # PICRUSt2 preparation creates inputs for both tables
    prepare_picrust2_input(str(tmp_path))
    picrust_dir = tmp_path / "PICRUSt2-Inputs"
    assert (picrust_dir / "TIC_Pipeline__ZOTU-Table-OnlyBacteria-FullTaxonomy-For-PICRUSt2.tab").is_file()
    assert (picrust_dir / "TIC_Pipeline__ZOTU-Table-All-FullTaxonomy-For-PICRUSt2.tab").is_file()


# --- One SILVA >= 144 decision, the Kingdom lookup and NA-Kingdom (PLAN.md 8.3, steps 2, 4) ---
import logging  # noqa: E402

import pytest  # noqa: E402
from ticlust.ticlust import TaxedFastaFile, Taxonomy8  # noqa: E402

from tactic_pipeline.analysis import analysis_helper as ah  # noqa: E402
from tactic_pipeline.analysis.analysis_helper import (  # noqa: E402
    write_kingdom_enriched_fasta,
    write_kingdom_enriched_table,
)
from tactic_pipeline.test.conftest import (  # noqa: E402
    FIXTURE_DIR, SINA_HEADER, fixture_cases, fixture_fasta, fixture_rows, sina_row,
)

NO_VERSION = "/tmp/custom_db"
SILVA144_CSV = str(FIXTURE_DIR / "silva144" / "sina.csv")
SILVA138_CSV = str(FIXTURE_DIR / "silva138like" / "sina.csv")


def write_sina_csv(path, rows):
    path.write_text(
        "\n".join([SINA_HEADER] + [sina_row(n, t) for n, t in rows]) + "\n", encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("taxonomy", [
    "Bacteria;Bacillati;Bacillota;", "Bacteria;Pseudomonadati--other;Bacteroidota;",
    "Archaea;Methanobacteriati;Methanobacteriota;",
    "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Blautia;Blautia obeum;",
])
def test_ati_kingdom_means_silva_144(taxonomy):
    assert is_silva_144_or_newer(NO_VERSION, [taxonomy]) is True


def test_long_eukaryotic_lineage_is_not_silva_144():
    # ★ today: any taxonomy of 7 or more ranks counts as SILVA 144
    rows = ["Bacteria;Bacillota;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;",
            "Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Choanozoa;Metazoa;Animalia;"]
    assert is_silva_144_or_newer(NO_VERSION, rows) is False


def test_every_row_is_read():
    rows = ["Bacteria;Bacillota;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;"] * 4999
    assert is_silva_144_or_newer(NO_VERSION, rows + ["Bacteria;Bacillati;Bacillota;"]) is True


def test_silva_144_without_an_ati_kingdom_is_not_recognised():
    # Documented limit: only 'Incertae Sedis' Kingdoms, Domain-only and unclassified rows
    rows = ["Bacteria;Incertae Sedis;Candidatus Hydrogenedentota;", "Bacteria;", "Unclassified;"]
    assert is_silva_144_or_newer(NO_VERSION, rows) is False


@pytest.mark.parametrize("csv_path, expected", [(SILVA144_CSV, True), (SILVA138_CSV, False)])
def test_fixture_decision(csv_path, expected):
    # ★ silva138like today: SILVA 144 (its eukaryotic lineage has 13 ranks)
    assert is_silva_144_or_newer(NO_VERSION, ah.read_sina_taxonomies(csv_path).values()) is expected
    assert ah.kingdom_lookup_for_run(csv_path, "", NO_VERSION)[0] is expected


def test_silva_138_gives_no_kingdom_maps():
    # ★ today the lookup takes rank 2 (the phylum) as Kingdom
    assert ah.kingdom_lookup_for_run(SILVA138_CSV, SILVA138_CSV, NO_VERSION) == (False, {}, {}, {})


def test_db_path_with_a_version_decides():
    assert ah.kingdom_lookup_for_run(SILVA144_CSV, "", "/databases/SILVA/138.2")[0] is False
    assert ah.kingdom_lookup_for_run(SILVA138_CSV, "", "/databases/SILVA/144")[0] is True


def test_zotu_and_otu_csvs_disagree(caplog):
    with caplog.at_level(logging.WARNING):
        assert ah.kingdom_lookup_for_run(SILVA144_CSV, SILVA138_CSV, NO_VERSION)[0] is True
    assert "disagree" in caplog.text
    assert ah.kingdom_lookup_for_run(SILVA138_CSV, SILVA144_CSV, NO_VERSION)[0] is False
    assert ah.kingdom_lookup_for_run("", SILVA144_CSV, NO_VERSION)[0] is True  # only the OTU CSV
    assert ah.kingdom_lookup_for_run("", "", NO_VERSION) == (False, {}, {}, {})


def test_ambiguous_phylum_is_left_out_of_the_phylum_map():
    # ★ today the last row wins: SILVA 144's phylum 'Incertae Sedis' has four bacterial Kingdoms
    seq_map, phylum_map = build_kingdom_lookup_from_sina_csv(SILVA144_CSV)
    assert ("Bacteria", "Incertae Sedis") not in phylum_map
    for kingdom, names in fixture_cases()["IS-phylum"].items():
        assert [seq_map[n] for n in names] == [kingdom] * len(names)


def test_kingdom_lookup_on_the_fixture():
    seq_map, phylum_map = build_kingdom_lookup_from_sina_csv(SILVA144_CSV)
    kingdoms_seen = {}
    expected_ids = {}
    for name, tax in fixture_rows("silva144").items():
        ranks = tax.rstrip(";").split(";")
        if len(ranks) > 1:
            expected_ids[name] = ranks[1]
            if len(ranks) > 2:
                kingdoms_seen.setdefault((ranks[0], ranks[2]), set()).add(ranks[1])
    assert seq_map == expected_ids
    assert phylum_map == {pair: ks.pop() for pair, ks in kingdoms_seen.items() if len(ks) == 1}
    assert phylum_map[("Bacteria", "Bacillota")] == "Bacillati"


def test_kingdom_only_domain_only_and_unplaced_kingdom_rows(tmp_path):
    csv_path = write_sina_csv(tmp_path / "a.csv", [
        ("Zotu1", "Bacteria;Fusobacteriati;"), ("Zotu2", "Bacteria;"),
        ("Zotu3",
         "Bacteria;Incertae Sedis;Candidatus Hydrogenedentota;Candidatus Hydrogenedentia;"),
    ])
    assert build_kingdom_lookup_from_sina_csv(csv_path) == (
        {"Zotu1": "Fusobacteriati", "Zotu3": "Incertae Sedis"},
        {("Bacteria", "Candidatus Hydrogenedentota"): "Incertae Sedis"},
    )


def test_merged_phylum_maps_leave_out_disagreements(tmp_path):
    # ★ today: the zOTU map's Kingdom silently wins
    zotu_csv = write_sina_csv(tmp_path / "z.csv",
                              [("Zotu1", "Bacteria;Bacillati;Bacillota;Bacilli;")])
    otu_csv = write_sina_csv(tmp_path / "o.csv",
                             [("OTU1", "Bacteria;Pseudomonadati;Bacillota;"),
                              ("OTU2", "Bacteria;Pseudomonadati;Pseudomonadota;")])
    silva_144, zotu_map, otu_map, phyla = ah.kingdom_lookup_for_run(zotu_csv, otu_csv, NO_VERSION)
    assert silva_144 is True
    assert zotu_map == {"Zotu1": "Bacillati"}
    assert otu_map == {"OTU1": "Pseudomonadati", "OTU2": "Pseudomonadati"}
    assert phyla == {("Bacteria", "Pseudomonadota"): "Pseudomonadati"}


RESTORE_SEQ_MAP = {"Zotu1": "Bacillati", "Zotu6": "Fusobacteriati", "Zotu12": "Incertae Sedis",
                   "SOTU7": "Pseudomonadati"}
RESTORE_PHYLUM_MAP = {("Bacteria", "Bacillota"): "Bacillati"}


@pytest.mark.parametrize("tax, seq_id, expected", [
    ("Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Blautia;", "Zotu1",
     "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Blautia;"),
    ("Bacteria;Bacillota;Bacilli;;;;", "Zotu2", "Bacteria;Bacillati;Bacillota;Bacilli;;;;"),
    # 3 ★ phylum 'Incertae Sedis', left out of the phylum map as ambiguous
    ("Bacteria;" + "Incertae Sedis;" * 5, "Zotu3", "Bacteria;NA-Kingdom;" + "Incertae Sedis;" * 5),
    # 4 ★ real names, no Kingdom found (today: an empty rank inside the lineage)
    ("Bacteria;Pseudomonadota;Gammaproteobacteria;;;;", "Zotu4",
     "Bacteria;NA-Kingdom;Pseudomonadota;Gammaproteobacteria;;;;"),
    ("Bacteria;;;;;;", "Zotu5", "Bacteria;;;;;;;"),
    ("Bacteria;;;;;;", "Zotu6", "Bacteria;Fusobacteriati;;;;;;"),
    ("Unclassified;;;;;;", "Zotu7", "Unclassified;;;;;;;"),
    ("", "Zotu8", ";;;;;;;"),
    ("Bacteria;NA-Phylum;NA-Class;NA-Order;FOTU3;GOTU5;SOTU7", "SOTU7",
     "Bacteria;Pseudomonadati;NA-Phylum;NA-Class;NA-Order;FOTU3;GOTU5;SOTU7"),
    ("Bacteria;NA-Phylum;NA-Class;NA-Order;FOTU3;GOTU5;SOTU8", "SOTU8",
     "Bacteria;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;FOTU3;GOTU5;SOTU8"),
    ("NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species", "Zotu9",
     "NA-Domain;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"),
    ("Bacteria;Candidatus Hydrogenedentota;Candidatus Hydrogenedentia;;;;", "Zotu12",
     "Bacteria;Incertae Sedis;Candidatus Hydrogenedentota;Candidatus Hydrogenedentia;;;;"),
    ("tax= Bacteria ; Bacillota ;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;S1;extra;",
     "Zotu13",
     "tax=Bacteria;Bacillati;Bacillota;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;S1"),
])
def test_restore_kingdom_cases(tax, seq_id, expected):
    assert restore_kingdom_in_taxonomy(
        tax, seq_id, RESTORE_SEQ_MAP, RESTORE_PHYLUM_MAP, 8) == expected


@pytest.mark.parametrize("version", ["silva144", "silva138like"])
def test_restored_fixture_rows_have_8_ranks_and_no_gaps(version):
    # ★ silva138like today: 'Bacteria;;Pseudomonadota;...' (the maps are empty, as for any
    # SILVA 138 run)
    csv_path = str(FIXTURE_DIR / version / "sina.csv")
    silva_144, seq_map, _, phylum_map = ah.kingdom_lookup_for_run(csv_path, "", NO_VERSION)
    for name, raw in fixture_rows(version).items():
        ranks = restore_kingdom_in_taxonomy(
            parse_sina_taxonomy(raw, silva_144)[0], name, seq_map, phylum_map, 8).split(";")
        assert len(ranks) == 8, name
        assert not any(not a and b for a, b in zip(ranks, ranks[1:])), (name, ranks)


def test_kingdom_copies_change_only_the_taxonomy(tmp_path):
    table = tmp_path / "t.tab"
    table.write_text("#OTU ID\tS1\tS10\tTaxonomy\n# note\n"
                     "Zotu1\t100.0\t0\tBacteria;Bacillota;Bacilli;;;;\n"
                     "Zotu2\t3\t1\t;;;;;;\n", encoding="utf-8")
    write_kingdom_enriched_table(
        str(table), str(tmp_path / "t8.tab"), {"Zotu1": "Bacillati"}, {}, 8)
    assert (tmp_path / "t8.tab").read_text(encoding="utf-8") == (
        "#OTU ID\tS1\tS10\tTaxonomy\n# note\n"
        "Zotu1\t100.0\t0\tBacteria;Bacillati;Bacillota;Bacilli;;;;\n"
        "Zotu2\t3\t1\t;;;;;;;\n")
    fasta = tmp_path / "s.fasta"
    fasta.write_text(">Zotu1 tax=Bacteria;Bacillota;Bacilli;;;;\nACGT\nGGCC\n"
                     ">Zotu2;size=12;tax=Bacteria;Bacillota;;;;;\nAAAA\n>Zotu3 other=1\nCCCC\n",
                     encoding="utf-8")
    write_kingdom_enriched_fasta(str(fasta), str(tmp_path / "s8.fasta"), {"Zotu1": "Bacillati"},
                                 {("Bacteria", "Bacillota"): "Bacillati"}, 8)
    assert (tmp_path / "s8.fasta").read_text(encoding="utf-8") == (
        ">Zotu1 tax=Bacteria;Bacillati;Bacillota;Bacilli;;;;\nACGT\nGGCC\n"
        ">Zotu2;size=12;tax=Bacteria;Bacillati;Bacillota;;;;;\nAAAA\n>Zotu3 other=1\nCCCC\n")


def test_8_rank_tic_input_as_ticlust_reads_it(tmp_path):
    rows = fixture_rows("silva144")
    seven = tmp_path / "ZOTUs-Seqs.fasta"
    seven.write_text("".join(f">{n} tax={parse_sina_taxonomy(rows[n], True)[0]}\n{s}\n"
                             for n, s in fixture_fasta().items()), encoding="utf-8")
    _, zotu_map, _, phyla = ah.kingdom_lookup_for_run(SILVA144_CSV, "", NO_VERSION)
    write_kingdom_enriched_fasta(str(seven), str(tmp_path / "eight.fasta"), zotu_map, phyla, 8)
    eight_lines = (tmp_path / "eight.fasta").read_text(encoding="utf-8").splitlines()
    for line7, line8 in zip(seven.read_text(encoding="utf-8").splitlines(), eight_lines):
        if line7.startswith(">"):  # nothing but the inserted Kingdom differs
            ranks8 = line8.split("tax=")[1].split(";")
            assert ranks8[:1] + ranks8[2:] == line7.split("tax=")[1].split(";")
        else:
            assert line7 == line8
    for seq in TaxedFastaFile(tmp_path / "eight.fasta", Taxonomy8).get_sequences():
        name = seq.header.seq_id.id_str
        sina = rows[name].rstrip(";").split(";")
        if sina[0] in ("Bacteria", "Archaea"):
            # TIClust reads the Kingdom from rank 2; an 'Incertae Sedis' with nothing known after
            # it (and an empty one) is an unknown Kingdom to TIClust, as at any rank
            known = len(sina) > 1 and Taxonomy8.is_valid_rank(sina[:7], 1)
            assert seq.header.taxonomy.kingdom == (sina[1] if known else "NA-Kingdom"), name
